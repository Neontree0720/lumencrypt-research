"""§35: same-position agreement as a function of distance from the split, over whole messages.

 For every message pair (without the resync pairs E1/W1 and E4/E5, as in §32) let f = first differing position.
 At every later position t (both messages long enough) the pair 'agrees' if both show the same symbol.
 Counts are binned by distance from the split (t - f) and, separately, by absolute position t.

 Predictions (§34 next task):
   letter    : positional letter model over the whole message (prog, one phrase from the start): equal letter at
               the same position -> equal symbol, so the rate stays near the letter IoC (~0.07) at every distance.
   deck s    : §24 'outside' deck model; with small s the output is about (last letter, position) until the
               trajectory hits a swapped card, so the rate should fall from about the IoC towards 1/83.
   progL L   : letter model whose table index restarts at each phrase; a phrase ends at the first word end after
               >= L letters (so phrase starts drift apart after the split and the rate falls on a scale of ~L).
   wordprog  : symbol = H(word index, word prefix) (§16).
   random    : null of §32: same tree, random symbols distinct within a parent at each split, 1/83 elsewhere.
 Plaintexts: as deckcoin.plaintexts (one Finnish Kalevala pointer, the real header tree, independent text after each
 split), extended to the real message lengths.

 Fit: per bin, P(sim count <= real) and P(sim count >= real); global distance G = sum over bins of
 (count - model mean)^2 / model var, with P(G_sim >= G_real) under the same model.
 Output out/decaycurve.txt.  First numeric argument = keys per model (default 300)."""
import sys, random, zlib, hashlib
import numpy as np
from collections import defaultdict
_keep=sys.argv[:]; sys.argv=['x']
src=open('scripts/gak_first.py',encoding='utf-8').read()
exec(src[:src.index("if __name__=='__main__':\n")])
sys.argv=_a=_keep
import opencoin as oc
d=oc.d; M=oc.M; LEN={m:len(d[m]) for m in M}; TMAX=max(LEN.values())
K=int(next((x for x in _a[1:] if x.isdigit()),'300'))
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
SKIP=oc.SKIP
DB=[(1,5),(6,10),(11,20),(21,40),(41,80),(81,200)]
TB=[(1,15),(16,30),(31,45),(46,80),(81,200)]
PAIRS=[(a,b) for i,a in enumerate(M) for b in M[i+1:] if {a,b} not in SKIP]
SPLIT={p:next(t for t in range(1,TMAX) if d[p[0]][t]!=d[p[1]][t]) for p in PAIRS}
NSPLIT=40                                                  # every real class is a singleton well before this

def classes(t):
    """classes of messages identical on 1..t-1 (t <= NSPLIT, all messages long enough)"""
    par=defaultdict(list)
    for m in M: par[tuple(d[m][1:t])].append(m)
    return list(par.values())

def plaintexts(r):
    """message -> letters for positions 1..LEN-1 (index 0 unused); real tree reproduced"""
    q0=r.randrange(len(fi)-400); ptr={m:q0 for m in M}; P={m:[None] for m in M}
    for t in range(1,TMAX):
        if 1<t<NSPLIT:
            for ms in classes(t):
                by={}
                for m in ms: by.setdefault(d[m][t],[]).append(m)
                if len(by)>1:
                    subs=list(by.values()); used={fi[ptr[subs[0][0]]]}
                    for sub in subs[1:]:
                        while True:
                            q=r.randrange(len(fi)-400)
                            if fi[q] not in used: break
                        used.add(fi[q])
                        for m in sub: ptr[m]=q
        for m in M:
            if t<LEN[m]: P[m].append(fi[ptr[m]]); ptr[m]+=1
    return P

def enc_deck(P,key):
    PL,_,D0=key
    return {m:[0]+run(PL,None,D0,0,P[m][1:])[1:] for m in M}
def enc_letter(P,r):
    T=[r.sample(range(83),NL) for _ in range(TMAX)]
    return {m:[0]+[T[t][P[m][t]] for t in range(1,LEN[m])] for m in M}
def enc_progL(P,r,L):
    T=[r.sample(range(83),NL) for _ in range(TMAX)]; o={}
    for m in M:
        s=[0]; k=0
        for t in range(1,LEN[m]):
            x=P[m][t]; s.append(T[k][x]); k+=1
            if x==0 and k>=L: k=0                          # token 0 = space: phrase ends at a word end after >= L
        o[m]=s
    return o
def enc_word(P,r):
    salt=r.getrandbits(64); o={}
    for m in M:
        s=[0]; w=0; pre=()
        for t in range(1,LEN[m]):
            x=P[m][t]; pre=pre+(x,)
            s.append(int.from_bytes(hashlib.blake2b(repr((salt,w,pre)).encode(),digest_size=8).digest(),'little')%83)
            if x==0: w+=1; pre=()
        o[m]=s
    return o
def enc_random(P,r):
    """§32 null: same tree; at every split the subclasses get distinct random symbols; independent symbols after"""
    sym={m:list(d[m]) for m in M}
    for t in range(1,TMAX):
        par=defaultdict(list)
        for m in M:
            if t<LEN[m]: par[tuple(d[m][1:t])].append(m)
        for ms in par.values():
            by=defaultdict(list)
            for m in ms: by[d[m][t]].append(m)
            for s_,mm in zip(r.sample(range(83),len(by)),by.values()):
                for m in mm: sym[m][t]=s_
    return sym

def curve(sym):
    """agreement counts per distance bin and per absolute-position bin"""
    cd=np.zeros(len(DB),int); ct=np.zeros(len(TB),int)
    for (a,b) in PAIRS:
        f=SPLIT[(a,b)]; A,B=sym[a],sym[b]
        for t in range(f+1,min(LEN[a],LEN[b])):
            if A[t]==B[t]:
                cd[next(i for i,(lo,hi) in enumerate(DB) if lo<=t-f<=hi)]+=1
                ct[next(i for i,(lo,hi) in enumerate(TB) if lo<=t<=hi)]+=1
    return cd,ct
def trials():
    nd=np.zeros(len(DB),int); nt=np.zeros(len(TB),int)
    for (a,b) in PAIRS:
        f=SPLIT[(a,b)]
        for t in range(f+1,min(LEN[a],LEN[b])):
            nd[next(i for i,(lo,hi) in enumerate(DB) if lo<=t-f<=hi)]+=1
            nt[next(i for i,(lo,hi) in enumerate(TB) if lo<=t<=hi)]+=1
    return nd,nt

if __name__=='__main__':
    nd,nt=trials(); rd,rt=curve(d)
    lab=lambda B:[f'{lo}-{hi}' if hi<200 else f'{lo}+' for lo,hi in B]
    Pr(f'{len(PAIRS)} pairs (without E1/W1, E4/E5), {K} keys per model, Finnish Kalevala plaintext, real tree')
    Pr('real by distance t-f : '+'  '.join(f'{l}: {c}/{n}={c/n:.3f}' for l,c,n in zip(lab(DB),rd,nd)))
    Pr('real by position t   : '+'  '.join(f'{l}: {c}/{n}={c/n:.3f}' for l,c,n in zip(lab(TB),rt,nt)))
    models=[('random',None),('letter',None)]+[(f'progL L={L}',L) for L in (10,20,40)] \
           +[(f'deck s={s}',s) for s in (1,2,3,5,10)]+[('wordprog',None)]
    for name,s in models:
        r=random.Random(zlib.crc32(name.encode())); CD=[];CT=[]
        for k in range(K):
            P=plaintexts(r)
            if name=='random': sym=enc_random(P,r)
            elif name=='letter': sym=enc_letter(P,r)
            elif name.startswith('progL'): sym=enc_progL(P,r,s)
            elif name.startswith('deck'): sym=enc_deck(P,keygen('outside',s,r))
            else: sym=enc_word(P,r)
            cd,ct=curve(sym); CD.append(cd); CT.append(ct)
        Pr(f'\n{name}')
        for tag,C,real,n,L in (('distance',np.array(CD),rd,nd,lab(DB)),('position',np.array(CT),rt,nt,lab(TB))):
            mu=C.mean(0); var=C.var(0)+0.25
            G=lambda c:(((c-mu)**2)/var).sum(); Gr=G(real); Gs=np.array([G(c) for c in C])
            Pr(f'  {tag:8} rate: '+'  '.join(f'{l}: {m/x:.3f}' for l,m,x in zip(L,mu,n))
               +f'   | G {Gr:.1f}, P(G_sim>=G_real) {np.mean(Gs>=Gr):.3f}')
            Pr(f'  {"":8} P(<=real)/P(>=real): '+'  '.join(f'{l}: {np.mean(C[:,i]<=real[i]):.2f}/{np.mean(C[:,i]>=real[i]):.2f}' for i,l in enumerate(L)))
    open('out/decaycurve.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

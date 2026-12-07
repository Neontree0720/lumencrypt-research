"""§33: the three-branch agreements of §32 (positions 20, 22, 24 after the header splits) under the deck model.

 Plaintext generator that reproduces the REAL header tree: all messages start from one Finnish Kalevala pointer;
 at every position t where a real class (messages identical on 1..t-1) splits, the first subclass keeps the
 pointer and every other subclass jumps to a fresh random corpus pointer whose letter differs from its siblings'.
 So shared prefixes carry the same text and every branch continues as independent natural text after its split.
 (No shared template: that is the point of comparison.)

 Ciphers on the same plaintexts (position 0 = message ID kept outside, as in §24):
   deck s   : §24 'outside' deck model (common random base B, reversible, s swaps per letter), gak_first.keygen
   letter   : memoryless positional model, symbol = T_t(letter), T_t a random injective map per position
   wordprog : symbol = H(word index, word prefix), H random to 83 symbols (§16)
   mix q    : (argument 'mix', -> out/deckcoin_mix.txt) letter model where each new subclass starts a fresh
              key/table at its split with probability q (prog with a phrase restart at some splits)
 Note: with small s the deck output after k letters is about D0(B^(k-1)(B[y_L])) (last letter + position) until the
 trajectory hits a swapped card, so the deck model behaves like a positional letter model with memory.

 Metrics with opencoin.bylevel (same tree, same exclusions as §32; E1/W1 and E4/E5 merged):
   multi = number of (position, symbol) events shared by >= 3 branches; pair rate = agreeing unit pairs / trials.
   Real (3..30): multi 3, pairs 16/412 = 0.039.  Real (3..45): multi 3, pairs 25/922 = 0.027.
 Output out/deckcoin.txt.  First numeric argument = keys per model (default 1000)."""
import sys, random, zlib, hashlib
import numpy as np
_keep=sys.argv[:]; sys.argv=['x']
src=open('scripts/gak_first.py',encoding='utf-8').read()
exec(src[:src.index("if __name__=='__main__':\n")])
sys.argv=_a=_keep
import opencoin as oc
d=oc.d; M=oc.M
K=int(next((x for x in _a[1:] if x.isdigit()),'1000'))
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
T1MAX=45

def plaintexts(r):
    """message -> list of letters for positions 1..T1MAX (index 0 unused)"""
    ptr={m:None for m in M}; q0=r.randrange(len(fi)-200)
    for m in M: ptr[m]=q0
    P={m:[None] for m in M}
    for t in range(1,T1MAX+1):
        if t>1:
            for ms in oc.tree(t):                          # classes identical on 1..t-1
                by={}
                for m in ms: by.setdefault(d[m][t],[]).append(m)
                if len(by)>1:
                    subs=list(by.values()); used={fi[ptr[subs[0][0]]]}
                    for sub in subs[1:]:
                        while True:
                            q=r.randrange(len(fi)-200)
                            if fi[q] not in used: break
                        used.add(fi[q])
                        for m in sub: ptr[m]=q
        for m in M: P[m].append(fi[ptr[m]]); ptr[m]+=1
    return P

def enc_deck(P,key):
    PL,_,D0=key; o={}
    for m in M: o[m]=[0]+run(PL,None,D0,0,P[m][1:])[1:]
    return o
def enc_letter(P,r):
    T=[r.sample(range(83),NL) for _ in range(T1MAX+1)]
    return {m:[0]+[T[t][P[m][t]] for t in range(1,T1MAX+1)] for m in M}
def enc_word(P,r):
    salt=r.getrandbits(64); o={}
    for m in M:
        s=[0]; w=0; pre=()
        for t in range(1,T1MAX+1):
            x=P[m][t]; pre=pre+(x,)
            s.append(int.from_bytes(hashlib.blake2b(repr((salt,w,pre)).encode(),digest_size=8).digest(),'little')%83)
            if x==0: w+=1; pre=()                          # token 0 = space ends the word
        o[m]=s
    return o

def enc_mix(P,r,q):
    """letter model where every subclass, at the split that creates it, starts a fresh key/table with probability q
       (prog with a phrase restart at some splits: q=0 is 'letter', q=1 is close to random)"""
    tab={m:0 for m in M}; T={0:[r.sample(range(83),NL) for _ in range(T1MAX+1)]}; o={m:[0] for m in M}
    for t in range(1,T1MAX+1):
        for ms in (oc.tree(t) if t>1 else []):
            by={}
            for m in ms: by.setdefault(d[m][t],[]).append(m)
            if len(by)>1:
                for sub in by.values():
                    if r.random()<q:
                        k=len(T); T[k]=[r.sample(range(83),NL) for _ in range(T1MAX+1)]
                        for m in sub: tab[m]=k
        for m in M: o[m].append(T[tab[m]][t][P[m][t]])
    return o

def measure(sym):
    res={}
    for T1 in (30,45):
        lev,multi=oc.bylevel(T1,sym)
        res[T1]=(len(multi),sum(a for n,a in lev.values()),sum(n for n,a in lev.values()))
    return res

# sanity: every simulated set must reproduce the real header tree exactly where the real messages agree
def check_tree(sym):
    for t in range(1,T1MAX+1):
        for ms in oc.tree(t):
            for m in ms[1:]:
                if (d[m][t]==d[ms[0]][t])!=(sym[m][t]==sym[ms[0]][t]): return False
    return True

real=measure(d)
Pr(f'real: 3..30 multi {real[30][0]} pairs {real[30][1]}/{real[30][2]} = {real[30][1]/real[30][2]:.3f} | '
   f'3..45 multi {real[45][0]} pairs {real[45][1]}/{real[45][2]} = {real[45][1]/real[45][2]:.3f}')
Pr(f'{K} keys per model, one plaintext set per key (Finnish Kalevala), tree reproduced by construction\n')
models=[('letter',None)]+[(f'deck s={s}',s) for s in (1,2,3,5,8,10,20)]+[('wordprog',None)]
if 'mix' in _a: models=[(f'mix q={q}',q) for q in (0.2,0.35,0.5,0.65,0.8)]
for name,s in models:
    r=random.Random(zlib.crc32(name.encode())); R=[]; bad=0
    for k in range(K):
        P=plaintexts(r)
        if name.startswith('mix'): sym=enc_mix(P,r,s)
        else: sym=enc_deck(P,keygen('outside',s,r)) if s else enc_letter(P,r) if name=='letter' else enc_word(P,r)
        bad+= not check_tree(sym); R.append(measure(sym))
    row=[f'{name:11}']
    for T1 in (30,45):
        mu=np.array([x[T1][0] for x in R]); pr=np.array([x[T1][1]/x[T1][2] for x in R])
        rm,rp=real[T1][0],real[T1][1]/real[T1][2]
        row.append(f'3..{T1}: multi mean {mu.mean():.2f} P(>={rm}) {np.mean(mu>=rm):.3f} | pair rate mean {pr.mean():.3f}'
                   f' P(<={rp:.3f}) {np.mean(pr<=rp+1e-12):.3f} | joint P(multi>={rm} & rate<={rp:.3f}) {np.mean((mu>=rm)&(pr<=rp+1e-12)):.3f}')
    Pr('  '.join(row[:1])+' '+'\n            '.join(row[1:])+(f'   [tree mismatches {bad}]' if bad else ''))
open('out/deckcoin_mix.txt' if 'mix' in _a else 'out/deckcoin.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

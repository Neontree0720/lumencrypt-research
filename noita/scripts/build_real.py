"""Plaintext copy structure taken from the REAL data instead of sim2.build's guessed lengths (§14, §16.4).
 Positions that the real data shows to carry the same plaintext are tied together (union-find):
   - identical ciphertext runs (>=3) at the same alignment (headers, east-1/west-1, east-4/east-5)  [resync_all.py]
   - isomorph region pairs from data/regions.json with >= MINREP internal repeats (5 = strong only, 3 = all)
   Positions inside the difference gaps of identical-run pairs are NEVER tied (the plaintext differs there).
 Each class gets one letter; letters are drawn from a running Finnish Kalevala stream (spaces removed, a
 word-boundary flag kept) so that the FIRST occurrence of every passage is natural text and copies are exact.
 Phrase starts: position t starts a phrase if some copy of t (same class) has a predecessor outside the class of
 (msg, t-1)  -> table changes exactly where any copy of the passage begins (east-4 68 / east-5 69 / west-4 71).
 Then encrypt with several models and compare isomorph counts / fingerprints with the real data."""
import json, random, re, sys, itertools
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py').read().split("if __name__=='__main__':")[0])   # build, fp, regions, N, srr, make_shuffles, dens, dprof
REALS=json.load(open('data/seq.json')); KS=list(REALS); LEN={k:len(v) for k,v in REALS.items()}
REG=json.load(open('data/regions.json'))
def ident_runs():
    """identical runs (>=3) at the same alignment and the gaps between them (from resync_all.py logic)"""
    ties=[]; gaps=set()
    for k1,k2 in itertools.combinations(KS,2):
        a,b=REALS[k1],REALS[k2]; R=[]; t=0
        while t<min(len(a),len(b)):
            if a[t]==b[t]:
                u=t
                while u<min(len(a),len(b)) and a[u]==b[u]: u+=1
                if u-t>=3: R.append((t,u-1))
                t=u
            else: t+=1
        for s,e in R: ties.append((k1,s,k2,s,e-s+1))
        for (s1,e1),(s2,e2) in zip(R,R[1:]):
            for t in range(e1+1,s2): gaps.add((k1,t)); gaps.add((k2,t))
    return ties,gaps
def structure(minrep):
    par={}
    def f(x):
        par.setdefault(x,x)
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    def u(x,y):
        if x in gaps or y in gaps: return
        rx,ry=f(x),f(y)
        if rx!=ry: par[max(rx,ry)]=min(rx,ry)
    ties,gaps=ident_runs()
    for k1,s1,k2,s2,n in ties:
        for t in range(n): u((k1,s1+t),(k2,s2+t))
    for a,a0,a1,b,b0,b1,rep,_ in REG:
        if rep<minrep: continue
        for t in range(a1-a0+1):
            if a0+t<LEN[a] and b0+t<LEN[b]: u((a,a0+t),(b,b0+t))
    cls={(k,t):f((k,t)) for k in KS for t in range(1,LEN[k])}
    mem={}
    for x,c in cls.items(): mem.setdefault(c,[]).append(x)
    starts={k:{1} for k in KS}
    for k in KS:
        for t in range(2,LEN[k]):
            prev=cls[(k,t-1)]
            if any(t2==1 or cls.get((m2,t2-1))!=prev for m2,t2 in mem[cls[(k,t)]]): starts[k].add(t)
    return cls,starts,mem
def stream(path):
    s=open(path,encoding='utf-8').read().lower(); s=re.sub(r'[^a-zäö]+',' ',s).split()
    al='abcdefghijklmnopqrstuvwxyzäö'; L=[];B=[]
    for w in s:
        for j,ch in enumerate(w): L.append(al.index(ch)); B.append(j==0)
    return L,B
def plaintext(cls,mem,Ls,Bs,rng):
    """fill classes in reading order from a running stream; jump to a random stream offset at each new passage"""
    val={}; P={}; i=rng.randrange(len(Ls)-5000)
    for n,k in enumerate(KS):
        p=[60+n]; fl=[True]
        for t in range(1,LEN[k]):
            c=cls[(k,t)]
            if c not in val:
                if t>1 and cls[(k,t-1)] in val and len(mem[cls[(k,t-1)]])>1: i=rng.randrange(len(Ls)-5000)  # leaving a copy
                val[c]=(Ls[i],Bs[i]); i+=1
            p.append(val[c][0]); fl.append(val[c][1])
        P[k]=(p,fl)
    return P
# ---------------- encryption models (all: position 0 = message ID symbol) ----------------
def tab(salt,st):
    q=list(range(N)); random.Random(salt*1000003+st).shuffle(q); return q
def E_m7(P,starts,salt):
    S={}
    for k,(p,fl) in P.items():
        out=[p[0]]; st=1
        for t in range(1,len(p)):
            if t in starts[k]: st=t
            out.append(tab(salt,st)[p[t]])
        S[k]=out
    return S
def E_prog(P,starts,salt,kk=37):
    S={}
    for k,(p,fl) in P.items():
        out=[p[0]]; st=1
        for t in range(1,len(p)):
            if t in starts[k]: st=t
            out.append(tab(salt,st)[(p[t]+kk*(t-st))%N])
        S[k]=out
    return S
def E_gak(P,starts,salt):
    r=random.Random(salt); Psh=make_shuffles('0 in 4-cycle',40,r); D0=list(range(N)); r.shuffle(D0); S={}
    for k,(p,fl) in P.items():
        D=D0[:]; out=[p[0]]
        for x in p[1:]: Pl=Psh[x]; D=[D[Pl[i]] for i in range(N)]; out.append(D[0])
        S[k]=out
    return S
def E_wordprog(P,starts,salt):
    r=random.Random(salt); Psh=make_shuffles('random',83,r); R={}; S={}
    def Rm(m):
        if m not in R: q=list(range(N)); random.Random(salt*7+m).shuffle(q); R[m]=q
        return R[m]
    for k,(p,fl) in P.items():
        out=[p[0]]; st=1; m=0; W=list(range(N))
        for t in range(1,len(p)):
            if t in starts[k]: st=t; m=0; W=list(range(N))
            elif fl[t]: m+=1; W=Rm(m)[:]
            Pl=Psh[p[t]]; W=[W[Pl[j]] for j in range(N)]; out.append(tab(salt,st)[W[0]])
        S[k]=out
    return S
MODELS={'m7 (letter, table per phrase)':E_m7,'prog k=37 (§11.4)':E_prog,'GAK 0-in-4cyc s=40 (§14)':E_gak,'wordprog (§16)':E_wordprog}
if __name__=='__main__' and 'ideal' not in _a:
    sys.argv=_a
    Ls,Bs=stream('corpora/fi_kalevala.txt')
    print('REAL: dbl 0 | flat .52 | iso5 13 | iso3 31 | SR 1.05 | dens 73%')
    for minrep in (5,3):
        cls,starts,mem=structure(minrep)
        ncopy=sum(1 for c,v in mem.items() if len(v)>1); tied=sum(len(v) for v in mem.values() if len(v)>1)
        print(f'\n== copy structure from real (regions rep>={minrep} + identical runs): {tied} positions in {ncopy} shared classes; '
              f'phrase starts per msg: '+' '.join(f'{k[0]}{k[-1]}:{len(starts[k])}' for k in KS))
        for name,E in MODELS.items():
            rows=[]
            for seed in range(4):
                rng=random.Random(seed); P=plaintext(cls,mem,Ls,Bs,rng); S=E(P,starts,seed+1)
                d,p=fp(S); a,b=regions(S); rows.append((d,p,a,b,srr(S),dens(S)))
            av=lambda i:sum(x[i] for x in rows)/len(rows)
            print(f'  {name:30} dbl={av(0):4.1f} flat={av(1):.2f} iso5={av(2):5.1f} iso3={av(3):5.1f} SR={av(4):.2f} dens={av(5):4.1f}%  '
                  f'iso5 per seed={[x[2] for x in rows]}',flush=True)
# ---------------- boundary-free check: internal repeats inside each real strong-isomorph window ----------------
def window_repeats(model,p,fl,salt):
    """encode one passage from a fresh phrase start (one table, u from 0, word index 0); count repeat pairs d<=30"""
    P={'w':([0]+p,[True]+fl)}; st={'w':{1}}
    c=MODELS[model](P,st,salt)['w'][1:]
    return sum(1 for j in range(len(c)) for i in range(max(0,j-30),j) if c[i]==c[j])
def ideal(minrep=5,T=40):
    cls,starts,mem=structure(5); Ls,Bs=stream('corpora/fi_kalevala.txt')
    W=[(a,a0,a1,rep) for a,a0,a1,b,b0,b1,rep,_ in REG if rep>=minrep]
    print(f'\n== boundary-free: internal repeats (d<=30) in the {len(W)} real windows with rep>={minrep}; '
          f'real reps={[w[3] for w in W]} (mean {sum(w[3] for w in W)/len(W):.1f})')
    r0=random.Random(9); null=[]
    for _ in range(T):
        for a,a0,a1,rep in W:
            n=min(a1,LEN[a]-1)-a0+1; c=[r0.randrange(N)]
            while len(c)<n:
                x=r0.randrange(N)
                if x!=c[-1]: c.append(x)
            null.append(sum(1 for j in range(n) for i in range(max(0,j-30),j) if c[i]==c[j]))
    print(f'  {"uniform random symbols (no doubles)":34} mean={sum(null)/len(null):4.1f}  P(>=5)={sum(x>=5 for x in null)/len(null):.2f}  expected #windows>=5 = {len(W)*sum(x>=5 for x in null)/len(null):4.1f}')
    for name in MODELS:
        v=[]
        for seed in range(T):
            P=plaintext(cls,mem,Ls,Bs,random.Random(seed))
            for a,a0,a1,rep in W:
                hi=min(a1,LEN[a]-1)+1; v.append(window_repeats(name,P[a][0][a0:hi],P[a][1][a0:hi],seed+1))
        print(f'  {name:34} mean={sum(v)/len(v):4.1f}  P(>=5)={sum(x>=5 for x in v)/len(v):.2f}  expected #windows>=5 = {len(W)*sum(x>=5 for x in v)/len(v):4.1f}',flush=True)
if __name__=='__main__' and 'ideal' in _a: ideal(5); ideal(3)

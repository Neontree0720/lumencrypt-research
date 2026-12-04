"""§32 part 2: same-position agreements after the header tree branches.
 The nine messages share a header tree (§3.1, §24): all share 1-2, six share 3-5, four share 6-9, E4/E5/W4 share
 10-20, E1/E2/W1 share 3-24.  Where two branches have split, the positional alignment is still the one of the header.
 Under a memoryless letter model whose key/table continue, equal plaintext letters at the same position give equal
 symbols (rate about the letter IoC, 0.067-0.073, for unrelated continuations; more for variants).  Under GAK with
 unrelated shuffles the rate is 1/83.  Under wordprog only an equal (word index, prefix) gives an equal symbol.
 A. Real: units at position t = messages identical on 1..t; two units from different parents (split before t) agree
    if they show the same symbol.  Count over t = 3..T1.  Null: Monte Carlo with the same tree, random symbols,
    distinct within a parent.  Also without the two pairs already used in §17 (east-1/west-1, east-4/east-5).
 B. Corpus: pairs of corpus positions that start a word, share the first H letters and differ at H; rate of
    agreement (letter model L / wordprog W) in the next 20 letters, for H = 2, 5, 9, 20.  Compared with the real
    rate in the 20 positions after each message pair's split.
 C (argument 'depth'): agreements by split depth and positions where >= 3 branches share a symbol, against the null
    -> out/opencoin_depth.txt.   D (argument 'triple'): three-branch agreement rate, real vs corpus L / W
    -> out/opencoin_triple.txt.   Default run (A, B) -> out/opencoin.txt.  First numeric argument = Monte Carlo runs."""
import json, re, random, sys
import numpy as np
from collections import defaultdict
from scipy.stats import binom
d=json.load(open('data/seq.json')); M=list(d)
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
SKIP=({'east-1','west-1'},{'east-4','east-5'})
ALIAS={'west-1':'east-1','east-5':'east-4'}
def tree(t):
    par=defaultdict(list)
    for m in M: par[tuple(d[m][1:t])].append(m)
    return list(par.values())
def count(T1,skip,sym):
    tr=ag=0; ev=set()
    for t in range(3,T1+1):
        P=tree(t); U=[]
        for k,ms in enumerate(P):
            by=defaultdict(list)
            for m in ms: by[sym[m][t]].append(m)
            U+= [(k,s,mm) for s,mm in by.items()]
        for i in range(len(U)):
            for j in range(i+1,len(U)):
                if U[i][0]==U[j][0]: continue
                if skip and any({a,b} in SKIP for a in U[i][2] for b in U[j][2]): continue
                tr+=1
                if U[i][1]==U[j][1]: ag+=1; ev.add((t,U[i][1]))
    return ag,tr,len(ev)
def null(T1,skip,R,r):
    """same tree; at each position each parent's children get distinct random symbols"""
    res=[]
    for _ in range(R):
        sym={m:list(d[m]) for m in M}
        for t in range(3,T1+1):
            for ms in tree(t):
                by=defaultdict(list)
                for m in ms: by[d[m][t]].append(m)
                new=r.sample(range(83),len(by))
                for s_,(s,mm) in zip(new,by.items()):
                    for m in mm: sym[m][t]=s_
        res.append(count(T1,skip,sym))
    return res
if __name__=='__main__' and 'depth' not in sys.argv and 'triple' not in sys.argv:
    R=int(sys.argv[1]) if len(sys.argv)>1 else 300
    r=random.Random(0)
    for T1 in (30,45):
        for skip in (False,True):
            ag,tr,ne=count(T1,skip,d); N=null(T1,skip,R,r)
            Pr(f'A positions 3..{T1}{" without E1/W1, E4/E5" if skip else ""}: agreeing unit pairs {ag}/{tr} = {ag/tr:.4f}, distinct (position, symbol) events {ne}'
               f'   | null: mean pairs {np.mean([x[0] for x in N]):.1f}, mean events {np.mean([x[2] for x in N]):.1f}, '
               f'P(pairs>=real) = {np.mean([x[0]>=ag for x in N]):.3f}, P(events>=real) = {np.mean([x[2]>=ne for x in N]):.3f}')
    # events list
    P=[]
    for t in range(3,31):
        T_=tree(t);
        for i,a in enumerate(T_):
            for b in T_[i+1:]:
                sa={d[m][t] for m in a}; sb={d[m][t] for m in b}
                for s in sa&sb:
                    A=[m for m in a if d[m][t]==s]; B=[m for m in b if d[m][t]==s]
                    if not any({x,y} in SKIP for x in A for y in B): P.append(f'{t}:{s} {"/".join(A)} = {"/".join(B)}')
    Pr('  events (3..30, without E1/W1, E4/E5): '+'; '.join(P))
    # real per-pair rate in the 20 positions after the split
    rates={}
    for i in range(len(M)):
        for j in range(i+1,len(M)):
            a,b=d[M[i]],d[M[j]]; f=next(t for t in range(1,len(a)) if a[t]!=b[t])
            rates[(M[i],M[j])]=(f,sum(a[t]==b[t] for t in range(f+1,f+21)))
    byf=defaultdict(list)
    for (A,B),(f,k) in rates.items():
        if {A,B} not in SKIP: byf[f].append(k)
    Pr('  real: split position -> mean agreements in the next 20 (pairs): '+'  '.join(f'{f}: {np.mean(v)/20:.3f} ({len(v)})' for f,v in sorted(byf.items())))
    allk=[k for (A,B),(f,k) in rates.items() if {A,B} not in SKIP]
    Pr(f'  real overall (34 pairs, without E1/W1, E4/E5): {np.mean(allk)/20:.4f}   (1/83 = {1/83:.4f})')
    Pr(f'  E1/W1: {rates[("east-1","west-1")][1]}/20 after split at {rates[("east-1","west-1")][0]}   E4/E5: {rates[("east-4","east-5")][1]}/20 after split at {rates[("east-4","east-5")][0]}')
    # ---- B: corpus variant pairs
    for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt'):
        s=re.sub(r'[^a-zäöå]+',' ',open(path,encoding='utf-8').read().lower()).split()
        L=[];F=[]
        for w in s:
            for j,ch in enumerate(w): L.append(ch); F.append(j==0)
        n=len(L); row=[]
        for H in (2,5,9,20):
            idx=defaultdict(list)
            for i in range(n-H-21):
                if F[i]: idx[''.join(L[i:i+H])].append(i)
            rr=random.Random(H); lt=wt=cnt=0
            keys=[k for k,v in idx.items() if len(v)>1]
            for _ in range(20000):
                v=idx[rr.choice(keys)]; i,j=rr.sample(v,2)
                if abs(i-j)<H+21 or (L[i+H]==L[j+H] and F[i+H]==F[j+H]): continue
                # letter model: equal letters; wordprog: equal (word index, prefix) with phrase start at i / j
                mi=mj=0; si=sj=0; l_=w_=0
                for t in range(H+1):
                    if t and F[i+t]: mi+=1; si=t
                    if t and F[j+t]: mj+=1; sj=t
                for t in range(H+1,H+21):
                    if F[i+t]: mi+=1; si=t
                    if F[j+t]: mj+=1; sj=t
                    l_+= L[i+t]==L[j+t]
                    w_+= mi==mj and si==sj and L[i+si:i+t+1]==L[j+sj:j+t+1]
                lt+=l_; wt+=w_; cnt+=1
            row.append(f'H={H}: L {lt/cnt/20:.3f}  W {wt/cnt/20:.3f}')
        Pr(f'B {path.split("/")[-1]:16} agreement rate in the 20 letters after the split: '+'   '.join(row))
    open('out/opencoin.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')
# ---------------- C: split depth and multi-branch events (argument 'depth') ----------------
def split_of(a,b):
    return next(t for t in range(1,min(len(d[a]),len(d[b]))) if d[a][t]!=d[b][t])
def bylevel(T1,sym,skip=True):
    """per split depth of the two units' lineages: (trials, agreements); and positions where >= 3 parents share a symbol"""
    lev=defaultdict(lambda:[0,0]); multi=[]
    for t in range(3,T1+1):
        P=tree(t); U=[]
        for k,ms in enumerate(P):
            by=defaultdict(list)
            for m in ms: by[sym[m][t]].append(m)
            U+= [(k,s,mm) for s,mm in by.items()]
        for i in range(len(U)):
            for j in range(i+1,len(U)):
                if U[i][0]==U[j][0]: continue
                if skip and any({a,b} in SKIP for a in U[i][2] for b in U[j][2]): continue
                f=split_of(U[i][2][0],U[j][2][0]); lev[f][0]+=1; lev[f][1]+= U[i][1]==U[j][1]
        par=defaultdict(set)                       # branches sharing a symbol; E1/W1 and E4/E5 count as one branch
        for k,s,mm in U: par[s].add(min(ALIAS.get(m,m) for m in mm))
        multi+= [(t,s) for s,ks in par.items() if len(ks)>=3]
    return lev,multi
if __name__=='__main__' and 'depth' in sys.argv:
    r=random.Random(5)
    for T1 in (30,45):
        lev,multi=bylevel(T1,d)
        Pr(f'C positions 3..{T1} (without E1/W1, E4/E5): split depth -> agreements/trials: '+'  '.join(f'{f}: {a}/{n} ({a/n:.3f})' for f,(n,a) in sorted(lev.items()))+f'   | symbols shared by >= 3 branches: {multi}')
        NM=[];NL=defaultdict(list)
        for _ in range(int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 300):
            sym={m:list(d[m]) for m in M}
            for t in range(3,T1+1):
                for ms in tree(t):
                    by=defaultdict(list)
                    for m in ms: by[d[m][t]].append(m)
                    for s_,(s,mm) in zip(r.sample(range(83),len(by)),by.items()):
                        for m in mm: sym[m][t]=s_
            l2,m2=bylevel(T1,sym); NM.append(len(m2))
            for f,(n,a) in l2.items(): NL[f].append(a)
        Pr(f'   null: mean multi-branch events {np.mean(NM):.2f}, P(>= {len(multi)}) = {np.mean([x>=len(multi) for x in NM]):.3f};  '
           +'  '.join(f'depth {f}: P(>= {lev[f][1]}) = {np.mean([x>=lev[f][1] for x in NL[f]]):.3f}' for f in sorted(lev)))
    open('out/opencoin_depth.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')
# ---------------- D: three-branch agreements, real vs corpus (argument 'triple') ----------------
def real_triples(T1):
    """one representative per branch (class identical on 1..t-1); triples without a known resync pair; all three equal at t"""
    n=k=0; ev=[]
    for t in range(3,T1+1):
        reps=[ms[0] for ms in tree(t)]
        for a in range(len(reps)):
            for b in range(a+1,len(reps)):
                for c in range(b+1,len(reps)):
                    T=(reps[a],reps[b],reps[c])
                    if any({x,y} in SKIP for x in T for y in T): continue
                    n+=1
                    if d[T[0]][t]==d[T[1]][t]==d[T[2]][t]: k+=1; ev.append((t,)+T)
    return k,n,ev
if __name__=='__main__' and 'triple' in sys.argv:
    for T1 in (30,45):
        k,n,ev=real_triples(T1); Pr(f'D real positions 3..{T1}: three-branch agreements {k}/{n} = {k/n:.5f}   (random 1/83^2 = {1/83**2:.5f})  {ev}')
    for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt'):
        s=re.sub(r'[^a-zäöå]+',' ',open(path,encoding='utf-8').read().lower()).split()
        L=[];F=[]
        for w in s:
            for j,ch in enumerate(w): L.append(ch); F.append(j==0)
        n=len(L); row=[]
        for H in (2,5,9):
            idx=defaultdict(list)
            for i in range(n-H-21):
                if F[i]: idx[''.join(L[i:i+H])].append(i)
            keys=[k_ for k_,v in idx.items() if len(v)>2]; rr=random.Random(H); lt=wt=cnt=0
            def key(i,t):
                m=0; st=0
                for u in range(1,t+1):
                    if F[i+u]: m+=1; st=u
                return m,''.join(L[i+st:i+t+1])
            for _ in range(20000):
                tri=rr.sample(idx[rr.choice(keys)],3) if True else None
                if min(abs(x-y) for x in tri for y in tri if x!=y)<H+21: continue
                if len({(L[i+H],F[i+H]) for i in tri})<3: continue      # all three differ right after the shared part
                for t in range(H+1,H+21):
                    lt+= L[tri[0]+t]==L[tri[1]+t]==L[tri[2]+t]
                    wt+= key(tri[0],t)==key(tri[1],t)==key(tri[2],t)
                cnt+=20
            row.append(f'H={H}: L {lt/cnt:.5f}  W {wt/cnt:.5f}')
        Pr(f'D {path.split("/")[-1]:16} three-way agreement rate per position after a three-way split: '+'   '.join(row))
    open('out/opencoin_triple.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

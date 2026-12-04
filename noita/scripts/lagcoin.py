"""§32: are the same-position agreements of east-5/west-4 (55, 58, 64, 72, 111; 5 in 89 positions after 25) real?
 1. Kappa test: same-position agreements of every message pair at every shift -40..40, counted only after the shared
    opening of that alignment (after the last run of >= 3 equal symbols, and from position T0).  Shift 0 against the
    other shifts (empirical null: |shift| > 10).
 2. Look-elsewhere: per shift, the smallest per-pair binomial p over the 36 pairs; how often does a far shift reach
    the east-5/west-4 value?
 3. Lag coincidences inside isomorph copies: for each region pair (A[a0+u] ~ B[b0+u]) count A[a0+u] == B[b0+u+lag].
    lag 0 is §28 (0 in 365 for the strong ones).  If the copies share a positional key and one table, lag-d
    coincidences mark plaintext letters equal at distance d (doubled letters for d = 1) and would exceed 1/83.
    Null: far lags (10 <= |lag| <= 30) of the same windows.
 4. The east-4 / east-5 / west-4 block: west-4 48..66 carries the repeat pattern of east-4 46..64 (shift +2), the
    same three-way front phrase as family B behind it.  Agreements are read through those copy maps."""
import json, sys
from scipy.stats import binom
d=json.load(open('data/seq.json')); M=list(d); REG=json.load(open('data/regions.json'))
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
def runs(a,b,sh,minlen=3):
    n=len(a); eq=[0<=t+sh<len(b) and a[t]==b[t+sh] for t in range(n)]; R=[]; t=0
    while t<n:
        if eq[t]:
            u=t
            while u<n and eq[u]: u+=1
            if u-t>=minlen: R.append((t,u-1))
            t=u
        else: t+=1
    return R
def cells(sh,T0):
    """per pair: (matches, positions) after the shared opening"""
    res={}
    for i in range(len(M)):
        for j in range(i+1,len(M)):
            a,b=d[M[i]],d[M[j]]; R=runs(a,b,sh); start=max(T0,(R[-1][1]+2) if R else 1)
            pos=[t for t in range(start,len(a)) if T0<=t+sh<len(b)]
            res[(M[i],M[j])]=([t for t in pos if a[t]==b[t+sh]],len(pos))
    return res
# ---- 1 + 2
for T0 in (1,26,45):
    C={sh:cells(sh,T0) for sh in range(-40,41)}
    tot={sh:(sum(len(m) for m,_ in c.values()),sum(n for _,n in c.values())) for sh,c in C.items()}
    fk=sum(k for s,(k,n) in tot.items() if abs(s)>10); fn=sum(n for s,(k,n) in tot.items() if abs(s)>10); fr=fk/fn
    k,n=tot[0]; r0=k/n
    Pr(f'1. from position {T0:2d}: shift 0 {k}/{n} = {r0:.4f}   far shifts {fr:.4f}   p = {binom.sf(k-1,n,fr):.2g}   rank {1+sum(kk/nn>r0 for kk,nn in tot.values())}/81')
    if T0==26:
        # deduplicate agreements that are the same event seen through two copies of one message (east-1 = west-1 37..49,
        # east-4 = east-5 at shared positions): count distinct (position, symbol) per message group
        ev=set()
        for (A,B),(m,_) in C[0].items():
            for t in m: ev.add((t,d[A][t]))
        Pr(f'   shift 0 distinct (position, symbol) events: {len(ev)} (of {k} pair agreements)')
        pmin={sh:min(binom.sf(len(m)-1,n,fr) if m else 1 for m,n in c.values()) for sh,c in C.items()}
        m,n=C[0][('east-5','west-4')]; p54=binom.sf(len(m)-1,n,fr)
        far=[s for s in C if abs(s)>10]
        Pr(f'2. east-5/west-4 shift 0: {len(m)}/{n} {m}  p = {p54:.2g}  (x36 pairs = {36*p54:.2f});'
           f' far shifts whose best pair is at least as extreme: {sum(pmin[s]<=p54 for s in far)}/{len(far)}')
# ---- 3: lag coincidences inside isomorph copies
def lagcount(regs,lag):
    k=n=0
    for a,a0,a1,b,b0,b1,rep,_ in regs:
        L=min(a1-a0,b1-b0)+1; L=min(L,len(d[a])-a0,len(d[b])-b0)
        for u in range(L):
            if 0<=u+lag<L: n+=1; k+= d[a][a0+u]==d[b][b0+u+lag]
    return k,n
for name,regs in (('strong (rep>=5)',[r for r in REG if r[6]>=5]),('all regions',REG)):
    far=[lagcount(regs,l) for l in range(-30,31) if abs(l)>=10]; fr=sum(k for k,_ in far)/sum(n for _,n in far)
    Pr(f'3. {name}: {len(regs)} pairs; far-lag rate {fr:.4f}')
    Pr('   lag : '+'  '.join(f'{l:+d} {k}/{n}' for l in range(-5,6) for k,n in [lagcount(regs,l)]))
    k1=sum(lagcount(regs,l)[0] for l in (-1,1)); n1=sum(lagcount(regs,l)[1] for l in (-1,1))
    Pr(f'   lag +-1 together: {k1}/{n1} = {k1/n1:.4f}  p(>=) = {binom.sf(k1-1,n1,fr):.2g}')
# ---- 4: the east-4 / east-5 / west-4 block
e4,e5,w4=d['east-4'],d['east-5'],d['west-4']
def mapcheck(a,b,sh,lo,hi):
    f={};g={};conf=[];bad=[]
    for t in range(lo,min(hi,len(a)-1,len(b)-1-sh)+1):
        x,y=a[t],b[t+sh]
        if x in f or y in g:
            (conf if (f.get(x)==y and g.get(y)==x) else bad).append(t); continue
        f[x]=y;g[y]=x
    return conf,bad
Pr('4. copy maps (confirming repeats / conflicts):')
for nm,a,b,sh,lo,hi in (('e4->e5',e4,e5,1,46,67),('e4->w4',e4,w4,2,46,64),('e5->w4',e5,w4,1,47,65),
                        ('e4->e5',e4,e5,1,68,97),('e4->w4',e4,w4,3,68,97),('e5->w4',e5,w4,2,69,98)):
    c,b_=mapcheck(a,b,sh,lo,hi); Pr(f'   {nm} shift +{sh} {lo}-{hi}: confirm {c}  conflicts {b_}')
for nm,a,b in (('e4/e5',e4,e5),('e4/w4',e4,w4),('e5/w4',e5,w4)):
    Pr(f'   same position {nm}: front phrase 46-66 {[t for t in range(46,67) if a[t]==b[t]]}   family B 68-98 {[t for t in range(68,99) if a[t]==b[t]]}   after 99 {[t for t in range(99,min(len(a),len(b))) if a[t]==b[t]]}')
open('out/lagcoin.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

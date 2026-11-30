import json
from collections import Counter, defaultdict
S=json.load(open('data/seq.json'))
def ioc(seq,m=83):
    c=Counter(seq); N=len(seq); return sum(v*(v-1) for v in c.values())/(N*(N-1))*m if N>1 else 0
# remove positions where a message agrees with an earlier message at same position (dedupe shared text)
ks=list(S); keep={}
for i,k in enumerate(ks):
    keep[k]=[(p,v) for p,v in enumerate(S[k]) if not any(p<len(S[j]) and S[j][p]==v for j in ks[:i])]
print('kept',sum(len(v) for v in keep.values()))
res=[]
for p in range(1,27):
    cols=defaultdict(list)
    for k in ks:
        for pos,v in keep[k]: cols[pos%p].append(v)
    res.append((p,round(sum(ioc(c) for c in cols.values())/p,3)))
print('dedup periodic IoC',res)
# expected small-sample random baseline per period
import random
base=[]
allk=[v for k in ks for _,v in keep[k]]
for p in (1,10,20,26):
    t=0
    for _ in range(50):
        x=allk[:]; random.shuffle(x); cols=defaultdict(list)
        for i,v in enumerate(x): cols[i%p].append(v)
        t+=sum(ioc(c) for c in cols.values())/p
    base.append((p,round(t/50,3)))
print('shuffled baseline',base)
# isomorphs: length-L windows whose repetition pattern is non-trivial and shared
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
L=12; d=defaultdict(list)
for k,s in S.items():
    for i in range(len(s)-L+1):
        w=s[i:i+L]; pt=pat(w)
        if len(set(w))<=L-3: d[pt].append((k,i))
iso=[(pt,v) for pt,v in d.items() if len(set(v))>1 and len({S[k][i:i+L].__str__() for k,i in v})>1]
print('isomorph patterns L=12 (>=3 repeats inside window), distinct-content occurrences:')
for pt,v in iso[:10]: print(pt,v)

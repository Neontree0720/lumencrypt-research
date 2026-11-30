import json, math, random
from collections import Counter
S=json.load(open('data/seq.json')); allv=sum(S.values(),[])
N=len(allv); c=Counter(allv)
ioc=sum(v*(v-1) for v in c.values())/(N*(N-1))
print('total',N,'distinct',len(c),'IoC',round(ioc,5),'x83=',round(ioc*83,3),'(random=1.0, English 26-letter ~1.73 on 26 scale)')
print('min/max freq',min(c.values()),max(c.values()))
print('top',c.most_common(8)); print('bottom',c.most_common()[-8:])
dbl=sum(1 for s in S.values() for a,b in zip(s,s[1:]) if a==b)
exp=sum(len(s)-1 for s in S.values())/83
print('doubled consecutive:',dbl,'expected random ~',round(exp,1))
# gap-2 repeats
for g in (2,3):
    r=sum(1 for s in S.values() for a,b in zip(s,s[g:]) if a==b); print(f'repeat at distance {g}:',r)
# shared prefixes
ks=list(S)
print('\nshared prefix length matrix (after position 0):')
for a in ks:
    row=[]
    for b in ks:
        n=0
        for x,y in zip(S[a][1:],S[b][1:]):
            if x!=y: break
            n+=1
        row.append(n)
    print(f'{a:7}',row)
# positional equality between pairs
print('\npositions where pairs agree (beyond prefix):')
for i,a in enumerate(ks):
    for b in ks[i+1:]:
        eq=[p for p,(x,y) in enumerate(zip(S[a],S[b])) if x==y]
        if len(eq)>3: print(a,b,len(eq),eq)

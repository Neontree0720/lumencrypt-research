"""Family-level check: the isomorph patterns PA_long (23) and PB (30) carry 10 internal repeat pairs; 3 are at d=4.
 Null: random no-double sequences over 83 symbols of the same length conditioned on the same repeat count.
 Reports P(#d4 >= observed) and the look-elsewhere version P(max_d #pairs at one distance >= observed max)."""
import json, random
from collections import Counter
P=json.load(open('data/patterns.json'))
def pairs(s): return [j-i for i in range(len(s)) for j in range(i+1,len(s)) if s[i]==s[j]]
obs={k:pairs(P[k]) for k in ('PA_long','PB')}
allobs=obs['PA_long']+obs['PB']; print('observed pair distances:',obs)
c=Counter(allobs); print('d4 count',c[4],'| max count at one distance',max(c.values()))
def sample(n,npairs,r):
    while True:
        s=[r.randrange(83)]
        for _ in range(n-1):
            x=r.randrange(83)
            while x==s[-1]: x=r.randrange(83)
            s.append(x)
        p=pairs(s)
        if len(p)==npairs: return p
r=random.Random(0); T=20000; g4=gmax=0
for _ in range(T):
    d=sample(23,len(obs['PA_long']),r)+sample(30,len(obs['PB']),r); cc=Counter(d)
    g4+=cc[4]>=c[4]; gmax+=max(cc.values())>=max(c.values())
print(f'P(d4 >= {c[4]}) = {g4/T:.4f}   look-elsewhere P(some d has >= {max(c.values())}) = {gmax/T:.4f}')

import json, random, sys
sys.argv=['x']
from sim2 import *
def srr(S,W=12):
    # ratio of observed short-range repeats (distance 2..W) to shuffled expectation, using deduped-ish: unique messages only
    obs=sum(1 for s in S.values() for i in range(len(s)) for j in range(i+2,min(len(s),i+W+1)) if s[i]==s[j])
    exp=0
    for _ in range(20):
        T={k:random.sample(v,len(v)) for k,v in S.items()}
        exp+=sum(1 for s in T.values() for i in range(len(s)) for j in range(i+2,min(len(s),i+W+1)) if s[i]==s[j])
    return obs/(exp/20)

if False:
    v=[]
    for seed in range(3):
        rng=random.Random(seed); txt=nodbl(GEN[name](rng)); PT=build(txt,rng)
        S={k:m7(*PT[k],seed+1) for k in PT}; v.append(srr(S))
    print(f'{name:36} short-range repeat ratio = {sum(v)/3:.2f}')

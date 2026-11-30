import json, itertools
from collections import Counter
T=json.load(open('data/tri.json'))   # triangles with raw eye values (0 c,1 u,2 r,3 d,4 l)
# Test 1: relabel directions (120 perms) x reading orders (36): which give max<=82 / contiguous?
P3=list(itertools.permutations(range(3)))
hits=[]
for lab in itertools.permutations(range(5)):
    for pd in P3:
        for pu in P3:
            vals=[]
            for k,v in T.items():
                for tr,kind in v:
                    p=pd if kind=='D' else pu
                    a,b,c=[lab[tr[i]] for i in p]; vals.append(25*a+5*b+c)
            mx=max(vals); n=len(set(vals))
            if mx<=90: hits.append((mx,n,lab,pd,pu))
hits.sort()
print('labelings/orders with max<=90:',len(hits))
for h in hits[:10]: print(h)

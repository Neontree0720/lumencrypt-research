import json, itertools
T=json.load(open('data/tri.json'))
res=[]
P=list(itertools.permutations(range(3)))
for pd in P:
  for pu in P:
    vals=[]
    for k,v in T.items():
      for tr,kind in v:
        p=pd if kind=='D' else pu
        a,b,c=[tr[i] for i in p]; vals.append(25*a+5*b+c)
    res.append((max(vals),len(set(vals)),pd,pu))
res.sort()
for r in res[:8]: print(r)

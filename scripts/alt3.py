import json
from collections import Counter
S=json.load(open('data/seq.json')); M=json.load(open('data/eyes.json'))
tot={k:sum(len(r['v']) for r in v) for k,v in M.items()}
print('eyes per message:',tot)
for g in (2,3,4,5,6): print(f' divisible by {g}:',all(n%g==0 for n in tot.values()))
allv=sum(S.values(),[])
# digit distributions vs expectation if values uniform on 0..82
exp=[Counter() for _ in range(3)]
for v in range(83):
    for i,d in enumerate((v//25,(v//5)%5,v%5)): exp[i][d]+=len(allv)/83
obs=[Counter() for _ in range(3)]
for v in allv:
    for i,d in enumerate((v//25,(v//5)%5,v%5)): obs[i][d]+=1
for i in range(3):
    print(f'digit {i}: obs',[obs[i][d] for d in range(5)],' exp(uniform 0-82)',[round(exp[i][d]) for d in range(5)])
# chi-square of value frequencies vs uniform
c=Counter(allv); e=len(allv)/83
chi=sum((c[v]-e)**2/e for v in range(83)); print('chi2 values vs uniform (df=82):',round(chi,1))

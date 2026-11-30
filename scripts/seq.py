import json
T=json.load(open('data/tri.json'))
S={}
for k,v in T.items():
    s=[]
    for tr,kind in v:
        a,b,c=(tr[0],tr[1],tr[2]) if kind=='D' else (tr[1],tr[0],tr[2])
        s.append(25*a+5*b+c)
    S[k]=s
json.dump(S,open('data/seq.json','w'))
for k,s in S.items(): print(k,len(s),' '.join(map(str,s)))

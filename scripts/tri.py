import json, itertools
from collections import Counter
M=json.load(open('data/eyes.json'))
def triangles(rows):
    out=[]
    for i in range(0,len(rows),2):
        t,b=rows[i]['v'],rows[i+1]['v']
        n=max(len(t),len(b))
        for g in range(0,n,3):
            # down-pointing: t[g],t[g+1],b[g] ; up-pointing: b[g+1],b[g+2],t[g+2]
            A=[t[g] if g<len(t) else None, t[g+1] if g+1<len(t) else None, b[g] if g<len(b) else None]
            B=[b[g+1] if g+1<len(b) else None, b[g+2] if g+2<len(b) else None, t[g+2] if g+2<len(t) else None]
            for tr,kind in ((A,'D'),(B,'U')):
                if all(x is None for x in tr): continue
                out.append((tr,kind))
    return out
T={k:triangles(v) for k,v in M.items()}
for k,v in T.items():
    inc=[x for x in v if None in x[0]]
    print(k,len(v),'incomplete:',inc)
json.dump({k:[ [tr,kind] for tr,kind in v] for k,v in T.items()},open('data/tri.json','w'))

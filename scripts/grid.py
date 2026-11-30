import numpy as np, json
from ext2 import extract
from collections import Counter
def classify(p):
    ys,xs=np.nonzero(p); cy,cx=ys.mean(),xs.mean()
    if abs(cy-3)<.3 and abs(cx-5)<.3: return 0
    if cy<2.8: return 1
    if cx>5.2: return 2
    if cy>3.2: return 3
    return 4
msgs={}
for path,names in [('data/east.webp',['east-1','east-2','east-3','east-4','east-5']),
                   ('data/west.webp',['west-1','west-2','west-3','west-4'])]:
    tmpl,res=extract(path)
    ys=sorted(set(r[0] for r in res))
    # group rows into messages by gap
    groups=[[ys[0]]]
    for y in ys[1:]:
        (groups[-1].append(y) if y-groups[-1][-1]<=10 else groups.append([y]))
    assert len(groups)==len(names),(len(groups),[ (g[0],len(g)) for g in groups])
    for name,g in zip(names,groups):
        xs0=min(r[1] for r in res if r[0] in g)
        rows=[]
        for y in g:
            rr=sorted((r[1],classify(r[2])) for r in res if r[0]==y)
            xs=[x for x,_ in rr]; d=np.diff(xs)
            assert all(dd==12 for dd in d),(name,y,set(d))
            rows.append({'x0':xs[0]-xs0,'v':[c for _,c in rr]})
        msgs[name]=rows
json.dump(msgs,open('data/eyes.json','w'))
for k,rows in msgs.items():
    print(k,len(rows),[ (r['x0'],len(r['v'])) for r in rows])

import json
S=json.load(open('data/seq.json'))
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
def win(k,p,a,b): return S[k][p+a:p+b+1]
cands={
 'PA_long':[('east-2',37),('east-2',72),('west-1',62)], # u range
 'PA_core':[('east-1',32),('east-1',60),('east-2',37),('east-2',72),('east-3',93),('west-1',62)],
 'PB':[('east-4',68),('east-5',69),('west-4',71)],
}
rng={'PA_long':(2,24),'PA_core':(0,15),'PB':(0,29)}
P={}
for name,occ in cands.items():
    a,b=rng[name]; ps={pat(win(k,p,a,b)) for k,p in occ}
    assert len(ps)==1,(name,ps)
    pt=ps.pop(); P[name]=pt
    pairs=[(i,j) for i in range(len(pt)) for j in range(i+1,len(pt)) if pt[i]==pt[j]]
    print(name,'len',len(pt),'distinct',max(pt)+1,'equal pairs',pairs)
json.dump(P,open('data/patterns.json','w'))

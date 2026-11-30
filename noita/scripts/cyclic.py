"""Test the 'key changes linearly with absolute position' family:
   c_t = sigma(p_t + k*t)   (or any c_t = psi^t(sigma(p_t)) )
 => the map between two occurrences of the same phrase at absolute offset D is psi^D,
    i.e. ALL isomorph maps are powers of ONE permutation psi (cyclic group).
 Testable: M_a o M_b == M_(a+b) on symbols, for maps coming from different occurrence pairs."""
import json, itertools
S=json.load(open('data/seq.json'))
FAM={'A':([('east-1',32),('east-1',60),('east-2',37),('east-2',72),('east-3',93),('west-1',62)],0,15),
     'B':([('east-4',68),('east-5',69),('west-4',71)],0,29)}
def mp(o1,o2,a,b):
    m={}
    for u in range(a,b+1):
        x,y=S[o1[0]][o1[1]+u],S[o2[0]][o2[1]+u]
        assert m.get(x,y)==y; m[x]=y
    return m
maps=[]   # (delta, occ_from, occ_to, dict)
for fam,(occ,a,b) in FAM.items():
    for o1,o2 in itertools.permutations(occ,2):
        maps.append((o2[1]-o1[1],o1,o2,mp(o1,o2,a,b),fam))
print('maps:',len(maps),' deltas:',sorted({m[0] for m in maps}))
agree=dis=0; detail=[]
for (d1,f1,t1,m1,fa),(d2,f2,t2,m2,fb) in itertools.product(maps,repeat=2):
    comp={x:m2[m1[x]] for x in m1 if m1[x] in m2}
    if not comp: continue
    for d3,f3,t3,m3,fc in maps:
        if d3!=d1+d2: continue
        if f3==f1 and t3==t2 and t1==f2: continue     # pure column chain -> trivially consistent
        for x in comp:
            if x in m3:
                ok=comp[x]==m3[x]; agree+=ok; dis+=not ok
                detail.append((d1,d2,ok))
n=agree+dis
print(f'non-trivial composition checks: {n}, agree={agree}, disagree={dis}, agree-rate={agree/max(n,1):.3f}  (chance ~ {1/82:.3f}, model predicts 1.000)')
# cycle structure: psi^D for D!=0 must be fixed-point-free & (if psi is a conjugated +k shift on Z83) an 83-cycle
fp=sum(1 for d,f,t,m,_ in maps if d!=0 for x in m if m[x]==x)
short=[]
for d,f,t,m,_ in maps:
    for x in m:
        seen=[x];y=m[x]
        while y in m and y not in seen: seen.append(y); y=m[y]
        if y==x and len(seen)<83: short.append((d,f,t,len(seen)))
print('fixed points in nonzero-offset maps:',fp,' short closed cycles found:',len(short), short[:8])

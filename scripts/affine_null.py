"""Fair null for affine_group.py: keep the real families' repeat patterns and positions,
   but give every occurrence an INDEPENDENT random table (no group structure). Same exclusions."""
import json, itertools, random
S=json.load(open('data/seq.json'))
FAM={'A':([('east-1',32),('east-1',60),('east-2',37),('east-2',72),('east-3',93),('west-1',62)],0,15),
     'B':([('east-4',68),('east-5',69),('west-4',71)],0,29)}
def pat(w):
    m={};return [m.setdefault(x,len(m)) for x in w]
def stat(occsyms):
    # occsyms: dict fam -> list of (occ, symbol list over the span)
    maps=[]
    for fam,lst in occsyms.items():
        for (o1,s1),(o2,s2) in itertools.permutations(lst,2):
            maps.append((dict(zip(s1,s2)),o1,o2))
    comp=lambda m1,m2:{x:m2[m1[x]] for x in m1 if m1[x] in m2}
    prods=[(comp(m1,m2),f1,t2) for (m1,f1,t1),(m2,f2,t2) in itertools.product(maps,repeat=2) if t1!=f2 and f1!=t2]
    allel=maps+[p for p in prods if len(p[0])>=3]
    chk=vio=0
    for (a,fa,ta),(b,fb,tb) in itertools.combinations(allel,2):
        if (fa,ta)==(fb,tb): continue
        common=[x for x in a if x in b]
        if len(common)<3: continue
        eq=sum(a[x]==b[x] for x in common)
        if eq>=2: chk+=1; vio+= eq<len(common)
    return chk,vio
real={f:[(o,S[o[0]][o[1]+a:o[1]+b+1]) for o in occ] for f,(occ,a,b) in FAM.items()}
print('REAL:',stat(real))
r=random.Random(1); res=[]
for t in range(200):
    sim={}
    for f,(occ,a,b) in FAM.items():
        p=pat(S[occ[0][0]][occ[0][1]+a:occ[0][1]+b+1]); sim[f]=[]
        for o in occ:
            tab=r.sample(range(83),max(p)+1); sim[f].append((o,[tab[i] for i in p]))
    res.append(stat(sim))
import statistics
c=[x[0] for x in res]
print('NULL (independent random tables, 200 runs): checks mean %.2f, P(checks==0)=%.2f, violations always == checks: %s'%(statistics.mean(c),sum(x==0 for x in c)/len(c),all(x[0]==x[1] for x in res)))

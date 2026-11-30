"""Model family: c_t = sigma( a_t * p_t + b_t ) mod 83, sigma fixed (unknown), a_t,b_t any key streams.
 Isomorph maps then lie in G = sigma AGL(1,83) sigma^-1, a SHARPLY 2-TRANSITIVE group:
   two elements that agree on 2 points are identical; a non-identity element has <=1 fixed point.
 Test on observed maps and on products of two maps (any element of G)."""
import json, itertools, random
exec(open('scripts/cyclic.py').read().split("print('maps:'")[0])
def inv(m): return {v:k for k,v in m.items()}
def comp(m1,m2): return {x:m2[m1[x]] for x in m1 if m1[x] in m2}   # m2 after m1
els=[(f'{f[0][0]}{f[0][-1]}@{f[1]}->{t[0][0]}{t[0][-1]}@{t[1]}',m,f,t) for d,f,t,m,_ in maps]
# include products g2∘g1 of maps from different families/pairs
prods=[]
for (n1,m1,f1,t1),(n2,m2,f2,t2) in itertools.product(els,repeat=2):
    if t1==f2 or f1==t2: continue
    c=comp(m1,m2)
    if len(c)>=3: prods.append((n1+' then '+n2,c,f1,t2))
allel=els+prods
print('elements: observed',len(els),' products(>=3 pts)',len(prods))
viol=[];checks=0
for (na,a,fa,ta),(nb,b,fb,tb) in itertools.combinations(allel,2):
    if (fa,ta)==(fb,tb): continue
    common=[x for x in a if x in b]
    if len(common)<3: continue
    eq=[x for x in common if a[x]==b[x]]
    if len(eq)>=2:
        checks+=1
        if len(eq)<len(common): viol.append((na,nb,len(eq),len(common)))
print('pairs agreeing on >=2 points (must then agree everywhere):',checks,' violations:',len(viol))
for v in viol[:6]: print('  ',v)
# >1 fixed point in any element => not identity, so violates (non-identity has <=1 fixed point)
fpv=[(n,[x for x in m if m[x]==x]) for n,m,_,_ in allel if sum(m[x]==x for x in m)>=2 and any(m[x]!=x for x in m)]
print('elements with >=2 fixed points but not identity:',len(fpv)); [print('  ',f) for f in fpv[:4]]
# chance baseline: same test on random bijection partial maps with same domain sizes
r=random.Random(0); base=[]
for _ in range(20):
    rel=[]
    for n,m,_,_ in els:
        img=r.sample(range(83),len(m)); rel.append(dict(zip(m.keys(),img)))
    rp=[comp(a,b) for a,b in itertools.product(rel,repeat=2)]; rp=[c for c in rp if len(c)>=3]
    al=rel+rp; c=0;v=0
    for a,b in itertools.combinations(al,2):
        common=[x for x in a if x in b]
        if len(common)<3: continue
        eq=sum(a[x]==b[x] for x in common)
        if eq>=2: c+=1; v+= eq<len(common)
    base.append((c,v))
print('random-map baseline (checks, violations) avg:',tuple(round(sum(z)/len(z),1) for z in zip(*base)))

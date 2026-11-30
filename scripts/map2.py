import json, itertools
S=json.load(open('data/seq.json')); P=json.load(open('data/isopairs.json'))
def d5(v): return (v//25,(v//5)%5,v%5)
res=[]
for k1,a,k2,b,n,r,same in P[:7]:
    x=S[k1][a:a+n]; y=S[k2][b:b+n]
    pairs=sorted(set(zip(x,y)))
    # affine mod 83
    best=0
    for m in range(1,83):
        for c in range(83):
            s=sum((m*p+c)%83==q for p,q in pairs)
            best=max(best,s)
    # affine on value mod 83 with inverse/power (x->m*x^e)? skip; digitwise: per digit position a fixed map of 0..4
    ok_digit=all(len({(d5(p)[i],d5(q)[i]) for p,q in pairs if d5(p)[i]==dv})<=1 for i in range(3) for dv in range(5))
    # how many digit positions are unchanged
    unchanged=[sum(d5(p)[i]==d5(q)[i] for p,q in pairs) for i in range(3)]
    print(f'{k1}@{a}->{k2}@{b}: distinct pairs {len(pairs)}, best affine fit {best}/{len(pairs)}, digitwise-consistent {ok_digit}, same-digit counts {unchanged}')

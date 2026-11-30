import json
S=json.load(open('data/seq.json'))
P=json.load(open('data/isopairs.json'))
def d5(v): return (v//25,(v//5)%5,v%5)
for k1,a,k2,b,n,r,same in P[:7]:
    x=S[k1][a:a+n]; y=S[k2][b:b+n]
    print(f'\n{k1}@{a} vs {k2}@{b} len {n} repeats {r}')
    print(' A:',x); print(' B:',y)
    print(' B-A mod83:',[(q-p)%83 for p,q in zip(x,y)])
    print(' B+A mod83:',[(q+p)%83 for p,q in zip(x,y)])
    print(' pos diff:',[(j) for j in range(n)][:0], 'offset b-a =',b-a)

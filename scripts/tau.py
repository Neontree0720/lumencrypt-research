import json
S=json.load(open('data/seq.json'))
def M(k1,p1,k2,p2,a,b):
    m={}
    for u in range(a,b+1):
        x,y=S[k1][p1+u],S[k2][p2+u]
        if x in m and m[x]!=y: print('  internal conflict',x)
        m[x]=y
    return m
m1=M('east-4',46,'east-5',47,0,21)   # shift +1 (B2)
m2=M('east-4',68,'east-5',69,0,29)   # shift +1 (B)
common=set(m1)&set(m2)
print('shift+1 maps: domain overlap',len(common),'agree',[ (x,m1[x]) for x in common if m1[x]==m2[x]],'disagree',[(x,m1[x],m2[x]) for x in common if m1[x]!=m2[x]])
m12={**m1,**m2}
m3=M('east-5',69,'west-4',71,-3,29)  # shift +2
m4=M('east-4',68,'west-4',71,0,33)   # shift +3
def comp(f,g): return {x:g[f[x]] for x in f if f[x] in g}
sq=comp(m12,m12)
print('shift+2 vs M1^2: overlap',len(set(sq)&set(m3)),'agree',sum(sq[x]==m3[x] for x in set(sq)&set(m3)))
cu=comp(sq,m12)
print('shift+3 vs M1^3: overlap',len(set(cu)&set(m4)),'agree',sum(cu[x]==m4[x] for x in set(cu)&set(m4)))
# also additive: is e5 - e4 related to position? print diffs
print('B2 e5-e4 mod83',[ (S['east-5'][47+u]-S['east-4'][46+u])%83 for u in range(22)])
print('B  e5-e4 mod83',[ (S['east-5'][69+u]-S['east-4'][68+u])%83 for u in range(30)])

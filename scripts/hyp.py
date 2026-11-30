import json, random
from collections import Counter
S=json.load(open('data/seq.json'))
def ioc(seq,m=83):
    c=Counter(seq); N=len(seq)
    return sum(v*(v-1) for v in c.values())/(N*(N-1))*m
allv=sum(S.values(),[])
print('H1 ASCII v+32 (east-1 first 60):', ''.join(chr(v+32) for v in S['east-1'][:60]))
# H2 mono: normalized IoC
print('H2 normalized IoC raw:',round(ioc(allv),3))
# random baseline with no-doubles constraint shuffles
rs=[]
for _ in range(200):
    x=allv[:]; random.shuffle(x); rs.append(ioc(x))
print('   shuffled baseline same multiset:',round(sum(rs)/len(rs),3),'(IoC is multiset-invariant; compare to uniform 1.0)')
# H3 chained/diff cipher
for name,f in [('c_i - c_(i-1)',lambda a,b:(b-a)%83),('c_i + c_(i-1)',lambda a,b:(a+b)%83)]:
    d=[f(a,b) for s in S.values() for a,b in zip(s,s[1:])]
    c=Counter(d)
    print(f'H3 {name}: IoC={ioc(d):.3f}, count of 0 = {c.get(0,0)}, top={c.most_common(5)}')
# H4 periodic Vigenere: per-period column IoC averaged (columns within each message)
print('H4 periodic IoC by period:')
out=[]
for p in range(1,27):
    cols=[[] for _ in range(p)]
    for s in S.values():
        for i,v in enumerate(s): cols[i%p].append(v)
    out.append((p,round(sum(ioc(c) for c in cols)/p,3)))
print('  ',out)
# H5 progressive key c_i - i
for k in (1,-1):
    d=[(v-k*i)%83 for s in S.values() for i,v in enumerate(s)]
    print(f'H5 progressive c-{k}*i IoC',round(ioc(d),3))
# Monte Carlo: probability of 0 doubles under uniform random
n=sum(len(s)-1 for s in S.values())
print('P(no doubles | random) =', (82/83)**n)

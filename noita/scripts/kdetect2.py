"""Depletion scan over (A,k) with look-elsewhere-corrected null. Duplicate (shared) text masked."""
import json, random
S=json.load(open('data/seq.json')); ks=list(S)
def signed(x): x%=83; return x-83 if x>41 else x
D=25
def masked(S):
    out={}
    for i,k in enumerate(ks):
        out[k]=[None if any(p<len(S[j]) and S[j][p]==v for j in ks[:i]) else v for p,v in enumerate(S[k])]
    return out
def prof(M):
    return [sum(1 for s in M.values() for i in range(len(s)-d) if s[i] is not None and s[i]==s[i+d]) for d in range(D+1)]
def shuffle(M,r):
    out={}
    for k,s in M.items():
        vals=[v for v in s if v is not None]; r.shuffle(vals); it=iter(vals)
        out[k]=[next(it) if v is not None else None for v in s]
    return out
def expected(M,T=80,seed=0):
    r=random.Random(seed); e=[0]*(D+1)
    for _ in range(T): e=[a+b/T for a,b in zip(e,prof(shuffle(M,r)))]
    return e
def best(o,e):
    res=[]
    for A in range(20,41):
        for k in range(2,42):
            forb=[d for d in range(2,D+1) if abs(signed(-k*d))>A-1]
            if len(forb)<2: continue
            allow=[d for d in range(2,D+1) if d not in forb]
            rf=sum(o[d] for d in forb)/sum(e[d] for d in forb); ra=sum(o[d] for d in allow)/sum(e[d] for d in allow)
            res.append((rf/ra,A,k,forb))
    return sorted(res)
M=masked(S); e=expected(M); o=prof(M)
b=best(o,e); print('REAL best (ratio,A,k,forbidden d):'); [print('  ',x[0].__round__(2),x[1],x[2],x[3]) for x in b[:5]]
r=random.Random(11); nulls=[]
for t in range(30):
    Mn=shuffle(M,r); nulls.append(best(prof(Mn),e)[0][0])
nulls.sort(); p=sum(x<=b[0][0] for x in nulls)/len(nulls)
print('NULL best ratio over all (A,k), 30 shuffles: min %.2f median %.2f; empirical p(real best) = %.2f'%(nulls[0],nulls[15],p))

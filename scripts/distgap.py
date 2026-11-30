"""If c = sigma_phrase(p + k*t) with plaintext letters 0..A-1 (A<<83), then c_i == c_{i+d} requires
   p_{i+d}-p_i == -k*d (mod 83), impossible when |signed(-k*d mod 83)| > A-1.
   -> certain distances d are FORBIDDEN (d=1 always for k in 27..56 gives 'no doubles').
   Look for the forbidden-distance fingerprint in the real data."""
import json, random
S=json.load(open('data/seq.json')); ks=list(S)
# dedup identical (shared) text: drop positions where message equals an earlier message at same pos
keep={k:[(p,v) for p,v in enumerate(S[k]) if not any(p<len(S[j]) and S[j][p]==v for j in ks[:i])] for i,k in enumerate(ks)}
def counts(seqs,D=40):
    c=[0]*(D+1)
    for s in seqs:
        for d in range(1,D+1):
            c[d]+=sum(1 for i in range(len(s)-d) if s[i]==s[i+d] and s[i] is not None)
    return c
# masked sequences: positions belonging to duplicated text set to None (so they never match)
seqs=[]
for k in ks:
    kp=dict(keep[k]); seqs.append([kp.get(p) for p in range(len(S[k]))])
real=counts(seqs)
r=random.Random(0); exp=[0]*41
T=200
for _ in range(T):
    sh=[]
    for s in seqs:
        vals=[v for v in s if v is not None]; r.shuffle(vals); it=iter(vals)
        sh.append([next(it) if v is not None else None for v in s])
    e=counts(sh); exp=[a+b/T for a,b in zip(exp,e)]
print(' d  real  expected  ratio')
for d in range(1,41): print(f'{d:2} {real[d]:5} {exp[d]:8.1f}  {real[d]/exp[d]:5.2f}', '<-- zero' if real[d]==0 else '')
json.dump({'real':real,'exp':exp},open('out/distgap.json','w'))

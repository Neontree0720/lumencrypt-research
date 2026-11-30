"""Does the community's 'distance-4 repeats ~2x' survive de-duplication of repeated text?
 Repeated text (shared headers at the same position, isomorph copies) reproduces the SAME internal repeats,
 so one plaintext-level coincidence can be counted up to 6 times.  Mask every copy except the earliest
 occurrence of each cluster, then compare the d-profile against a shuffle Monte Carlo over the kept positions.
 Also lists where each surviving d=4 repeat sits (spread vs clustered) -- §14 prediction of the
 '0 on a 4-cycle of B' deck model: d4 excess is plaintext-independent -> spread uniformly over unique text."""
import json, random, sys
S=json.load(open('data/seq.json')); ks=list(S); R=json.load(open('data/regions.json'))
order={k:i for i,k in enumerate(ks)}
def mask_for(minrep):
    m={k:[False]*len(S[k]) for k in ks}
    for i,k in enumerate(ks):                         # same-position duplicates of an earlier message
        for p,v in enumerate(S[k]):
            if any(p<len(S[j]) and S[j][p]==v for j in ks[:i]): m[k][p]=True
    for a,a0,a1,b,b0,b1,rep,_ in R:                   # isomorph copies: mask the later member of each pair
        if rep<minrep: continue
        if (order[a],a0)>(order[b],b0): a,a0,a1,b,b0,b1=b,b0,b1,a,a0,a1
        for p in range(b0,b1+1):
            if p<len(S[b]): m[b][p]=True
    return m
def counts(seqs,D=12):
    c=[0]*(D+1)
    for s in seqs:
        for d in range(1,D+1):
            c[d]+=sum(1 for i in range(len(s)-d) if s[i] is not None and s[i]==s[i+d])
    return c
def run(label,m,T=2000,show=False):
    seqs=[[None if m[k][p] else v for p,v in enumerate(S[k])] for k in ks]
    n=sum(v is not None for s in seqs for v in s)
    real=counts(seqs); r=random.Random(1); exp=[0.0]*13; ge=[0]*13
    for _ in range(T):
        vals=[v for s in seqs for v in s if v is not None]; r.shuffle(vals); it=iter(vals)   # pooled shuffle
        sh=[[next(it) if v is not None else None for v in s] for s in seqs]
        e=counts(sh)
        for d in range(1,13):
            exp[d]+=e[d]/T; ge[d]+=e[d]>=real[d]
    print(f'\n== {label}: kept {n} of {sum(map(len,S.values()))} positions')
    print(' d  real  exp    ratio  p(>=real)')
    for d in range(1,13):
        print(f'{d:2} {real[d]:4} {exp[d]:6.1f}  {real[d]/exp[d]:5.2f}  {ge[d]/T:.4f}')
    if show:
        print(' surviving d=4 repeats (msg, i, symbol):')
        for k,s in zip(ks,seqs):
            hits=[(i,s[i]) for i in range(len(s)-4) if s[i] is not None and s[i]==s[i+4]]
            print(f'   {k:7} len={len(s):3} kept={sum(v is not None for v in s):3}  {hits}')
    return real,exp
if __name__=='__main__':
    m0={k:[False]*len(S[k]) for k in ks}
    run('raw (no dedup)',m0)
    run('same-position dedup only (distgap.py)',mask_for(99))
    run('dedup + strong isomorph copies (rep>=5)',mask_for(5),show=True)
    run('dedup + all isomorph copies (rep>=3)',mask_for(3),show=True)

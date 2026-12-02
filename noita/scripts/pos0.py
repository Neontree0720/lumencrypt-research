"""§25: what do the 9 position-0 symbols (message IDs) encode?  Pre-registered battery, every test with a null.

 Community ideas (Lymm wiki, Message Starts): index 1-9 / A-I, checksum, last character moved to the front,
 "interesting observations about the base 5 values".  §24 showed position 0 does not shuffle the deck.
 With 9 values only, every search is corrected by running the SAME search on the null.

 T1 checksum/affine: max over feature pairs (X,Y) in FEATS and c1 in 1..82, c2 in 0..82, c0 of
    #{m : first_m == c1*X_m + c2*Y_m + c0 (mod 83)}.  Null: permute the first symbols among messages.
 T2 order: |Spearman| of first symbol (and of base-5 digit a) vs canonical order, file order, length.  Null: permutation.
 T3 base-5 box: the smallest axis-aligned digit box [a],[b],[c] holding all 9 values, measured by how many valid
    symbols (0..82) it contains.  Null: 9 distinct symbols drawn from the empirical distribution of the
    same-orientation (even index, ▽) symbols of the messages, position 0 excluded.
 T4 one-digit neighbours: number of pairs at base-5 Hamming distance 1.  Same null as T3.
 T5 first vs the rest: is the first symbol rarer/commoner in the body than a random symbol? (frequency rank)"""
import json, random, itertools, sys
import numpy as np
N=83; R=json.load(open('data/seq.json')); KS=list(R)
CANON=['east-1','west-1','east-2','west-2','east-3','west-3','east-4','west-4','east-5']
F=np.array([R[k][0] for k in KS])
dig=lambda v:(v//25,v//5%5,v%5)
FEATS={'sum_rest':[sum(R[k][1:])%N for k in KS],'len':[len(R[k])%N for k in KS],'last':[R[k][-1] for k in KS],
       'last2':[R[k][-2] for k in KS],'canon':[CANON.index(k)+1 for k in KS],'file':[i+1 for i in range(9)],
       'one':[0]*9}
X=np.array(list(FEATS.values())); NAMES=list(FEATS)
C1=np.arange(1,N); C2=np.arange(0,N)

def best_affine(first):
    best=(0,None)
    for i,j in itertools.combinations_with_replacement(range(len(NAMES)),2):
        if NAMES[i]=='one' and NAMES[j]=='one': continue
        v=(C1[:,None,None]*X[i][None,None,:]+C2[None,:,None]*X[j][None,None,:]-first[None,None,:])%N   # (82,83,9)
        v=np.sort(v.reshape(-1,9),axis=1)
        run=np.ones_like(v); m=np.ones(v.shape[0],int)
        for t in range(1,9):
            run[:,t]=np.where(v[:,t]==v[:,t-1],run[:,t-1]+1,1); m=np.maximum(m,run[:,t])
        k=int(m.max())
        if k>best[0]: best=(k,(NAMES[i],NAMES[j]))
    return best

def spearman(x,y):
    rx=np.argsort(np.argsort(x)); ry=np.argsort(np.argsort(y)); return abs(np.corrcoef(rx,ry)[0,1])
ORD={'canon':np.array([CANON.index(k) for k in KS]),'file':np.arange(9),'len':np.array([len(R[k]) for k in KS])}
def t2(first):
    a=np.array([dig(v)[0] for v in first]); return max(max(spearman(first,o),spearman(a+1e-9*first,o)) for o in ORD.values())

VALID=list(range(N))
def box(vals):
    d=[dig(v) for v in vals]; lo=[min(x[i] for x in d) for i in range(3)]; hi=[max(x[i] for x in d) for i in range(3)]
    return sum(all(lo[i]<=dig(v)[i]<=hi[i] for i in range(3)) for v in VALID)
def ham1(vals):
    return sum(sum(x!=y for x,y in zip(dig(u),dig(w)))==1 for u,w in itertools.combinations(vals,2))

if __name__=='__main__':
    rng=random.Random(25); T=int(sys.argv[1]) if len(sys.argv)>1 else 2000
    out=[]; P=lambda s: (print(s,flush=True),out.append(s))
    P('first symbols: '+', '.join(f'{k}={v} ({"".join(map(str,dig(v)))})' for k,v in zip(KS,F)))
    k0,pair=best_affine(F); P(f'T1 affine/checksum: best {k0}/9 matches with {pair}')
    null=[best_affine(np.array(rng.sample(list(F),9)))[0] for _ in range(min(T,300))]
    P(f'   null (permute firsts, {len(null)}x): mean {np.mean(null):.2f}, P(>= {k0}) = {np.mean([x>=k0 for x in null]):.3f}')
    s0=t2(F); null=[t2(np.array(rng.sample(list(F),9))) for _ in range(T)]
    P(f'T2 order: max |Spearman| = {s0:.2f}; null P(>=) = {np.mean([x>=s0 for x in null]):.3f}')
    body=[v for k in KS for i,v in enumerate(R[k]) if i>0 and i%2==0]
    def draw():
        s=set()
        while len(s)<9: s.add(rng.choice(body))
        return list(s)
    b0=box(F); h0=ham1(F); nb=[];nh=[]
    for _ in range(T): d=draw(); nb.append(box(d)); nh.append(ham1(d))
    d=[dig(v) for v in F]
    P(f'T3 base-5 box: a {min(x[0] for x in d)}-{max(x[0] for x in d)}, b {min(x[1] for x in d)}-{max(x[1] for x in d)}, '
      f'c {min(x[2] for x in d)}-{max(x[2] for x in d)} -> {b0} of 83 symbols; null P(box <= {b0}) = {np.mean([x<=b0 for x in nb]):.4f} '
      f'(null median {int(np.median(nb))})')
    P(f'T4 one-digit neighbour pairs: {h0}; null mean {np.mean(nh):.2f}, P(>=) = {np.mean([x>=h0 for x in nh]):.3f}')
    from collections import Counter
    cnt=Counter(body+[v for k in KS for i,v in enumerate(R[k]) if i%2==1])
    rk=sorted(range(N),key=lambda v:-cnt[v]); r0=np.mean([rk.index(v) for v in F])
    nr=[np.mean([rk.index(v) for v in rng.sample(range(N),9)]) for _ in range(T)]
    P(f'T5 mean body-frequency rank of the firsts: {r0:.1f} (0=commonest, 82=rarest); null 2-sided P = '
      f'{np.mean([abs(x-41)>=abs(r0-41) for x in nr]):.3f}')
    open('out/pos0.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

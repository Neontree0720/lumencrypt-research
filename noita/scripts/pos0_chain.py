"""§27: the position-0 'chain' (community: Dr Cats, Toboter progress doc).
 Claim: in the canonical (game-code) order E1 W1 E2 W2 E3 W3 E4 W4 E5, the first eye of each message is one greater
 than the second eye of the next message, except after W4.  First trigram = 25a+5b+c, so a(m) = b(next(m)) + 1.

 Search-corrected test.  Family of relations  digit_i(m) = digit_j(shift_k(m)) + d  over
   i, j in {a, b, c}, d in -4..4, k = 0..8 (cyclic shift in the order; k=0 means the same message, i != j).
 Statistic: max over the family of #messages (of 9) satisfying it.
 Null: 9 distinct symbols drawn from the body (positions >= 1), shuffled over the messages.
 Done for the canonical order and, as a control, for the file order E1..E5 W1..W4."""
import json, random, sys
import numpy as np
R=json.load(open('data/seq.json'))
CANON=['east-1','west-1','east-2','west-2','east-3','west-3','east-4','west-4','east-5']
FILE=list(R)
dig=lambda v:(v//25,v//5%5,v%5)
FAM=[(i,j,d,k) for i in range(3) for j in range(3) for d in range(-4,5) for k in range(9) if not (k==0 and i==j)]
def best(vals):
    D=[dig(v) for v in vals]; top=(0,None)
    for i,j,d,k in FAM:
        n=sum(D[m][i]==D[(m+k)%9][j]+d for m in range(9))
        if n>top[0]: top=(n,(i,j,d,k))
    return top
def drcats(vals):
    D=[dig(v) for v in vals]; return sum(D[m][0]==D[(m+1)%9][1]+1 for m in range(9))
if __name__=='__main__':
    T=int(sys.argv[1]) if len(sys.argv)>1 else 5000
    rng=random.Random(27); body=[v for s in R.values() for v in s[1:]]
    def draw():
        s=set()
        while len(s)<9: s.add(rng.choice(body))
        return rng.sample(sorted(s),9)
    null=[draw() for _ in range(T)]; nb=[best(x)[0] for x in null]; nd=[drcats(x) for x in null]
    out=[]; P=lambda s:(print(s,flush=True),out.append(s))
    names='abc'
    for oname,order in (('canonical',CANON),('file',FILE)):
        vals=[R[k][0] for k in order]; n,(i,j,d,k)=best(vals)
        P(f'{oname:9} order: best relation {names[i]}(m) = {names[j]}(m+{k}) {d:+d} holds for {n}/9; '
          f'search-corrected P(max >= {n}) = {np.mean([x>=n for x in nb]):.4f} (null max mean {np.mean(nb):.2f})')
        P(f'{"":9}        Dr Cats relation a(m) = b(m+1)+1: {drcats(vals)}/9; single-test P(>=) = '
          f'{np.mean([x>=drcats(vals) for x in nd]):.5f}')
    vals=[R[k][0] for k in CANON]
    P('canonical order digits (a b c): '+'  '.join(f'{k[0].upper()}{k[-1]}={"".join(map(str,dig(v)))}' for k,v in zip(CANON,vals)))
    open('out/pos0_chain.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

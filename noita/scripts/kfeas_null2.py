"""Variant: k fixed per PHRASE (shared by all occurrences of that phrase) but may differ between phrases.
   Is it surprising that each real family span admits some k at small A? Null = shuffled span (no adjacent equals)."""
import sys, random
sys.argv=['x']
exec(open('scripts/kfeas.py').read().split("T=table(SPANS)")[0])
CORE={'PA_long':('east-2',39,61),'PB':('east-4',68,97),'B0':('east-4',46,67)}
r=random.Random(9)
for A in (27,29,32):
    ks=[k for k in range(1,83) if abs(signed(-k))>A-1]
    for n,(m,a,b) in CORE.items():
        real=[k for k in ks if feasible(S[m][a:b+1],k,A)]
        hits=0
        for t in range(300):
            seq=S[m][a:b+1][:]
            while True:
                r.shuffle(seq)
                if all(x!=y for x,y in zip(seq,seq[1:])): break
            hits+= any(feasible(seq,k,A) for k in ks)
        print(f'A={A} {n:8} real feasible k={sorted(x for x in real if x<=41)}  null P(any k)={hits/300:.2f}')

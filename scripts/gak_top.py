"""Structured shuffles: P_L = B o sigma_L, where sigma_L permutes ONLY the top m positions (letter-dependent),
   B a fixed base shuffle. Goal: plaintext-sensitive output every step (good stats) while deck differences stay
   sparse (resync / 'delayed hidden state')."""
import sys, random
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py').read().split("if __name__=='__main__':")[0])
def make_top(kind,m,r,ntok=100):
    B=base_perm(kind,r); P={}
    for L in range(ntok):
        while True:
            top=list(range(m)); r.shuffle(top); sig=top+list(range(m,N))
            q=[B[sig[i]] for i in range(N)]          # (B o sigma)(i) = B(sigma(i))
            if q[0]!=0: break
        P[L]=q
    return P
fi=letters('corpora/fi_kalevala.txt')
print('REAL: SR 1.05 | dens 73% | d2 .57 | d4 2.02 | d8 .93 | resync ~1')
for kind in ('random','0 in 4-cycle'):
    for m in (2,3,5,8,15,30,83):
        rows=[]
        for seed in range(4):
            r=random.Random(100*seed+m); rng=random.Random(seed)
            PT=build(fi,rng); P=make_top(kind,m,r); D0=list(range(N)); r.shuffle(D0)
            S=encipher(PT,P,D0); dp=dprof(S); d,p=fp(S)
            rows.append((d,p,srr(S),dens(S),dp[2],dp[4],dp[8],resync(S,PT)))
        av=lambda i:sum(x[i] for x in rows)/len(rows)
        print(f'B={kind:13} top-m={m:2}  dbl={av(0):4.1f} flat={av(1):.2f} SR={av(2):.2f} dens={av(3):4.1f}% d2={av(4):.2f} d4={av(5):.2f} d8={av(6):.2f} resync={av(7):.2f}',flush=True)

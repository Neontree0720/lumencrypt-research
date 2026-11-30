"""Trade-off in the B∘(s swaps) deck family: resync (needs sparse shuffles) vs statistics (need dense shuffles)."""
import sys, random
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py').read().split("if __name__=='__main__':")[0])
fi=letters('corpora/fi_kalevala.txt')
print('REAL: SR 1.05 | dens 73% | d2 .57 | d4 2.02 | d8 .93 | resync (e1/w1 identical after differing block) ~1')
for kind in ('0 in 4-cycle','random'):
    for s in (10,15,20,25,30,40,50):
        rows=[]
        for seed in range(4):
            r=random.Random(100*seed+s); rng=random.Random(seed)
            PT=build(fi,rng); P=make_shuffles(kind,s,r); D0=list(range(N)); r.shuffle(D0)
            S=encipher(PT,P,D0); dp=dprof(S); rows.append((srr(S),dens(S),dp[2],dp[4],dp[8],resync(S,PT)))
        av=lambda i:sum(x[i] for x in rows)/len(rows)
        print(f'B={kind:13} swaps={s:2}  SR={av(0):.2f} dens={av(1):4.1f}% d2={av(2):.2f} d4={av(3):.2f} d8={av(4):.2f} resync={av(5):.2f}',flush=True)

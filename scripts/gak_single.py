"""Community deck model (Lymm wiki): GAK/S83, letter shuffles = few swaps from a shared RANDOM base B, first
 character part of the message.  Two questions at small swap counts s:
  (1) statistics on the sim2.build structure (dbl, flat, SR, dens);
  (2) after ONE differing plaintext letter, fraction of the following 20 outputs that still agree
      (real: east-4/east-5 after 23 -> 10/18 agree; east-1/west-1 -> 4/7 and 10/13 agree),
      and P(all of the next 4..13 agree) (real e1/w1 2nd segment: 13 agree after 4 differing).
 Also: with identical plaintext after a differing FIRST character, fraction of the shared section that agrees
 (real: 24/24, 20/20, 9/9, 5/5 at the message starts)."""
import sys, random
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py').read().split("if __name__=='__main__':")[0])
fi=letters('corpora/fi_kalevala.txt')
def outs(P,D0,word):
    D=D0[:]; o=[]
    for x in word: Pl=P[x]; D=[D[Pl[i]] for i in range(N)]; o.append(D[0])
    return o
print('REAL: SR 1.05 | dens 73% | flat .52 | single-letter diff: agree 0.56-0.77 after | first-char diff: shared sections agree 100% over 5-24')
for s in (2,3,5,8,10):
    rows=[]
    for seed in range(3):
        r=random.Random(100*seed+s); rng=random.Random(seed)
        PT=build(fi,rng); P=make_shuffles('random',s,r); D0=list(range(N)); r.shuffle(D0)
        Sx=encipher(PT,P,D0); d,p=fp(Sx); rows.append((d,p,srr(Sx),dens(Sx)))
        # (2) single-letter difference; (3) differing first char then identical text
        ag=[];ag1=[];first=[]
        for _ in range(300):
            i=rng.randrange(len(fi)-60); t=fi[i:i+40]; u=t[:]; j=10
            u[j]=rng.choice([x for x in range(29) if x!=t[j]])
            a,b=outs(P,D0,t),outs(P,D0,u); ag.append(sum(a[k]==b[k] for k in range(j+1,j+21))/20); ag1.append(all(a[k]==b[k] for k in range(j+1,j+14)))
            v=[rng.randrange(29)]+t[1:25]; w=[rng.choice([x for x in range(29) if x!=v[0]])]+t[1:25]
            a,b=outs(P,D0,v),outs(P,D0,w); first.append(sum(a[k]==b[k] for k in range(1,25))/24)
        rows[-1]+= (sum(ag)/len(ag), sum(ag1)/len(ag1), sum(first)/len(first), sum(f==1 for f in first)/len(first))
    av=lambda i:sum(x[i] for x in rows)/len(rows)
    print(f'B=random s={s:2}  dbl={av(0):4.1f} flat={av(1):.2f} SR={av(2):.2f} dens={av(3):4.1f}%  | 1-letter diff: agree next20={av(4):.2f} all13={av(5):.2f} '
          f'| first-char diff: shared agree={av(6):.2f} all24={av(7):.2f}',flush=True)

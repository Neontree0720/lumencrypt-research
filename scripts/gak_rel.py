"""§15.2 follow-up: GAK deck models whose letter shuffles live in SMALL transitive groups (short relations),
 so that two different plaintext blocks can compose to the same permutation (P_X = P_Y) -> exact resync.
 On a prime number (83) of cards the transitive groups are C83 < D83 < C83:Cd < AGL(1,83) < A83/S83.
 Shuffle families tested (all with P_L(0) != 0 -> no doubles):
   S83 s=40 0-in-4cycle (§14 best) | S83 s=3 (sparse) | AGL(1,83) | C83:C41 | D83 (control) | C83 (control)
 Metrics: usual fingerprints + 'heal' = after a 4-letter differing block, fraction of the next 13 shared
 positions with identical output, 'heal13' = fraction of trials with ALL 13 identical (real e1/w1: 1 and 1),
 'eq' = P(P_X == P_Y) for random corpus blocks X != Y of length 5 (exact-resync mechanism)."""
import sys, random
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py').read().split("if __name__=='__main__':")[0])
QR=sorted({x*x%N for x in range(1,N)})
def affine_family(kind,r,ntok=100):
    P={}
    for L in range(ntok):
        a={'AGL':lambda:r.randrange(1,N),'C83:C41':lambda:r.choice(QR),'D83':lambda:r.choice((1,N-1)),'C83':lambda:1}[kind]()
        b=r.randrange(1,N)                                  # b != 0  <=>  P_L(0) != 0
        P[L]=[(a*x+b)%N for x in range(N)]
    return P
def family(kind,r):
    if kind=='S83 s=40 4cyc': return make_shuffles('0 in 4-cycle',40,r)
    if kind=='S83 s=3':       return make_shuffles('random',3,r)
    return affine_family(kind,r)
def comp(P,word):                                           # D o P_w1 o ... o P_wn  applied as a list
    D=list(range(N))
    for x in word: Pl=P[x]; D=[D[Pl[i]] for i in range(N)]
    return D
def out_after(P,D0,word):
    D=D0[:]; o=[]
    for x in word: Pl=P[x]; D=[D[Pl[i]] for i in range(N)]; o.append(D[0])
    return o
def heal(P,txt,r,T=300):
    h=h13=0
    for _ in range(T):
        i=r.randrange(len(txt)-60); ctx=txt[i:i+10]; tail=txt[i+14:i+27]
        j=r.randrange(len(txt)-5); X=txt[i+10:i+14]; Y=txt[j:j+4]
        if X==Y: continue
        D0=list(range(N)); r.shuffle(D0)
        a=out_after(P,D0,ctx+X+tail)[-13:]; b=out_after(P,D0,ctx+Y+tail)[-13:]
        s=sum(x==y for x,y in zip(a,b)); h+=s/13; h13+=s==13
    return h/T,h13/T
def eq(P,txt,r,T=4000):
    c=n=0
    while n<T:
        i,j=r.randrange(len(txt)-5),r.randrange(len(txt)-5); X,Y=txt[i:i+5],txt[j:j+5]
        if X==Y or X[0]==Y[0] or X[-1]==Y[-1]: continue
        n+=1; c+=comp(P,X)==comp(P,Y)
    return c/T
if __name__=='__main__':
    fi=letters('corpora/fi_kalevala.txt')
    kinds=['S83 s=40 4cyc','S83 s=3','AGL','C83:C41','D83','C83']
    print('REAL: dbl 0 | flat .52 | iso5 13 | SR 1.05 | dens 73% | resync ~1 | heal 1.00 heal13 1 (twice)')
    for kind in kinds:
        rows=[]
        for seed in range(3):
            r=random.Random(100*seed+7); rng=random.Random(seed)
            PT=build(fi,rng); P=family(kind,r); D0=list(range(N)); r.shuffle(D0)
            S=encipher(PT,P,D0); d,p=fp(S); sr=srr(S)
            iso5=regions(S)[0] if 0.6<sr<1.6 else float('nan')
            hh,h13=heal(P,fi,r); rows.append((d,p,iso5,sr,dens(S),resync(S,PT),hh,h13,eq(P,fi,r)))
        av=lambda i:sum(x[i] for x in rows)/len(rows)
        print(f'{kind:15} dbl={av(0):4.1f} flat={av(1):.2f} iso5={av(2):5.1f} SR={av(3):.2f} dens={av(4):4.1f}% '
              f'resync={av(5):.2f} heal={av(6):.2f} heal13={av(7):.3f} eq5={av(8):.5f}',flush=True)

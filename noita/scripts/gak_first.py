"""§24: Is the first symbol (message ID, position 0) an ordinary plaintext letter of a common-base deck cipher?

 Community model (Lymm wiki, Deck Cipher / Message Starts): every plaintext token L applies P_L = B o tau_L
 (B shared random base, tau_L = a few swaps), D <- D o P_L, output D(0).  The wiki adds the condition
 "assuming that first character is actually part of the message".

 Key fact used here.  After two messages differ in ONE token (ID or letter) and then read the same text,
   out_a(k) = D0 P_a (x_k),  out_b(k) = D0 P_b (x_k),   x_k = P_L1 ... P_Lk (0)
 so the outputs differ exactly when the trajectory x_k hits S = {x : P_a(x) != P_b(x)}.  An ID difference and a
 letter difference are the SAME kind of perturbation.  Real data:
   ID difference   -> shared sections agree 100% (tree: all 9 msgs pos 1-2, 6 msgs 1-5, 4 msgs 1-9,
                      E4/E5/W4 1-20, E1/E2/W1 1-24)
   letter difference -> partial agreement afterwards (e4/e5 stutter 10/18, e1/w1 0.56-0.77, §23)
 Reversibility (each token must bring a UNIQUE card to the top: wiki) is enforced here: every shuffle contains a
 transposition (0 y_L) with distinct y_L.  NOTE: gak.py/make_shuffles (§14, §23 gak_single.py) did NOT enforce it.

 ID handling compared:
   outside : ID not in the deck, every message starts from the same D0 (our §14 assumption)
   letter  : ID shuffles from the SAME family as letters (community default)
   small   : ID shuffles = forced 0-swap + (s0-1) extra swaps (IDs special, closer to each other than letters)
   biased  : ID = letter family, extra swaps of ALL tokens avoid frequently visited cards (weight (count+1)^-alpha)
 Metrics: P(header tree reproduced, incl. 9 distinct position-0 symbols), letter-diff agreement over next 20,
          fingerprints (flat p, SR, dens) on sim2.build."""
import sys, random, zlib
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py',encoding='utf-8').read().split("if __name__=='__main__':")[0])
sys.argv=_a
fi=letters('corpora/fi_kalevala.txt')
NL=29; NID=9

def reversible_family(B,r,ntok,extra,weights=None,ys=None):
    """ntok shuffles: q = B, swap q[0]<->q[y] (distinct y, q[0]!=0), then `extra` swaps not touching position 0"""
    binv=[0]*N
    for i,v in enumerate(B): binv[v]=i
    pool=[y for y in range(1,N) if B[y]!=0]
    ys=ys if ys is not None else r.sample(pool,ntok)
    pos=list(range(1,N)); w=None if weights is None else [weights[x] for x in pos]
    P=[]
    for t in range(ntok):
        q=B[:]; y=ys[t]; q[0],q[y]=q[y],q[0]
        for _ in range(extra):
            i,j=(r.choices(pos,w,k=2) if w else r.sample(pos,2)); q[i],q[j]=q[j],q[i]
        P.append(q)
    return P,ys

def visit_weights(B,r,alpha):
    """visit counts of x_k=D_k(0) on a long text, shuffles with only the forced 0-swap"""
    P,_=reversible_family(B,r,NL,0); D=list(range(N)); cnt=[0]*N
    i=r.randrange(len(fi)-3000)
    for x in fi[i:i+3000]:
        Pl=P[x]; D=[D[Pl[k]] for k in range(N)]; cnt[D[0]]+=1
    return [(c+1)**(-alpha) for c in cnt]

def keygen(mode,s,r,s0=1,alpha=0):
    B=list(range(N)); r.shuffle(B)
    wts=visit_weights(B,r,alpha) if mode=='biased' else None
    PL,ys=reversible_family(B,r,NL,s-1,wts)
    if mode=='outside': PI=None
    else:
        pool=[y for y in range(1,N) if B[y]!=0 and y not in ys]       # ID top cards distinct from each other
        yi=r.sample(pool,NID)
        ex={'letter':s-1,'biased':s-1,'small':s0-1}[mode]
        PI,_=reversible_family(B,r,NID,ex,wts if mode=='biased' else None,yi)
    D0=list(range(N)); r.shuffle(D0)
    return PL,PI,D0

def run(PL,PI,D0,idx,text):
    """returns outputs for positions 0..len(text); position 0 = ID symbol"""
    if PI is None: D=D0[:]; o=[('id',idx)]
    else: Pl=PI[idx]; D=[D0[Pl[k]] for k in range(N)]; o=[D[0]]
    for x in text: Pl=PL[x]; D=[D[Pl[k]] for k in range(N)]; o.append(D[0])
    return o

MSG=['E1','E2','W1','E3','E4','E5','W4','W2','W3']
GROUPS=[(MSG,2),(['E3','E4','E5','W4','W2','W3'],5),(['E3','E4','E5','W4'],9),(['E4','E5','W4'],20),(['E1','E2','W1'],24)]
def header_ok(PL,PI,D0,rng):
    seg=lambda n:(lambda i:fi[i:i+n])(rng.randrange(len(fi)-n))
    R,A,Bt,B1,B11=seg(2),seg(22),seg(3),seg(4),seg(11)
    T={}
    for m in MSG:
        if m in ('E1','E2','W1'): t=R+A
        elif m in ('W2','W3'): t=R+Bt
        elif m=='E3': t=R+Bt+B1
        else: t=R+Bt+B1+B11
        T[m]=t+seg(6)
    O={m:run(PL,PI,D0,i,T[m]) for i,m in enumerate(MSG)}
    if PI is not None and len({O[m][0] for m in MSG})<NID: return False
    for ms,L in GROUPS:
        for m in ms[1:]:
            if O[m][1:L+1]!=O[ms[0]][1:L+1]: return False
    return True

def letter_diff(PL,D0,rng,trials=150):
    ag=[]
    for _ in range(trials):
        i=rng.randrange(len(fi)-60); t=fi[i:i+40]; u=t[:]; j=10
        u[j]=rng.choice([x for x in range(NL) if x!=t[j]])
        a,b=run(PL,None,D0,0,t),run(PL,None,D0,0,u)
        ag.append(sum(a[k]==b[k] for k in range(j+2,j+22))/20)
    return sum(ag)/len(ag), sum(0.5<=x<=0.8 for x in ag)/len(ag)

def stats(PL,D0,rng):
    PT=build(fi,rng); P={x:PL[x] for x in range(NL)}
    Sx=encipher(PT,P,D0); d,p=fp(Sx); return p,srr(Sx),dens(Sx)

CONFIGS=[('outside',s,{}) for s in (3,5,8,10)]+[('letter',s,{}) for s in (3,5,8,10)] \
       +[('small',s,{'s0':s0}) for s in (5,8,10) for s0 in (1,2)] \
       +[('biased',s,{'alpha':al}) for s in (5,10) for al in (1,2)]
if __name__=='__main__':
    K=int(_a[1]) if len(_a)>1 else 200
    if 'quick' in _a: CONFIGS=[('outside',5,{}),('letter',5,{}),('small',5,{'s0':1}),('biased',5,{'alpha':2})]
    print('REAL: header tree 100% | letter diff agree next20 0.56-0.77 | flat .52 | SR 1.05 | dens 73%')
    print(f'{K} keys per config for the header test; 12 keys for letter-diff; 3 keys for fingerprints\n')
    for mode,s,kw in CONFIGS:
        r=random.Random(zlib.crc32(repr((mode,s,sorted(kw.items()))).encode())); hits=0
        for k in range(K):
            PL,PI,D0=keygen(mode,s,r,**kw); hits+=header_ok(PL,PI,D0,r)
        ld=[];inr=[]
        for k in range(12):
            PL,PI,D0=keygen(mode,s,r,**kw); m,f=letter_diff(PL,D0,r); ld.append(m); inr.append(f)
        st=[stats(*keygen(mode,s,r,**kw)[::2],r) for _ in range(3)]
        av=lambda v:sum(v)/len(v)
        tag=mode+(f' s0={kw["s0"]}' if 's0' in kw else '')+(f' alpha={kw["alpha"]}' if 'alpha' in kw else '')
        print(f'{tag:18} s={s:2} | P(header)={hits/K:.3f} | letter-diff agree={av(ld):.2f} (frac in .5-.8 {av(inr):.2f}) '
              f'| flat={av([x[0] for x in st]):.2f} SR={av([x[1] for x in st]):.2f} dens={av([x[2] for x in st]):4.1f}%',flush=True)

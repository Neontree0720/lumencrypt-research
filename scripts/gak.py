"""GAK deck-cipher simulator (community leading theory) vs real fingerprints.
 Deck D (perm of 83 cards). Each plaintext token L applies P_L = B o tau_L (B base perm, tau_L = s random transpositions),
 D <- D o P_L, output top card D(0).  No doubles  <=>  P_L(0) != 0 for all L (enforced).
 Position 0 of each message = its own ID symbol (outside the deck); deck starts at position 1 from a COMMON D0.
 Real targets: doubles 0 | flat p .52 | strong iso 13 | weak iso 31 | SR 1.05 | dens 73% | d2 .57 d4 2.02 d8 .93 | e1/w1 resync."""
import sys, random, re, json
_argv=sys.argv[:]; sys.argv=['x']
from sim2 import build, fp, regions, N
from srr import srr
def letters(path):
    s=open(path,encoding='utf-8').read().lower(); s=re.sub(r'[^a-zäö ]+',' ',s); s=re.sub(r' +',' ',s)
    al=' abcdefghijklmnopqrstuvwxyzäö'; return [al.index(c) for c in s]
def base_perm(kind,r):
    p=list(range(N))
    if kind=='random':
        r.shuffle(p)
    elif kind=='order4':                      # all cycles length 4 (+3 fixed points not containing 0)
        cards=list(range(1,N)); r.shuffle(cards); cards=[0]+cards; p=list(range(N))
        for i in range(0,80,4):
            c=cards[i:i+4]
            for a,b in zip(c,c[1:]+c[:1]): p[a]=b
    elif kind=='0 in 4-cycle':
        r.shuffle(p)
        while True:                           # rebuild so that 0 lies on a 4-cycle, rest random
            q=list(range(N)); rest=list(range(1,N)); r.shuffle(rest); c=[0]+rest[:3]
            for a,b in zip(c,c[1:]+c[:1]): q[a]=b
            others=rest[3:]; img=others[:]; r.shuffle(img)
            for a,b in zip(others,img): q[a]=b
            if all(q[x]!=x or x in c for x in others) or True: p=q; break
    return p
def make_shuffles(kind,s,r,ntok=100):
    B=base_perm(kind,r); P={}
    for L in range(ntok):
        while True:
            q=B[:]
            for _ in range(s):
                i,j=r.randrange(N),r.randrange(N); q[i],q[j]=q[j],q[i]
            if q[0]!=0: break
        P[L]=q
    return P
def encipher(PT,P,D0):
    S={}
    for k,(p,starts) in PT.items():
        D=D0[:]; out=[p[0] % N]                       # ID symbol (distinct per message by construction)
        for x in p[1:]:
            Pl=P[x]; D=[D[Pl[i]] for i in range(N)]   # D o P
            out.append(D[0])
        S[k]=out
    return S
def dprof(S,ds=(2,4,8)):
    r=random.Random(0); res={}
    for d in ds:
        o=sum(1 for s in S.values() for i in range(len(s)-d) if s[i]==s[i+d]); e=0
        for _ in range(30):
            sh=[r.sample(v,len(v)) for v in S.values()]; e+=sum(1 for s in sh for i in range(len(s)-d) if s[i]==s[i+d])/30
        res[d]=o/e
    return res
def dens(S):
    w=[s[i:i+30] for s in S.values() for i in range(len(s)-29)]; return sum(len(set(x))>=25 for x in w)/len(w)*100
def resync(S,PT):
    a,b=S['east-1'],S['west-1']; pa,pb=PT['east-1'][0],PT['west-1'][0]
    first=next(i for i in range(1,min(len(pa),len(pb))) if pa[i]!=pb[i])
    pos=[i for i in range(first,min(len(a),len(b))) if pa[i]==pb[i]][:12]
    return sum(a[i]==b[i] for i in pos)/max(len(pos),1)
if __name__=='__main__':
    sys.argv=_argv
    langs={'fi':letters('corpora/fi_kalevala.txt'),'en':letters('corpora/en_kalevala.txt')}
    kinds=sys.argv[1].split(',') if len(sys.argv)>1 else ['random','0 in 4-cycle','order4']
    SW=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else [8,15,30,60]
    for lang in ('fi',):
        for kind in [k for k in ('random','0 in 4-cycle','order4') if k in kinds]:
            for s in SW:
                rows=[]
                for seed in range(3):
                    r=random.Random(100*seed+s); rng=random.Random(seed)
                    PT=build(langs[lang],rng); P=make_shuffles(kind,s,r); D0=list(range(N)); r.shuffle(D0)
                    S=encipher(PT,P,D0); d,p=fp(S); dp=dprof(S); sr=srr(S)
                    a,b=regions(S) if (0.6<sr<1.6 and dp[4]>0.4) else (float('nan'),float('nan'))
                    rows.append((d,p,a,b,sr,dens(S),dp[2],dp[4],dp[8],resync(S,PT)))
                av=lambda i:sum(x[i] for x in rows)/3
                print(f'[{lang}] B={kind:13} swaps={s:2}  dbl={av(0):4.1f} flat={av(1):.2f} iso5={av(2):5.1f} iso3={av(3):5.1f} SR={av(4):.2f} dens={av(5):4.1f}% d2={av(6):.2f} d4={av(7):.2f} d8={av(8):.2f} resync={av(9):.2f}',flush=True)

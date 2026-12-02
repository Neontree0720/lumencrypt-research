"""§28: isomorph copies never show the same symbol at the same relative position (community TL;DR item 9, Toboter doc).
 Real: 13 strong isomorph pairs (data/regions.json, rep >= 5), 365 aligned positions, 0 coincidences.

 Why it matters.  If two copies of the same plaintext are enciphered from states S and S', the copy outputs are linked
 by one fixed symbol map C (out' = C(out)): GAK C = D' D^-1, phrase-table models C = T' T^-1.  A coincidence happens
 when the copy visits a fixed point of C.  A random C has Poisson(1) fixed points, so about L/83 coincidences are
 expected.  Zero needs C to be (nearly) fixed-point free, as in a single wheel turned by an offset (Alberti / cyclic).

 Test: plaintext from the REAL copy structure (build_real.py, strong regions tied), encipher with each model, count
 coincidences in the same 13 windows; P(0) and mean over seeds.  Models:
   m7, prog k=37, GAK 0-in-4cyc s=40, wordprog         (build_real.py)
   GAK reversible outside s=1 / s=8                    (gak_first.py family, §24/§26)
   alberti: ONE table for everything, c = T[(p + k*t) mod 83], t = position in message (cyclic, fixed-point-free C)"""
import sys, random, json
_keep=sys.argv[:]
src=open('scripts/build_real.py',encoding='utf-8').read()
exec(src[:src.index("if __name__=='__main__' and 'ideal' not in _a:")])
sys.argv=['x']; g=open('scripts/gak_first.py',encoding='utf-8').read()
G={}; exec(g[:g.index("if __name__=='__main__':\n")],G)
sys.argv=_keep

STRONG=[(a,a0,a1,b,b0,b1) for a,a0,a1,b,b0,b1,rep,_ in REG if rep>=5]
def windows():
    W=[]
    for a,a0,a1,b,b0,b1 in STRONG:
        L=min(a1-a0,b1-b0)+1; L=min(L,LEN[a]-a0,LEN[b]-b0); W.append((a,a0,b,b0,L))
    return W
W=windows()
def coin(S): return sum(S[a][a0+t]==S[b][b0+t] for a,a0,b,b0,L in W for t in range(L))

def E_gakrev(s):
    def E(P,starts,salt):
        r=random.Random(salt*31+s); PL,_,D0=G['keygen']('outside',s,r); S={}
        for k,(p,fl) in P.items():
            D=D0[:]; out=[p[0]]
            for x in p[1:]: Pl=PL[x%G['NL']]; D=[D[Pl[i]] for i in range(N)]; out.append(D[0])
            S[k]=out
        return S
    return E
def E_alberti(P,starts,salt,kk=37):
    T=tab(salt,0); return {k:[p[0]]+[T[(p[t]+kk*t)%N] for t in range(1,len(p))] for k,(p,fl) in P.items()}

if __name__=='__main__':
    T=int(sys.argv[1]) if len(sys.argv)>1 else 200
    cls,starts,mem=structure(5); Ls,Bs=stream('corpora/fi_kalevala.txt')
    REAL={k:v for k,v in REALS.items()}
    out=[]; Pr=lambda s:(print(s,flush=True),out.append(s))
    Pr(f'strong windows: {len(W)}, aligned positions {sum(w[4] for w in W)}, REAL coincidences = {coin(REAL)}')
    models=dict(MODELS); models['GAK reversible s=1 (§26)']=E_gakrev(1); models['GAK reversible s=8 (§24)']=E_gakrev(8)
    models['alberti (one table, offset k*t)']=E_alberti
    for name,E in models.items():
        v=[]
        for seed in range(T):
            P=plaintext(cls,mem,Ls,Bs,random.Random(seed)); v.append(coin(E(P,starts,seed+1)))
        Pr(f'  {name:34} mean coincidences {sum(v)/T:5.2f}   P(0) = {sum(x==0 for x in v)/T:.3f}')
    open('out/isocoin.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

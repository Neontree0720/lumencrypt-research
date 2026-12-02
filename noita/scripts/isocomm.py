"""§29: do the isomorph copy maps commute?  (tests the §28 escape routes)

 §28 found 0 same-position coincidences in the 13 strong isomorph windows (random copy map: about 4.4).
 Two structures would give 0 by construction:
   (a) one wheel, offsets only (Alberti / cyclic / CTAK in C83): every copy map is a power of one 83-cycle.
   (b) state fixed by the last output, so a coincidence merges the copies.
 Both make all copy maps lie in ONE regular group of order 83 (for (b): if the copy maps are automorphisms of a
 memory-1 output automaton whose letters act transitively, any map with a fixed point fixes everything), so all
 copy maps COMMUTE.  A GAK deck in any transitive group gives copy maps C = A' A^-1 that do not commute, and by
 Burnside's lemma its mean number of fixed points is 1 whatever the group, so P(0 coincidences) does not depend
 on which group.

 Statistic: for every two windows and every choice of direction (C or C^-1), count symbols x where both
 C1(C2(x)) and C2(C1(x)) are defined, and how many of those agree.
 Same plaintext structure and models as isocoin.py, plus a near-cyclic deck:
   letter shuffle P_L = B^(k_L) o tau_L, B one 83-cycle, tau_L = s random transpositions (s=0 is pure cyclic)."""
import sys, random, itertools
_keep=sys.argv[:]
src=open('scripts/isocoin.py',encoding='utf-8').read()
exec(src[:src.index("if __name__=='__main__':\n    T=")])
sys.argv=_a=_keep

def comm(S):
    maps=[]
    for a,a0,b,b0,L in W:
        C={}
        for t in range(L): C[S[a][a0+t]]=S[b][b0+t]
        maps.append((C,{v:k for k,v in C.items()}))
    tot=agree=0
    for (C1,I1),(C2,I2) in itertools.combinations(maps,2):
        for A in (C1,I1):
            for B in (C2,I2):
                for x in A:
                    if x in B and A[x] in B and B[x] in A:
                        tot+=1; agree+= B[A[x]]==A[B[x]]
    return tot,agree

def E_nearcyc(s):
    def E(P,starts,salt):
        r=random.Random(salt*97+s); NL=G['NL']
        order=list(range(N)); r.shuffle(order)
        B=[0]*N
        for i in range(N): B[order[i]]=order[(i+1)%N]            # one 83-cycle
        def power(k):
            x=list(range(N))
            for _ in range(k): x=[B[v] for v in x]
            return x
        ks=r.sample(range(1,N),NL); PL=[]
        for L in range(NL):
            tau=list(range(N))
            for _ in range(s):
                i,j=r.sample(range(N),2); tau[i],tau[j]=tau[j],tau[i]
            Bk=power(ks[L]); PL.append([Bk[tau[i]] for i in range(N)])
        D0=list(range(N)); r.shuffle(D0); S={}
        for k,(p,fl) in P.items():
            D=D0[:]; out=[p[0]]
            for x in p[1:]: Pl=PL[x%NL]; D=[D[Pl[i]] for i in range(N)]; out.append(D[0])
            S[k]=out
        return S
    return E

if __name__=='__main__':
    T=int(sys.argv[1]) if len(sys.argv)>1 else 200
    cls,starts,mem=structure(5); Ls,Bs=stream('corpora/fi_kalevala.txt')
    tot,ag=comm(REALS); rc=coin(REALS)
    out=[]; Pr=lambda s:(print(s,flush=True),out.append(s))
    Pr(f'REAL: commutation checks {tot}, agree {ag} ({ag/tot:.1%}); coincidences {rc}')
    models={'m7':MODELS['m7 (letter, table per phrase)'],'prog k=37':MODELS['prog k=37 (§11.4)'],
            'wordprog':MODELS['wordprog (§16)'],'GAK reversible s=1':E_gakrev(1),'GAK reversible s=8':E_gakrev(8),
            'alberti (one table, offset k*t)':E_alberti}
    for s in (0,1,2,4,8): models[f'near-cyclic deck s={s}']=E_nearcyc(s)
    Pr(f'{"model":32} {"agree%":>7} {"P(agree<=real)":>14} {"mean coin":>9} {"P(coin=0)":>9} {"P(both)":>8}')
    for name,E in models.items():
        fr=[]; le=0; c0=0; both=0; cs=[]
        for seed in range(T):
            P=plaintext(cls,mem,Ls,Bs,random.Random(seed)); S=E(P,starts,seed+1)
            t,a=comm(S); c=coin(S); fr.append(a/max(t,1)); cs.append(c)
            le+= a/max(t,1)<=ag/tot; c0+= c==0; both+= (a/max(t,1)<=ag/tot and c==0)
        Pr(f'{name:32} {100*sum(fr)/T:6.1f}% {le/T:14.3f} {sum(cs)/T:9.2f} {c0/T:9.3f} {both/T:8.3f}')
    open('out/isocomm.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

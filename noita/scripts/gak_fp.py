"""§30: is the 'shuffle size conflict' of §26 real?
 §24 said the deck model (common base B, reversible, position 0 outside the deck) needs s ~ 8-10 swaps per letter
 for the fingerprints, §26 said the real resync shapes need s ~ 1.  But the s ~ 8-10 side rested on
   (1) fingerprints averaged over 3 keys on sim2.build's guessed copy structure (very noisy), and
   (2) 'agreement after ONE letter difference 0.56-0.77', which assumes the fewest possible plaintext edits.
 Here (1) is redone properly: the REAL copy structure (build_real.py), many keys per s, full distributions.
 Fingerprints: flat p (chi2 of deduplicated frequencies; real .52), SR (short-range repeat ratio; real 1.05),
 dens (% of 30-windows with >= 25 distinct symbols; real 73).  Doubles are 0 by construction (reversible).
 For each model: 5/50/95 % quantiles, the two-sided rank of the real value, and how often all three are
 simultaneously inside a tolerance box around the real values (flat p >= .05, |SR-1.05| <= .15, |dens-73| <= 10)."""
import sys, random
_keep=sys.argv[:]
src=open('scripts/isocoin.py',encoding='utf-8').read()
exec(src[:src.index("if __name__=='__main__':\n    T=")])
sys.argv=_a=_keep

def q(v,p): v=sorted(v); return v[min(len(v)-1,int(p*len(v)))]
def two(v,x): lo=sum(y<=x for y in v)/len(v); hi=sum(y>=x for y in v)/len(v); return min(1,2*min(lo,hi))
if __name__=='__main__':
    K=int(sys.argv[1]) if len(sys.argv)>1 else 100
    cls,starts,mem=structure(5); Ls,Bs=stream('corpora/fi_kalevala.txt')
    out=[]; Pr=lambda s:(print(s,flush=True),out.append(s))
    d0,p0=fp(REALS); s0=srr(REALS); n0=dens(REALS)
    Pr(f'REAL: doubles {d0}, flat p {p0:.2f}, SR {s0:.2f}, dens {n0:.1f}%   ({K} keys per model, real copy structure)')
    models={f'deck outside s={s}':E_gakrev(s) for s in (1,2,3,5,8,10)}
    models['prog k=37']=MODELS['prog k=37 (§11.4)']; models['wordprog']=MODELS['wordprog (§16)']
    models['m7']=MODELS['m7 (letter, table per phrase)']
    Pr(f'{"model":18} {"dbl":>4} | {"flat p 5/50/95":>16} {"P(p<.05)":>8} | {"SR 5/50/95":>16} {"2s":>5} | {"dens 5/50/95":>16} {"2s":>5} | {"P(box)":>6}')
    for name,E in models.items():
        F=[];S_=[];Dn=[];db=[]; box=0
        for seed in range(K):
            P=plaintext(cls,mem,Ls,Bs,random.Random(seed)); S=E(P,starts,seed+1)
            d,p=fp(S); s=srr(S); n=dens(S); F.append(p); S_.append(s); Dn.append(n); db.append(d)
            box+= (p>=.05 and abs(s-s0)<=.15 and abs(n-n0)<=10)
        Pr(f'{name:18} {sum(db)/K:4.1f} | {q(F,.05):.2f}/{q(F,.5):.2f}/{q(F,.95):.2f}   {sum(x<.05 for x in F)/K:8.2f} | '
           f'{q(S_,.05):.2f}/{q(S_,.5):.2f}/{q(S_,.95):.2f}   {two(S_,s0):5.2f} | '
           f'{q(Dn,.05):4.0f}/{q(Dn,.5):4.0f}/{q(Dn,.95):4.0f}   {two(Dn,n0):5.2f} | {box/K:6.2f}')
    open('out/gak_fp.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

"""§34: crib of the positions 20-24 template (§32 three-branch events: 20 = 47, 22 = 21, 24 = 1).

 Assumption: near the header splits a symbol is fixed by (position, letter) (positional letter model, or the deck
 model with small s before its trajectory hits a swapped card, §33).  Then at t = 20, 22, 24 every branch that shows
 the event symbol has the same letter (alpha, beta, gamma), and every branch that shows another symbol has another
 letter.  Branches (messages identical up to 19): E1grp = east-1/east-2/west-1 (shared to 24), west-2, west-3,
 east-3, and the E4 group (east-4/east-5/west-4, shared to 20, then three continuations).

              20         22         24
   E1grp     != a       != b       == g
   west-2    == a       == b       != g
   west-3    != a       != b       != g
   east-3    == a       != b       != g
   east-4    == a (shared)  != b   == g
   east-5      "        == b       != g
   west-4      "        == b       == g

 Plaintext of each branch in the window 20..24 = a uniform corpus 5-gram (spaces kept); the E4 group shares the
 letter at 20 and continues independently.  Positions 21, 23 are left free.  For every (a, b, g) the likelihood is
 the product of the branch probabilities; normalised it is the posterior over the template letters under natural
 text with a flat prior.  Reported: top assignments, mass of a = b = g (one separator letter at three positions),
 mass of the space reading (a = b = g = space: west-4 would read "_x_y_", two one-letter words), and the implied
 word-boundary patterns.  Output out/tmplcrib.txt."""
import re, sys
import numpy as np
AL=' abcdefghijklmnopqrstuvwxyzäö'; NL=len(AL)
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
def tokens(path):
    s=open(path,encoding='utf-8').read().lower(); s=re.sub(r'[^a-zäö ]+',' ',s); s=re.sub(r' +',' ',s)
    return np.array([AL.index(c) for c in s],dtype=np.int64)
def lik(x):
    C=np.zeros((NL,NL,NL)); np.add.at(C,(x[:-4],x[2:-2],x[4:]),1); N=C.sum()
    # branch probabilities by inclusion-exclusion on the (w0, w2, w4) count cube
    S0=C.sum((1,2)); S2=C.sum((0,2)); S4=C.sum((0,1))
    C02=C.sum(2); C04=C.sum(1); C24=C.sum(0)
    n=N
    L=np.zeros((NL,NL,NL))
    for ai in range(NL):
        for bi in range(NL):
            for gi in range(NL):
                e1=(S4[gi]-C04[ai,gi]-C24[bi,gi]+C[ai,bi,gi])/n                     # !=a, !=b, ==g
                w2=(C02[ai,bi]-C[ai,bi,gi])/n                                          # ==a, ==b, !=g
                w3=(n-S0[ai]-S2[bi]-S4[gi]+C02[ai,bi]+C04[ai,gi]+C24[bi,gi]-C[ai,bi,gi])/n   # all !=
                e3=(S0[ai]-C02[ai,bi]-C04[ai,gi]+C[ai,bi,gi])/n                       # ==a, !=b, !=g
                pa=S0[ai]/n
                if pa==0: continue
                e4=(C04[ai,gi]-C[ai,bi,gi])/S0[ai]                                    # given a: !=b, ==g
                e5=(C02[ai,bi]-C[ai,bi,gi])/S0[ai]                                    # given a: ==b, !=g
                w4=C[ai,bi,gi]/S0[ai]                                                 # given a: ==b, ==g
                L[ai,bi,gi]=e1*w2*w3*e3*pa*e4*e5*w4
    return L
name=lambda i:'_' if i==0 else AL[i]
for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt','corpora/en_noita.txt'):
    x=tokens(path); L=lik(x); Z=L.sum(); P=L/Z
    idx=np.argsort(P,axis=None)[::-1][:12]
    top=[(np.unravel_index(i,P.shape),P.flat[i]) for i in idx]
    same=sum(P[i,i,i] for i in range(NL)); sp=P[0,0,0]
    anysp=P[0,:,:].sum()+P[:,0,:].sum()+P[:,:,0].sum()-P[0,0,:].sum()-P[0,:,0].sum()-P[:,0,0].sum()+P[0,0,0]
    ma=P.sum((1,2)); mb=P.sum((0,2)); mg=P.sum((0,1))
    marg=lambda m:' '.join(f'{name(i)}:{m[i]:.2f}' for i in np.argsort(m)[::-1][:5])
    Pr(f'{path.split("/")[-1]} ({len(x):,} tokens, space rate {np.mean(x==0):.3f})')
    Pr(f'  P(a=b=g) = {same:.4f}   P(a=b=g=space) = {sp:.2e}   P(any of a,b,g is space) = {anysp:.3f}')
    Pr(f'  marginals  a(20): {marg(ma)}   b(22): {marg(mb)}   g(24): {marg(mg)}')
    Pr('  top (a,b,g): '+'  '.join(f'{name(a)}{name(b)}{name(g)} {p:.3f}' for (a,b,g),p in top))
    # prior-driven baseline: a three-way agreement alone favours frequent letters (p^3); how much do the joint
    # constraints change that?
    f=np.bincount(x,minlength=NL)/len(x); base=f**3/np.sum(f**3)
    Pr(f'  baseline (three-way agreement alone, p^3): P(space) = {base[0]:.2f}, top '+' '.join(f'{name(i)}:{base[i]:.2f}' for i in np.argsort(base)[::-1][:4]))
    Pr(f'  P(a=space and g=space) = {P[0,:,0].sum():.3f}   (both header ends are word ends: E4 group ends at 20, E1 group at 24)')
    Pr()
open('out/tmplcrib.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

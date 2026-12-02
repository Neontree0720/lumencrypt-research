"""§26: how likely are the REAL agree/differ shapes of east-1/west-1 (obstacle) and east-4/east-5 (stutter)
 under the best deck model of §24 (common B, reversible, s swaps per letter, position 0 outside the deck)?

 Real (§17, resync_all.py), positions after the shared header:
   E1/W1 25-49:  differ 25-28 | same 29-32 | differ 33-36 | same 37-49           (then 50+ differ)
   E4/E5 21-42:  D D D D S S S D S S S D D D S D D S S S D S                       (then 43+ differ)
 A memoryless model (prog / m7 / wordprog) reproduces either shape with probability 1 once the plaintext differs
 exactly at the 'differ' positions.  In a deck cipher a plaintext difference is never forgotten: afterwards the
 outputs differ whenever the trajectory hits the difference set.  So for each plaintext edit we estimate
 P(exact real shape | edit) under the deck model.

 Edits tried (natural Finnish Kalevala text, 29 tokens incl. space; the edited tokens differ position by position)
   E1/W1  swap     : a = ..X M Y.., b = ..Y M X..   (community explanation, e.g. EAST..WEST / WEST..EAST)
          two-sub  : X->X', Y->Y' independently    (memoryless-equivalent edit)
          one-sub  : only X->X'; 33-36 must then differ by deck memory alone
   E4/E5  all-D    : plaintext differs at every 'D' position (memoryless-equivalent edit)
          first4   : plaintext differs only at 21-24 (minimum allowed by stutter_C.py, §23); the rest by memory
 Also reported: P(the long tail 37-49 all same | swap), the part the community cites as 'reproducible'."""
import sys, random, zlib
_keep=sys.argv[:]; sys.argv=['x']
src=open('scripts/gak_first.py',encoding='utf-8').read()
exec(src[:src.index("if __name__=='__main__':\n")])   # this resets _a to ['x'], so restore it afterwards
sys.argv=_a=_keep

E1W1_D=set(range(25,29))|set(range(33,37)); E1W1_RANGE=range(25,50)
E4E5_D={21,22,23,24,28,32,33,34,36,37,41};  E4E5_RANGE=range(21,43)
def chunk(r,n): i=r.randrange(len(fi)-n); return fi[i:i+n]
def differing(r,x):
    """a natural-text chunk of the same length that differs from x at every position"""
    for _ in range(1000):
        y=chunk(r,len(x))
        if all(p!=q for p,q in zip(x,y)): return y
    return [ (v+1+r.randrange(NL-1))%NL for v in x]
def shape(a,b,rng_,D): return all((a[t]!=b[t])==(t in D) for t in rng_)

def e1w1(PL,D0,r,edit):
    t=chunk(r,49); X=t[24:28]; M=t[28:32]; Y=differing(r,X); suf=t[32:45]; pre=t[:24]
    if edit=='swap':     A=pre+X+M+Y+suf; B=pre+Y+M+X+suf
    elif edit=='two-sub':A=pre+X+M+Y+suf; B=pre+differing(r,X)+M+differing(r,Y)+suf
    elif edit=='none':   A=B=pre+X+M+Y+suf                       # sanity: everything must agree
    else:                A=pre+X+M+Y+suf; B=pre+differing(r,X)+M+Y+suf
    a=run(PL,None,D0,0,A); b=run(PL,None,D0,1,B)
    return shape(a,b,E1W1_RANGE,E1W1_D), all(a[t]==b[t] for t in range(37,50)), sum(a[t]==b[t] for t in range(37,50))

def e4e5(PL,D0,r,edit):
    t=chunk(r,42); u=t[:]
    Dpos=sorted(E4E5_D) if edit=='all-D' else [21,22,23,24]
    for p in Dpos: u[p-1]=(t[p-1]+1+r.randrange(NL-1))%NL
    a=run(PL,None,D0,0,t); b=run(PL,None,D0,1,u)
    S=[p for p in E4E5_RANGE if p not in E4E5_D]
    return shape(a,b,E4E5_RANGE,E4E5_D), sum(a[p]==b[p] for p in S)/len(S)

if __name__=='__main__' and 'joint' not in _a:
    K=int(_a[1]) if len(_a)>1 else 3000
    out=[]; P=lambda s:(print(s,flush=True),out.append(s))
    P(f'{K} keys per cell, one text per key; deck model = §24 "outside" (reversible, common random B, s swaps/letter)')
    r=random.Random(1); PL,_,D0=keygen('outside',8,r)
    assert all(e1w1(PL,D0,r,'none')[1] for _ in range(50)), 'sanity failed'
    for mode,s,kw in [('outside',s,{}) for s in (1,2,3,5,8,10,15)]+[('biased',s,{'alpha':2}) for s in (5,10)]:
        r=random.Random(zlib.crc32(f'pairs{mode}{s}'.encode())); keys=[keygen(mode,s,r,**kw)[::2] for _ in range(K)]
        row=[f'{mode} s={s:2}'+(' alpha=2' if kw else '')]
        for edit in ('swap','two-sub','one-sub'):
            res=[e1w1(PL,D0,r,edit) for PL,D0 in keys]
            row.append(f'E1W1 {edit}: P(shape)={sum(x[0] for x in res)/K:.4f}'
                       +(f' P(37-49 same)={sum(x[1] for x in res)/K:.3f} mean same {sum(x[2] for x in res)/K:4.1f}/13' if edit=='swap' else ''))
        for edit in ('all-D','first4'):
            res=[e4e5(PL,D0,r,edit) for PL,D0 in keys]
            row.append(f'E4E5 {edit}: P(shape)={sum(x[0] for x in res)/K:.5f} S-agree={sum(x[1] for x in res)/K:.2f} (real 1.00)')
        P('\n   '.join(row))
    open('out/gak_pairs.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

# joint: both shapes under the SAME key (the real messages share one key); best edits from the table above
def joint(mode,s,kw,K,seed):
    r=random.Random(seed); n1=n2=nb=0
    for _ in range(K):
        PL,_,D0=keygen(mode,s,r,**kw)
        a=e1w1(PL,D0,r,'swap')[0] or e1w1(PL,D0,r,'two-sub')[0]      # either edit counts (generous to the deck model)
        b=e4e5(PL,D0,r,'all-D')[0]
        n1+=a; n2+=b; nb+=a and b
    return n1/K,n2/K,nb/K
if __name__=='__main__' and 'joint' in _a:
    KJ=int(_a[_a.index('joint')+1])
    for mode,s,kw in (('outside',1,{}),('outside',2,{}),('biased',5,{'alpha':2})):
        p1,p2,pb=joint(mode,s,kw,KJ,zlib.crc32(f'joint{mode}{s}'.encode()))
        line=f'JOINT {mode} s={s}{" alpha=2" if kw else ""} ({KJ} keys): P(E1W1 swap|two-sub)={p1:.4f} P(E4E5 all-D)={p2:.4f} P(both, same key)={pb:.5f}'
        print(line,flush=True); open('out/gak_pairs.txt','a',encoding='utf-8').write(line+'\n')

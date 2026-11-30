"""§19 follow-up: how strongly does 'zero doubles' (real: 0 of 1027 adjacent pairs) discriminate the surviving
 short-memory models on the REAL copy structure (build_real.py)?
   prog k=37  : no doubles inside a phrase by construction (k in [A, 83-A]); at a phrase start the table changes
                -> chance collision ~1/83 per phrase start
   wordprog   : no doubles inside a word (P_L(0)!=0); at every word boundary the state resets -> ~1/83 per boundary
   GAK        : no doubles anywhere (P_L(0)!=0) -- but rejected by resync (§16-17)
 Collisions in copied text repeat in every copy (they do not depend on the phrase table), so the simulation, not
 the naive (82/83)^B, gives P(0 doubles).  Also reports WHERE simulated doubles sit (phrase start / word start)."""
import sys, random
_a=sys.argv[:]; sys.argv=['x']
src=open('scripts/build_real.py',encoding='utf-8').read(); exec(src[:src.index("if __name__=='__main__' and 'ideal' not in _a:")])
sys.argv=_a
T=int(_a[1]) if len(_a)>1 else 300
Ls,Bs=stream('corpora/fi_kalevala.txt')
print('REAL: 0 doubles in 1027 adjacent pairs (shuffle expectation 13.2, §15.1)')
for minrep in (5,3):
    cls,starts,mem=structure(minrep)
    nst=sum(len(v)-1 for v in starts.values())          # phrase starts after position 1 (position 1 follows the ID)
    print(f'\n== copy structure rep>={minrep}: phrase starts (excluding position 1) = {nst}')
    for name,E in (('prog k=37 (§11.4)',E_prog),('wordprog (§16)',E_wordprog),('GAK (§14)',E_gak)):
        cnt=[]; where={'phrase start':0,'word start':0,'inside word':0}; nwb=[]
        for seed in range(T):
            P=plaintext(cls,mem,Ls,Bs,random.Random(seed)); S=E(P,starts,seed+1); c=0
            nwb.append(sum(fl[t] for k,(p,fl) in P.items() for t in range(2,len(p)) if t not in starts[k]))
            for k,s in S.items():
                fl=P[k][1]
                for t in range(2,len(s)):
                    if s[t]==s[t-1]:
                        c+=1; where['phrase start' if t in starts[k] else 'word start' if fl[t] else 'inside word']+=1
            cnt.append(c)
        p0=sum(x==0 for x in cnt)/T; tot=sum(cnt) or 1
        print(f'  {name:20} mean doubles={sum(cnt)/T:4.2f}  P(0 doubles)={p0:.3f}  '
              f'located: '+', '.join(f'{k} {v/tot:.0%}' for k,v in where.items())+f'   (word boundaries not at phrase start ~{sum(nwb)/T:.0f})',flush=True)

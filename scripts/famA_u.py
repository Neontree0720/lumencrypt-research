"""Family A copies aligned by passage position u (u=0 = east-1@32 / east-2@37 / ... as in §3.3).
 All surviving short-memory models (prog, wordprog) predict: one constant mapping between any two copies,
 i.e. identical repeat pattern over the common u-range (no u-dependence) -> this checks pattern consistency
 pairwise over every u, lists every internal repeat (u1,u2) and which copies show it / contradict it.
 Special question: east-1 and west-1 differ at u=1..4 (positions 33-36). Which version carries the family-A
 pattern (repeat u2=u19 seen in other copies)?"""
import json, itertools
S=json.load(open('data/seq.json'))
OCC={'e1@32':('east-1',32),'e1@60':('east-1',60),'e2@37':('east-2',37),'e2@72':('east-2',72),
     'e3@93':('east-3',93),'w1@32':('west-1',32),'w1@62':('west-1',62)}
U=range(-3,34)
def sym(o,u):
    k,s=OCC[o]; t=s+u
    return S[k][t] if 0<=t<len(S[k]) else None
grid={o:[sym(o,u) for u in U] for o in OCC}
print('u    '+' '.join(f'{u:>3}' for u in U))
for o,row in grid.items(): print(f'{o:5}'+' '.join(f'{x:>3}' if x is not None else '  .' for x in row))
# pairwise: maximal u-window (containing u=0..10) with a consistent bijection
def window(a,b):
    best=None
    for lo in range(-3,1):
        for hi in range(33,9,-1):
            m={}; inv={}; ok=True
            for u in range(lo,hi+1):
                x,y=sym(a,u),sym(b,u)
                if x is None or y is None: ok=False; break
                if m.get(x,y)!=y or inv.get(y,x)!=x: ok=False; break
                m[x]=y; inv[y]=x
            if ok and (best is None or hi-lo>best[1]-best[0]): best=(lo,hi)
    return best
print('\nmaximal consistent u-window per pair (one bijection, u=lo..hi):')
for a,b in itertools.combinations(OCC,2): print(f'  {a} ~ {b}: {window(a,b)}')
# internal repeats u1<u2 (d<=30) per copy, and agreement across copies
rep={}
for o in OCC:
    for u1 in U:
        for u2 in U:
            if u1<u2<=u1+30 and sym(o,u1) is not None and sym(o,u1)==sym(o,u2): rep.setdefault((u1,u2),[]).append(o)
print('\ninternal repeats: (u1,u2) -> copies showing it | copies where both defined but symbols differ')
for (u1,u2),os in sorted(rep.items()):
    contra=[o for o in OCC if o not in os and sym(o,u1) is not None and sym(o,u2) is not None]
    print(f'  ({u1:3},{u2:3})  d={u2-u1:2}  shown {os}  | not {contra}')
# healing between ISOMORPHIC copies: after a pair's window ends, does the same bijection come back later?
print('\nafter the window end: u where the window bijection predicts copy b from copy a (agree / testable)')
for a,b in itertools.combinations(OCC,2):
    lo,hi=window(a,b); m={sym(a,u):sym(b,u) for u in range(lo,hi+1)}
    test=[(u,m[sym(a,u)]==sym(b,u)) for u in range(hi+1,34) if sym(a,u) in m and sym(b,u) is not None]
    agree=[u for u,ok in test if ok]
    if test: print(f'  {a} ~ {b}: window {lo}..{hi}; later agree {len(agree)}/{len(test)} at u={agree}')

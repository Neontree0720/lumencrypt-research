"""Wiki claim (Lymm, 'The Stutter Section'): the short desyncs in east-4/east-5 can arise from IDENTICAL plaintext
 in a GAK/deck cipher, because the first characters (position 0) differ.
 Test: with identical plaintext after position 0, c_b(t) = C(c_a(t)) for ONE fixed injective C over the whole
 shared stretch (C = D0 P_b P_a^-1 D0^-1).  Split the stretch into maximal runs consistent with one C."""
import json, sys
S=json.load(open('data/seq.json'))
def runs(k1,k2,T1,T2):
    a,b=S[k1],S[k2]; out=[]; cur={}; start=T1
    for t in range(T1,T2+1):
        x,y=a[t],b[t]; inv={v:k for k,v in cur.items()}
        if (x in cur and cur[x]!=y) or (y in inv and inv[y]!=x):
            out.append((start,t-1,cur,(x,y,cur.get(x),inv.get(y)))); cur={}; start=t
        cur[x]=y
    out.append((start,T2,cur,None)); return out
for k1,k2,T1,T2 in (('east-4','east-5',1,42),('east-1','west-1',1,49),('east-4','west-4',1,23)):
    R=runs(k1,k2,T1,T2)
    print(f'{k1}/{k2} {T1}..{T2}: needs at least {len(R)-1} change(s) of the deck relation C')
    for s,e,C,why in R:
        mv={k:v for k,v in C.items() if k!=v}
        print(f'   {s:2}..{e:2}  moved={mv}' + (f'   <- breaks at {e+1}: {why[0]}->{why[1]} conflicts with {why[0]}->{why[2]} / {why[3]}->{why[1]}' if why else ''))
# ---- corrected count: a position whose PLAINTEXT differs is unconstrained, and C may change right after it.
# Minimal number of differing plaintext positions = greedy: extend the consistent run; at a conflict, mark that
# position as 'plaintext differs' (skip it) and start a fresh C from the next position.
def min_diff(k1,k2,T1,T2):
    a,b=S[k1],S[k2]; cur={}; marks=[]; segs=[]; start=T1
    for t in range(T1,T2+1):
        x,y=a[t],b[t]; inv={v:k for k,v in cur.items()}
        if (x in cur and cur[x]!=y) or (y in inv and inv[y]!=x):
            marks.append(t); segs.append((start,t-1,cur)); cur={}; start=t+1; continue
        cur[x]=y
    segs.append((start,T2,cur)); return marks,segs
print('\n== corrected: minimal set of positions whose plaintext must differ (GAK/XGAK, any shuffles)')
for k1,k2,T1,T2 in (('east-4','east-5',1,42),('east-1','west-1',1,49),('east-4','west-4',1,23)):
    marks,segs=min_diff(k1,k2,T1,T2)
    print(f'{k1}/{k2} {T1}..{T2}: at least {len(marks)} differing plaintext position(s); greedy marks {marks}')
    for s,e,C in segs:
        print(f'   {s:2}..{e:2}  C moves {sum(k!=v for k,v in C.items())} of {len(C)} visited symbols: { {k:v for k,v in C.items() if k!=v} }')

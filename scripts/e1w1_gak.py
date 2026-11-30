"""east-1 / west-1 positions 25..49 under the GAK deck model (output_t = D0 . P_1...P_t (0)).
 While two messages share plaintext, c' = C(c) for ONE fixed permutation C = D' D^-1 (decks at the point
 the plaintexts re-join).  Split 25..49 into maximal runs consistent with a single injective C and report
 how many fixed points each run's C must have (resync = C fixes every symbol visited)."""
import json
S=json.load(open('data/seq.json')); a,b=S['east-1'],S['west-1']
import sys; T0=int(sys.argv[1]) if len(sys.argv)>1 else 25
runs=[]; cur={}; start=T0
for t in range(T0,50):
    x,y=a[t],b[t]
    inv={v:k for k,v in cur.items()}
    if (x in cur and cur[x]!=y) or (y in inv and inv[y]!=x):
        runs.append((start,t-1,cur)); cur={}; start=t
    cur[x]=y
runs.append((start,49,cur))
for s,e,C in runs:
    fixed=sum(k==v for k,v in C.items())
    print(f'{s:2}..{e:2}  pairs={len(C):2}  fixed={fixed:2}  moved={ {k:v for k,v in C.items() if k!=v} }')
print('diff positions:',[t for t in range(25,50) if a[t]!=b[t]])

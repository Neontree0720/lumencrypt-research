"""§16.4 falsification test for 'wordprog' (and any healing model): find EVERY place where two messages carry
 identical ciphertext on a common alignment (runs of >=MINRUN equal symbols; 4 in a row by chance ~ 83^-4),
 and look at the gaps between consecutive identical runs on the same alignment.
   healing models (wordprog, model 7): gap = one contiguous block of differences, then exact agreement again.
   persistent deck (GAK): no agreement after the first difference except chance (1/83 per position).
 For each gap report length and number of chance-like matches inside it."""
import json, itertools
S=json.load(open('data/seq.json')); ks=list(S); MINRUN=3
def runs(a,b,sh):
    """identical runs between a[t] and b[t+sh]"""
    out=[]; t0=max(0,-sh); t1=min(len(a),len(b)-sh); t=t0
    while t<t1:
        if a[t]==b[t+sh]:
            u=t
            while u<t1 and a[u]==b[u+sh]: u+=1
            if u-t>=MINRUN: out.append((t,u-1))
            t=u
        else: t+=1
    return out
rows=[]
for k1,k2 in itertools.combinations(ks,2):
    a,b=S[k1],S[k2]
    for sh in range(-len(a)+1,len(b)):
        R=runs(a,b,sh)
        if not R: continue
        for (s,e) in R: rows.append(('run',k1,k2,sh,s,e))
        for (s1,e1),(s2,e2) in zip(R,R[1:]):
            g=list(range(e1+1,s2)); inside=sum(a[t]==b[t+sh] for t in g)
            rows.append(('gap',k1,k2,sh,e1+1,s2-1,len(g),inside))
# self-alignments inside one message (isomorph copies are different symbols, but exact repeats would show here)
for k in ks:
    a=S[k]
    for sh in range(1,len(a)):
        for (s,e) in runs(a,a,sh): rows.append(('run',k,k,sh,s,e))
print(f'identical runs (>= {MINRUN}) by message pair and alignment (sh: k2 index = k1 index + sh):')
for r in rows:
    if r[0]=='run': print(f'  {r[1]:7} {r[2]:7} sh={r[3]:+3d}  {r[4]:3}..{r[5]:3}  len={r[5]-r[4]+1}')
print('\ngaps between consecutive identical runs on the SAME alignment:')
for r in rows:
    if r[0]=='gap': print(f'  {r[1]:7} {r[2]:7} sh={r[3]:+3d}  gap {r[4]:3}..{r[5]:3}  len={r[6]:2}  matches inside gap={r[7]}')
json.dump(rows,open('out/resync_all.json','w'))

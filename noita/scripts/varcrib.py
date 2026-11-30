"""Variant-pair crib (§21 follow-up).  Pattern-only cribs cannot work for wordprog (its in-phrase symbols are a
 hash of (word index, word prefix): a repeat is a pure collision, so any text passes).  But the SHARED-TEXT pairs
 can be cribbed under both models, and the two models predict different diff/same strings:
   letter model (prog / any memoryless letter cipher):  S at t  <=>  letters equal at t
   wordprog:                                            S at t  <=>  (word index, word prefix) equal at t
 Target pairs (real):
   east-4/east-5 : 20 identical, then DDDDSSSDSSSDDDSDDSSSDS   (positions 21..42)
   east-1/west-1 : 24 identical, then DDDDSSSSDDDDSSSSSSSSSSSSS (positions 25..49)
 Search every pair of corpus positions (i, j>=i+L) whose first H letters are identical (H=20 / 24) and score the
 next letters.  Kalevala is full of repeated lines with small variations, i.e. exactly this kind of pair.
 Baseline: the same candidate pairs scored against 300 shuffled target strings (first D kept) -> how special
 is the real string's hit count.  Streams: letters without spaces (word-start flags kept) and with space-as-letter."""
import re, random, sys
from collections import defaultdict
TARGETS={'e4/e5':(20,'DDDDSSSDSSSDDDSDDSSSDS'),'e1/w1':(24,'DDDDSSSSDDDDSSSSSSSSSSSSS')}
def stream(path,space):
    s=open(path,encoding='utf-8').read().lower(); w=re.sub(r'[^a-zäöå]+',' ',s).split()
    L=[];F=[]
    for x in w:
        for j,ch in enumerate(x): L.append(ch); F.append(j==0)
        if space: L.append(' '); F.append(False)
    return L,F
def pat_letter(L,i,j,H,n): return ''.join('S' if L[i+H+t]==L[j+H+t] else 'D' for t in range(n))
def keyseq(L,F,i,H,n):
    """wordprog key (word index, prefix) for positions i..i+H+n-1, phrase reset at i"""
    out=[]; m=0; pre=''
    for t in range(i,i+H+n):
        if F[t] and t>i: m+=1; pre=''
        pre+=L[t]; out.append((m,pre))
    return out
def pat_word(L,F,i,j,H,n):
    a=keyseq(L,F,i,H,n); b=keyseq(L,F,j,H,n)
    if a[:H]!=b[:H]: return None
    return ''.join('S' if a[H+t]==b[H+t] else 'D' for t in range(n))
def run(path,space,name,H,tgt,R=300):
    L,F=stream(path,space); n=len(tgt); idx=defaultdict(list)
    for i in range(len(L)-H-n): idx[''.join(L[i:i+H])].append(i)
    cands=[]
    for pos in idx.values():
        if len(pos)<2 or len(pos)>60: continue          # skip extremely frequent refrains (combinatorial blow-up)
        for a in range(len(pos)):
            for b in range(a+1,len(pos)):
                i,j=pos[a],pos[b]
                if j<i+H+n: continue
                if L[i+H]==L[j+H] and F[i+H]==F[j+H]: continue   # must diverge right after the identical block
                cands.append((i,j))
    pl=[pat_letter(L,i,j,H,n) for i,j in cands]
    pw=[pat_word(L,F,i,j,H,n) for i,j in cands]
    r=random.Random(0); shuf=[]
    for _ in range(R):
        t=list(tgt[1:]); r.shuffle(t); shuf.append('D'+''.join(t))
    res={}
    for model,P in (('letter',pl),('wordprog',pw)):
        from collections import Counter
        C=Counter(p for p in P if p)
        real=C[tgt]; base=[C[s] for s in shuf]
        ge=sum(b>=real for b in base)/R; mb=sum(base)/R
        hits=[(i,j) for (i,j),p in zip(cands,P) if p==tgt][:3]
        res[model]=(real,mb,ge,hits)
    print(f'[{name} {"space" if space else "nospace"}] {path.split("/")[-1]:16} candidates={len(cands):6}  '
          +' | '.join(f'{m}: hits={v[0]} (shuffled-target mean {v[1]:.2f}, P(shuf>=real)={v[2]:.2f})' for m,v in res.items()),flush=True)
    for m,v in res.items():
        for i,j in v[3]:
            print(f'     {m} hit: "{"".join(L[i:i+H+n])}"  /  "{"".join(L[j:j+H+n])}"')
if __name__=='__main__' and 'graded' not in sys.argv:
    for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt','corpora/en_noita.txt'):
        for space in (False,True):
            for name,(H,tgt) in TARGETS.items(): run(path,space,name,H,tgt)
# ---------------- graded version: distance to the real string and resync statistics ----------------
def shape(p):
    return p.count('S'), sum(1 for a,b in zip(p,p[1:]) if a=='D' and b=='S')
def graded(path,space,name,H,tgt,R=300):
    L,F=stream(path,space); n=len(tgt); idx=defaultdict(list)
    for i in range(len(L)-H-n): idx[''.join(L[i:i+H])].append(i)
    cands=[]
    for pos in idx.values():
        if len(pos)<2 or len(pos)>60: continue
        for a in range(len(pos)):
            for b in range(a+1,len(pos)):
                i,j=pos[a],pos[b]
                if j>=i+H+n and not (L[i+H]==L[j+H] and F[i+H]==F[j+H]): cands.append((i,j))
    rs,rt=shape(tgt); r=random.Random(0)
    shuf=[]
    for _ in range(R):
        t=list(tgt[1:]); r.shuffle(t); shuf.append('D'+''.join(t))
    out=[]
    for model in ('letter','wordprog'):
        P=[pat_letter(L,i,j,H,n) if model=='letter' else pat_word(L,F,i,j,H,n) for i,j in cands]; P=[p for p in P if p]
        ham=lambda p,q: sum(a!=b for a,b in zip(p,q))
        dmin=min(ham(p,tgt) for p in P); dsh=sum(min(ham(p,s) for p in P) for s in shuf[:60])/60
        sh=[shape(p) for p in P]
        fS=sum(s>=rs for s,_ in sh)/len(P); fT=sum(t>=rt for _,t in sh)/len(P); fB=sum(s>=rs and t>=rt for s,t in sh)/len(P)
        best=sorted(zip(P,cands),key=lambda x:ham(x[0],tgt))[:1]
        out.append(f'{model}: min Hamming {dmin} (shuffled targets {dsh:.1f}); P(#S>={rs})={fS:.3f} P(#D->S>={rt})={fT:.3f} both={fB:.4f}')
        for p,(i,j) in best: out.append(f'      closest ({ham(p,tgt)}): {p}  "{"".join(L[i:i+H+n])}" / "{"".join(L[j:j+H+n])}"')
    print(f'[{name} {"space" if space else "nospace"}] {path.split("/")[-1]} candidates={len(cands)}  real #S={rs} #D->S={rt}')
    for o in out: print('   '+o,flush=True)
if __name__=='__main__' and 'graded' in sys.argv:
    for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt'):
        for space in (False,True):
            for name,(H,tgt) in TARGETS.items(): graded(path,space,name,H,tgt)

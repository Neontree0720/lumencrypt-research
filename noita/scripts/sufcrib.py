"""§31: the 'suffix reading' of the east-4/east-5 stutter.
 Real same/diff string, positions 25..41:  SSSD SSSDDD SDD SSSD   (then 42 = S, 43.. = D with a +1 shift)
 Reading under test: four words of length 4, 6, 3, 4 whose last 1, 3, 2, 1 letters differ (same stems, other endings),
 i.e. word starts at offsets 0, 4, 10, 13, 17.  Every D-run then ends exactly at a word end.
 Tests (all against shuffled same/diff strings with the same number of S and D):
  A. corpus pair search: pairs of corpus positions (i, j) whose letters give the string
       L = letter model   (S <=> letters equal),   W = wordprog  (S <=> (word index, word prefix) equal, word start at 0)
     -> does natural text produce the real string more often than a shuffled one?
  B. among the L hits, where are the word starts?  If the suffix reading is the natural reading of this string,
     word starts should pile up at the D->S offsets (4, 10, 13, 17) and not elsewhere.
  C. lexicon: per slot (length n, last k letters differ) the number of word-type pairs, against the mirrored slot
     (FIRST k letters differ), and the number of corpus 4-word runs of lengths 4,6,3,4 in which every word has a partner.
  Second baseline (argument 'runs'): strings with the same run lengths in another order -> out/sufcrib_runs.txt.
 Streams are letters without spaces, word-start flags kept (as varcrib.py)."""
import re, random, sys
import numpy as np
from collections import defaultdict, Counter
T17='SSSDSSSDDDSDDSSSD'; B17=(0,4,10,13,17); SLOTS=((4,1),(6,3),(3,2),(4,1))
T22='DDDD'+T17+'S'
QSLOTS=((7,4),(4,1),(4,3),(5,2))      # reading Q on 21..40: words start where a D-run starts, endings shared
ALPHA='abcdefghijklmnopqrstuvwxyzäöå'
def load(path):
    s=open(path,encoding='utf-8').read().lower(); w=re.sub(r'[^a-zäöå]+',' ',s).split()
    L=[];F=[]
    for x in w:
        for j,ch in enumerate(x): L.append(ALPHA.index(ch)); F.append(j==0)
    return np.array(L,dtype=np.int64),np.array(F,dtype=bool),w
def groups(L,pat):
    """corpus positions grouped by the letters at the S offsets of pat -> (pairs from groups of 2, list of larger groups)"""
    n=len(pat); N=len(L)-n; key=np.zeros(N,dtype=np.int64)
    for o,c in enumerate(pat):
        if c=='S': key=key*32+L[o:o+N]
    order=np.argsort(key,kind='stable'); ks=key[order]
    st=np.flatnonzero(np.r_[True,ks[1:]!=ks[:-1]]); sz=np.r_[st[1:],len(ks)]-st
    two=st[sz==2]; big=[order[a:a+z] for a,z in zip(st[sz>2],sz[sz>2])]
    return order[two],order[two+1],big
def keyeq(L,F,i,j,n):
    """wordprog same/diff string for windows at i and j (word index and prefix both reset at offset 0)"""
    out=[]; mi=mj=0; si=sj=0
    for t in range(n):
        if t and F[i+t]: mi+=1; si=t
        if t and F[j+t]: mj+=1; sj=t
        out.append('S' if mi==mj and si==sj and (L[i+si:i+t+1]==L[j+sj:j+t+1]).all() else 'D')
    return ''.join(out)
def search(L,F,pat,cap=3000):
    """-> (L hit pairs, W hit pairs), each deduplicated by window text (a repeated line counts once)"""
    n=len(pat); D=[o for o,c in enumerate(pat) if c=='D']; hl={}; hw={}
    txt=lambda p: L[p:p+n].tobytes()+F[p+1:p+n+1].tobytes()
    def add(h,i,j):
        a,b=txt(i),txt(j); h.setdefault((a,b) if a<b else (b,a),(i,j))
    W=np.arange(n); Dn=np.array(D)
    g0,g1,big=groups(L,pat)
    # groups of two, vectorised
    far=np.abs(g0-g1)>=n
    okl=(L[g0[:,None]+Dn]!=L[g1[:,None]+Dn]).all(1)&far
    for i,j in zip(g0[okl],g1[okl]): add(hl,int(i),int(j))
    c=far&F[g0]&F[g1]; c0,c1=g0[c],g1[c]
    ident=(L[c0[:,None]+W]==L[c1[:,None]+W]).all(1)&(F[c0[:,None]+W]==F[c1[:,None]+W]).all(1)
    for i,j in zip(c0[~ident],c1[~ident]):
        if keyeq(L,F,int(i),int(j),n)==pat: add(hw,int(i),int(j))
    for g in big:
        if len(g)>cap: g=g[:cap]
        A=L[g[:,None]+Dn[None,:]]                                # letters at D offsets
        far=np.abs(g[:,None]-g[None,:])>=n
        ok=np.triu((A[:,None,:]!=A[None,:,:]).all(-1)&far,1)
        for a,b in zip(*np.nonzero(ok)): add(hl,int(g[a]),int(g[b]))
        # wordprog: both windows start a word; only the first letter of a D-run has to differ
        ws=np.flatnonzero(F[g])
        if len(ws)>1:
            gw=g[ws]; Fw=F[gw[:,None]+W[None,:]]; Lw=L[gw[:,None]+W[None,:]]
            same=(Fw[:,None,:]==Fw[None,:,:]).all(-1)&(Lw[:,None,:]==Lw[None,:,:]).all(-1)
            for a in range(len(gw)):
                for b in range(a+1,len(gw)):
                    if same[a,b] or abs(int(gw[a])-int(gw[b]))<n: continue
                    if keyeq(L,F,int(gw[a]),int(gw[b]),n)==pat: add(hw,int(gw[a]),int(gw[b]))
    return list(hl.values()),list(hw.values())
def edges(pat):
    """offsets where a D-run ends (D->S: word start under the suffix reading P) and where one starts (S->D: reading Q)"""
    n=len(pat)
    ds=[o for o in range(1,n) if pat[o-1]=='D' and pat[o]=='S']; sd=[o for o in range(1,n) if pat[o-1]=='S' and pat[o]=='D']
    return ds,sd,[o for o in range(1,n) if o not in ds and o not in sd]
def starts(L,F,pairs,pat):
    """-> sums of 'both members start a word' at D->S, S->D and other offsets, and the numbers of offsets"""
    ds,sd,ot=edges(pat); r=np.zeros(6)
    for i,j in pairs:
        b=F[i:i+len(pat)]&F[j:j+len(pat)]
        r+= [b[ds].sum(),len(ds),b[sd].sum(),len(sd),b[ot].sum(),len(ot)]
    return r
def shuffles(pat,R,r):
    out=[]
    while len(out)<R:
        t=list(pat); r.shuffle(t); t=''.join(t)
        if t!=pat: out.append(t)
    return out
def runshuffles(pat,R,r):
    """stricter baseline: keep the run lengths, permute the S-runs among themselves and the D-runs among themselves"""
    runs=[m.group() for m in re.finditer(r'S+|D+',pat)]; a=runs[0::2]; b=runs[1::2]; out=[]
    while len(out)<R:
        x=a[:]; y=b[:]; r.shuffle(x); r.shuffle(y)
        t=''.join(u+v for u,v in zip(x,y+['']))
        if t!=pat: out.append(t)
    return out
def mirror(pat,bounds):
    """same words, but the D letters moved to the FRONT of each word"""
    return ''.join(pat[a:b][::-1] for a,b in zip(bounds,bounds[1:]))
if __name__=='__main__':
    R=int(sys.argv[1]) if len(sys.argv)>1 else 100
    RUNS='runs' in sys.argv; gen=runshuffles if RUNS else shuffles; tag='run-shuffled' if RUNS else 'shuffled'
    out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
    M17=mirror(T17,B17)
    Pr(f'real 25..41: {T17}   word starts (suffix reading) {B17}   mirrored control: {M17}')
    for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt','corpora/en_noita.txt'):
        L,F,words=load(path); name=path.split('/')[-1]
        Pr(f'\n=== {name}: {len(L)} letters, {len(words)} words, {len(set(words))} types, mean word length {len(L)/len(words):.2f}')
        # ---- A: corpus pair search
        r=random.Random(1); show=lambda p,n: ''.join((' ' if F[p+t] and t else '')+ALPHA[L[p+t]] for t in range(n))
        for label,pat in (('25..41',T17),('21..42',T22)):
            n=len(pat); hl,hw=search(L,F,pat); acc=np.zeros(6); bl=[]; bw=[]
            for sp in gen(pat,R,r):
                a,b=search(L,F,sp); bl.append(len(a)); bw.append(len(b)); acc+=starts(L,F,a,sp)
            Pr(f'A [{label}] L hits {len(hl)}  ({tag} strings: mean {np.mean(bl):.1f}, median {np.median(bl):.0f}, max {max(bl)}, P(shuf>=real)={np.mean([b>=len(hl) for b in bl]):.2f})'
               f' | W hits {len(hw)}  ({tag}: mean {np.mean(bw):.2f}, max {max(bw)}, P(shuf>=real)={np.mean([b>=len(hw) for b in bw]):.2f})')
            if label=='25..41':
                ml,mw=search(L,F,M17); Pr(f'A [mirror] L hits {len(ml)} | W hits {len(mw)}')
            # ---- B: word starts among the L hits
            if hl:
                q=starts(L,F,hl,pat); ds,sd,ot=edges(pat)
                f=lambda v,k: (v[k]/v[k+1] if v[k+1] else float('nan'))
                Pr(f'B  P(both members start a word)  at D->S offsets {ds}: {f(q,0):.2f}   at S->D offsets {sd}: {f(q,2):.2f}   elsewhere: {f(q,4):.2f}   (n={len(hl)})')
                Pr(f'B  same, hits of the {tag} strings (their own offsets):  D->S {f(acc,0):.2f}   S->D {f(acc,2):.2f}   elsewhere {f(acc,4):.2f}')
                P_=np.mean([all(F[i+o] and F[j+o] for o in ds) for i,j in hl]); Q_=np.mean([all(F[i+o] and F[j+o] for o in sd) for i,j in hl])
                Pr(f'B  hits with word starts at ALL D->S offsets (reading P): {P_:.3f}   at ALL S->D offsets (reading Q): {Q_:.3f}')
                for i,j in hl[:6]: Pr(f'     e.g. "{show(i,n)}" / "{show(j,n)}"')
        if RUNS: continue
        # ---- C: lexicon
        V=Counter(words); types=list(V)
        def npairs(n,k,front):
            bucket=defaultdict(list)
            for w in types:
                if len(w)==n: bucket[w[k:] if front else w[:n-k]].append(w[:k] if front else w[n-k:])
            c=0; has=set()
            for stem,ends in bucket.items():
                for a in range(len(ends)):
                    for b in range(a+1,len(ends)):
                        if all(x!=y for x,y in zip(ends[a],ends[b])):
                            c+=1; has.add((stem,ends[a])); has.add((stem,ends[b]))
            ntyp=sum(1 for w in types if len(w)==n)
            return c,len(has),ntyp,has
        hs=[]
        for n,k in SLOTS:
            c,h,nt,has=npairs(n,k,False); hs.append(has)
            Pr(f'C  reading P slot: length {n}, last {k} differ: {c} type pairs, {h}/{nt} types have a partner')
        for n,k in QSLOTS:
            c,h,nt,_=npairs(n,k,True)
            Pr(f'C  reading Q slot: length {n}, first {k} differ: {c} type pairs, {h}/{nt} types have a partner')
        runs=part=0
        for t in range(len(words)-3):
            ws=words[t:t+4]
            if tuple(map(len,ws))!=(4,6,3,4): continue
            runs+=1
            if all((w[:n-k],w[n-k:]) in hs[x] for x,(w,(n,k)) in enumerate(zip(ws,SLOTS))): part+=1
        Pr(f'C  corpus runs of word lengths 4,6,3,4: {runs}; every word has an ending-variant in the lexicon: {part}')
    open('out/sufcrib_runs.txt' if RUNS else 'out/sufcrib.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

import json, random, re, sys, itertools, math
from collections import Counter, defaultdict
from scipy.stats import chi2
N=83
real=json.load(open('data/seq.json')); L={k:len(v) for k,v in real.items()}
import os
raw=(open('/usr/share/common-licenses/GPL-3').read()+open('/usr/share/common-licenses/Apache-2.0').read()
     if os.path.exists('/usr/share/common-licenses/GPL-3') else open('corpora/en_license.txt',encoding='utf-8').read())
low=re.sub(r' +',' ',re.sub(r'[^a-z ]+',' ',raw.lower()))
def h(x): return (hash(x)&0xffffffff)
import hashlib
def hm(x): return int(hashlib.md5(x.encode()).hexdigest(),16)%N
def nodbl(t): 
    o=[t[0]]
    for x in t[1:]:
        if x!=o[-1]: o.append(x)
    return o
# ---- plaintext token generators (all -> ints 0..82)
def g_letters(r): return [ ' abcdefghijklmnopqrstuvwxyz'.index(c) for c in low]
def g_ascii(r):
    s=re.sub(r'\s+',' ',raw); al=sorted(set(s)); 
    m={c:i%N for i,c in enumerate(sorted(al,key=lambda c:-s.count(c)))}; return [m[c] for c in s]
def g_words(r):
    ws=low.split(); rank={w:i for i,(w,_) in enumerate(Counter(ws).most_common())}
    return [rank[w]%N for w in ws]          # top-83 words own symbols, rest fold
def g_wordhash(r): return [hm(w) for w in low.split()]
def g_bigram(r): s=low.replace(' ',''); return [hm(s[i:i+2]) for i in range(0,len(s)-1,2)]
def g_trigram(r): s=low.replace(' ',''); return [hm(s[i:i+3]) for i in range(0,len(s)-2,3)]
def g_zipf(sexp):
    def g(r):
        w=[1/(i+1)**sexp for i in range(N)]; return r.choices(range(N),w,k=30000)
    return g
def g_markov(r):   # letters->pairs of consecutive letters incl space mapped
    s=low; return [hm(s[i:i+2]) for i in range(len(s)-1)]
GEN={'27-letter English':g_letters,'ASCII text (83 chars)':g_ascii,'word rank (top83, folded)':g_words,
     'word hash ->83':g_wordhash,'letter bigram hash':g_bigram,'letter trigram (syllable-ish) hash':g_trigram,
     'overlapping bigram hash':g_markov}
for s in (0.0,0.4,0.7,1.0,1.3): GEN[f'Zipf s={s}']=g_zipf(s)
def build(txt,rng):
    def chunk(n):
        i=rng.randrange(len(txt)-n); return txt[i:i+n]
    H1=chunk(24); H2=chunk(20); F=chunk(18); G0=chunk(22); G=chunk(34)
    w=[chunk(4) for _ in range(4)]
    def msg(segs,n):
        while sum(len(s) for s in segs)<n: segs.append(chunk(rng.randint(6,20)))
        return segs
    e1=msg([[60],H1,w[0],chunk(3),[1,2,3],w[1],chunk(10),chunk(10),F,chunk(10),F],L['east-1'])
    P={'east-1':e1,
     'west-1':msg([[61],H1,w[2],e1[3],[1,2,3],w[3],e1[6],chunk(10),F,chunk(12),F],L['west-1']),
     'east-2':msg([[62],H1,chunk(12),F,chunk(17),F],L['east-2']),
     'east-3':msg([[63],H2[:9],chunk(30),chunk(30),chunk(23),F],L['east-3']),
     'east-4':msg([[64],H2,chunk(25),G0,G],L['east-4']),
     'east-5':msg([[65],H2,chunk(26),G0,G],L['east-5']),
     'west-4':msg([[66],H2,chunk(50),G],L['west-4']),
     'west-2':msg([[67],H2[:5],chunk(40)],L['west-2']),
     'west-3':msg([[68],H2[:5],chunk(40)],L['west-3'])}
    PT={}
    for k,segs in P.items():
        out=[];starts=[]
        for s in segs: starts.append(len(out)); out+=list(s)
        PT[k]=(out[:L[k]],[x for x in starts if x<L[k]])
    return PT
def perm(seed):
    r=random.Random(seed); p=list(range(N)); r.shuffle(p); return p
def m7(p,starts,salt):
    out=[];st=0
    for i,x in enumerate(p):
        if i in starts: st=i
        out.append(perm(salt*1000+st)[x])
    return out
# isomorph scan (same as scan.py)
D=30
def regions(S):
    ks=list(S); final=[]
    pairs=[(k,k) for k in ks]+list(itertools.combinations(ks,2))
    res=set()
    for k1,k2 in pairs:
        s1,s2=S[k1],S[k2]
        for sh in range(-len(s2)+1,len(s1)):
            if k1==k2 and sh<=0: continue
            a0=max(0,sh); b0=max(0,-sh); n=min(len(s1)-a0,len(s2)-b0)
            if n<10: continue
            pos=[];neg=[]
            for t2 in range(n):
                x2=s1[a0+t2]; y2=s2[b0+t2]
                for t1 in range(max(0,t2-D),t2):
                    r1=s1[a0+t1]==x2; r2=s2[b0+t1]==y2
                    if r1 and r2: pos.append((t1,t2))
                    elif r1!=r2: neg.append((t1,t2))
            if len(pos)<3: continue
            for (t1,t2) in pos:
                Lo,R=t1,t2
                while Lo>0 and not any(Lo-1<=x and y<=R for x,y in neg): Lo-=1
                while R<n-1 and not any(Lo<=x and y<=R+1 for x,y in neg): R+=1
                ins=sum(1 for p in pos if Lo<=p[0] and p[1]<=R)
                same=sum(s1[a0+t]==s2[b0+t] for t in range(Lo,R+1))
                if ins>=3 and same<=(R-Lo+1)//2: res.add((k1,a0+Lo,a0+R,k2,b0+Lo,b0+R,ins))
    res=sorted(res,key=lambda r:-r[6])
    for r in res:
        if not any(f[0]==r[0] and f[3]==r[3] and f[1]-f[4]==r[1]-r[4] and f[1]<=r[1] and r[2]<=f[2] for f in final): final.append(r)
    return sum(r[6]>=5 for r in final),sum(r[6]>=3 for r in final)
def fp(S):
    ks=list(S)
    d=sum(1 for s in S.values() for a,b in zip(s,s[1:]) if a==b)
    keep=[v for i,k in enumerate(ks) for p,v in enumerate(S[k]) if not any(p<len(S[j]) and S[j][p]==v for j in ks[:i])]
    c=Counter(keep); e=len(keep)/N; x=sum((c[v]-e)**2/e for v in range(N))
    return d,chi2.sf(x,82)
if __name__=='__main__':
    names=sys.argv[1:] or list(GEN)
    for name in names:
        rows=[]
        for seed in range(3):
            rng=random.Random(seed); txt=nodbl(GEN[name](rng))
            PT=build(txt,rng); S={k:m7(*PT[k],seed+1) for k in PT}
            d,p=fp(S); a,b=regions(S); rows.append((d,p,a,b))
        avg=lambda i: sum(r[i] for r in rows)/len(rows)
        print(f'{name:36} doubles={avg(0):4.1f} flat-p={avg(1):.3f} iso>=5={avg(2):5.1f} iso>=3={avg(3):5.1f}',flush=True)

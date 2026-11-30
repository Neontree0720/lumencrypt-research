"""Self-modifying table models (RESEARCH.md §10 priority 1).
 Table chosen at phrase start (model 7: by start position). While enciphering a phrase the table is updated.
  plaintext-side update : state is a permutation of the PLAINTEXT alphabet, driven only by plaintext
                          -> c = sigma_phrase( q ), q = state-index of p  (isomorphs survive)
  cipher-side update    : swaps driven by emitted cipher symbols (isomorphs expected to die)
 Fingerprints vs real: doubles 0 | flat p~0.5 | strong isomorphs ~13 | SR ratio 1.05 | 30-window>=25 distinct 73%."""
import sys, random, re, json
sys.argv=['x']
import sim2
from sim2 import build, fp, regions, N, nodbl
txt_fi=open('corpora/fi_kalevala.txt',encoding='utf-8').read().lower()
txt_en=open('corpora/en_kalevala.txt',encoding='utf-8').read().lower()
def letters(s):
    s=re.sub(r'[^a-zäö ]+',' ',s); s=re.sub(r' +',' ',s); al=' abcdefghijklmnopqrstuvwxyzäö'
    return [al.index(c) for c in s]
def perm(seed):
    r=random.Random(seed); p=list(range(N)); r.shuffle(p); return p
# ---- per-phrase state machines; each returns q sequence (plaintext-side) given plaintext segment
def q_mtf(seg):
    lst=list(range(N)); out=[]
    for x in seg:
        i=lst.index(x); out.append(i); lst.pop(i); lst.insert(0,x)
    return out
def q_swapnext(seg,k=1):
    st=list(range(N)); pos=list(range(N)); out=[]
    for x in seg:
        out.append(pos[x]); y=st[(pos[x]+k)%N]          # swap x with the letter k slots later
        st[pos[x]],st[pos[y]]=y,x; pos[x],pos[y]=pos[y],pos[x]
    return out
def q_progress(seg,k=37):                                  # q = p + k*t (phrase-relative), k in 27..56
    return [(x+k*t)%N for t,x in enumerate(seg)]
def q_rotate_used(seg):                                    # used letter jumps to the back
    lst=list(range(N)); out=[]
    for x in seg:
        i=lst.index(x); out.append(i); lst.pop(i); lst.append(x)
    return out
PS={'plain-side MTF':q_mtf,'plain-side swap-with-next':q_swapnext,'plain-side used->back':q_rotate_used,'plain-side progressive k=37':q_progress}
def enc_plainside(qf):
    def f(p,starts,salt):
        bounds=sorted(set(starts))+[len(p)]; out=[]
        for a,b in zip(bounds,bounds[1:]):
            tab=perm(salt*1000+a); out+= [tab[q%N] for q in qf(p[a:b])]
        return out
    return f
def enc_cipherside(p,starts,salt):                         # table evolves by swapping OUTPUT symbols c and c+7
    out=[]; bounds=sorted(set(starts))+[len(p)]
    for a,b in zip(bounds,bounds[1:]):
        tab=perm(salt*1000+a); inv=[0]*N
        for i,v in enumerate(tab): inv[v]=i
        for x in p[a:b]:
            c=tab[x]; out.append(c); d=(c+7)%N; i,j=inv[c],inv[d]
            tab[i],tab[j]=d,c; inv[c],inv[d]=j,i
    return out
MODELS={**{k:enc_plainside(v) for k,v in PS.items()},'cipher-side swap c<->c+7':enc_cipherside,
        'baseline: model 7 (fixed table)':sim2.m7}
def dens(S):
    w=[s[i:i+30] for s in S.values() for i in range(len(s)-29)]; return sum(len(set(x))>=25 for x in w)/len(w)*100
from srr import srr
print(f'REAL: doubles 0, flat-p 0.52, strong-iso 13, weak-iso 31, SR 1.05, dens 73.3%')
for lang,txt in (('fi',letters(txt_fi)),('en',letters(txt_en))):
    for name,f in MODELS.items():
        rows=[]
        for seed in range(3):
            rng=random.Random(seed); PT=build(txt,rng)     # NOTE: plaintext doubles kept
            S={k:f(*PT[k],seed+1) for k in PT}
            d,p=fp(S); a,b=regions(S); rows.append((d,p,a,b,srr(S),dens(S)))
        av=lambda i:sum(r[i] for r in rows)/3
        print(f'[{lang}] {name:32} doubles={av(0):5.1f} flat-p={av(1):.2f} iso>=5={av(2):5.1f} iso>=3={av(3):6.1f} SR={av(4):.2f} dens={av(5):5.1f}%',flush=True)

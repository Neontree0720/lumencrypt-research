"""Finite-memory deck: GAK inside a WORD only.  At every space the deck resets to the phrase deck D_phrase
 (model-7 style: one random deck per phrase start).  Spaces are not output.
   c_t = D_phrase( P_l1 o ... o P_lj (0) )   (l1..lj = letters of the current word so far)
 Heals by construction at the next word boundary (e1/w1: a different 4-letter word -> 4 differing outputs).
 Same phrase at another phrase start -> other D_phrase -> isomorph; one-shifted copy (family B) -> other table.
 Variants: 'word' (reset at every space) | 'phrase' (GAK over the whole phrase, reset only at phrase start)
   | 'wordprog' (reset at every space to R_m, a fixed random deck per word index m inside the phrase:
     state carried across words is plaintext-INDEPENDENT -> heals, but same word-initial letter no longer repeats)."""
import sys, random
_a=sys.argv[:]; sys.argv=['x']
exec(open('scripts/gak.py').read().split("if __name__=='__main__':")[0])
def enc(PT,P,salt,mode):
    S={}
    for k,(p,starts) in PT.items():
        out=[p[0]%N]; st=set(starts); W=list(range(N)); Dph=None; m=0
        for i,x in enumerate(p[1:],1):
            if i in st or Dph is None:
                rr=random.Random(salt*100003+i); Dph=list(range(N)); rr.shuffle(Dph); W=list(range(N)); m=0
            if x==0:                                    # space
                if mode=='word': W=list(range(N))
                if mode=='wordprog': m+=1; W=Rm(m)
                if mode!='spaceout': continue
            Pl=P[x]; W=[W[Pl[j]] for j in range(N)]
            out.append(Dph[W[0]])
        S[k]=out
    return S
import inspect, sim2 as _s2
_src=inspect.getsource(_s2.build).replace('def build(txt,rng):','def build_ns(txt,rng,SCALE):')
_src=_src.replace('def chunk(n):','def chunk(n):\n        n=max(1,round(n*SCALE))').replace("L[k]","LL[k]").replace("L['","LL['")
LL={}; L=_s2.L
exec(_src)
def build2(txt,rng):
    """sim2.build with every chunk and message length scaled by F = tokens per non-space letter, so that
    the OUTPUT (spaces dropped) has the real message / passage lengths."""
    F=len(txt)/sum(t!=0 for t in txt)
    for k,v in L.items(): LL[k]=round(v*F)
    return build_ns(txt,rng,F)
_R={}
def Rm(m):
    if m not in _R: q=list(range(N)); random.Random(777+m).shuffle(q); _R[m]=q
    return _R[m][:]
def heal(P,txt,r,mode,T=400):
    """two texts identical except a differing block X/Y of 4 letters; fraction of next 13 OUTPUTS identical."""
    h=h13=n=0
    for _ in range(T):
        i=r.randrange(len(txt)-80); j=r.randrange(len(txt)-5)
        a=txt[i:i+10]+txt[i+10:i+14]+txt[i+14:i+40]; b=txt[i:i+10]+txt[j:j+4]+txt[i+14:i+40]
        if a==b or 0 in a[10:14] or 0 in b[10:14]: continue
        PT={'a':([0]+a,[1]),'b':([0]+b,[1])}; S=enc(PT,P,r.randrange(10**6),mode)
        x,y=S['a'],S['b']
        # outputs after the block: index of block end in output = 1 + non-space count of first 14 letters
        e=1+sum(t!=0 for t in a[:14]) if mode!='spaceout' else 15
        u,v=x[e:e+13],y[e:e+13]
        if len(u)<13: continue
        s=sum(p==q for p,q in zip(u,v)); h+=s/13; h13+=s==13; n+=1
    return h/n,h13/n
if __name__=='__main__':
    sys.argv=_a
    langs={'fi':letters('corpora/fi_kalevala.txt'),'en':letters('corpora/en_kalevala.txt')}
    print('REAL: dbl 0 | flat .52 | iso5 13 | iso3 31 | SR 1.05 | dens 73% | d2 .57 d4 2.02 d8 .93 | heal13 1 (twice)')
    for lang in ('fi','en'):
        for mode,kind,s in [m for m in (('word','random',83),('word','0 in 4-cycle',40),('phrase','random',83),('phrase','0 in 4-cycle',40),
                            ('wordprog','random',83),('wordprog','0 in 4-cycle',40)) if not sys.argv[1:] or m[0] in sys.argv[1:]]:
            rows=[]
            for seed in range(3):
                r=random.Random(100*seed+s); rng=random.Random(seed)
                PT=(build2 if mode!='phrase' else build)(langs[lang],rng); P=make_shuffles(kind,s,r)
                S=enc(PT,P,seed+1,mode); d,p=fp(S); dp=dprof(S); sr=srr(S); a,b=regions(S)
                hh,h13=heal(P,langs[lang],r,mode)
                rows.append((d,p,a,b,sr,dens(S),dp[2],dp[4],dp[8],hh,h13))
            av=lambda i:sum(x[i] for x in rows)/len(rows)
            print(f'[{lang}] {mode:6} B={kind:12} s={s:2} dbl={av(0):4.1f} flat={av(1):.2f} iso5={av(2):5.1f} iso3={av(3):5.1f} '
                  f'SR={av(4):.2f} dens={av(5):4.1f}% d2={av(6):.2f} d4={av(7):.2f} d8={av(8):.2f} heal={av(9):.2f} heal13={av(10):.2f}',flush=True)

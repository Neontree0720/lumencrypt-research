"""Progressive model variants vs real, incl. the distance profile (real: zero ONLY at d=1)."""
import sys, random, json
sys.argv=['x']
exec(open('scripts/selfmod.py').read().split("MODELS=")[0])
def enc_prog(kmode):
    def f(p,starts,salt):
        bounds=sorted(set(starts))+[len(p)]; out=[]; r=random.Random(salt*7919)
        for a,b in zip(bounds,bounds[1:]):
            tab=perm(salt*1000+a)
            k=37 if kmode=='fixed' else r.randrange(29,55)
            out+=[tab[(x+k*t)%N] for t,x in enumerate(p[a:b])]
        return out
    return f
def distprofile(S,D=20):
    z=[]
    for d in range(1,D+1):
        c=sum(1 for s in S.values() for i in range(len(s)-d) if s[i]==s[i+d]); z.append(c)
    return z
def dens(S):
    w=[s[i:i+30] for s in S.values() for i in range(len(s)-29)]; return sum(len(set(x))>=25 for x in w)/len(w)*100
from srr import srr
real=json.load(open('data/seq.json'))
print('REAL zero-distances (d<=20):',[d+1 for d,c in enumerate(distprofile(real)) if c==0])
for lang,txt in (('fi',letters(txt_fi)),('en',letters(txt_en))):
    for km in ('fixed','random per phrase'):
        rows=[];zeros=[]
        for seed in range(5):
            rng=random.Random(seed); PT=build(txt,rng); S={k:enc_prog(km)(*PT[k],seed+1) for k in PT}
            d,p=fp(S); a,b=regions(S); rows.append((d,p,a,b,srr(S),dens(S)))
            zeros.append([i+1 for i,c in enumerate(distprofile(S)) if c==0])
        av=lambda i:sum(r[i] for r in rows)/len(rows)
        print(f'[{lang}] k {km:18} doubles={av(0):4.1f} flat-p={av(1):.2f} iso>=5={av(2):5.1f} iso>=3={av(3):5.1f} SR={av(4):.2f} dens={av(5):5.1f}%  zero-distances per run={zeros}',flush=True)

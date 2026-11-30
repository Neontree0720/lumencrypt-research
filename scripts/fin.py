import random, sys, json
sys.argv=['x']
import sim2
from sim2 import *
from wordfreq import top_n_list, word_frequency
def corpus(lang,n=40000,seed=0):
    ws=top_n_list(lang,5000); f=[word_frequency(w,lang) for w in ws]
    r=random.Random(seed); return r.choices(ws,f,k=n)
res={}
for lang in ('fi','en'):
    words=corpus(lang); text=' '.join(words)
    al=sorted(set(text)); m={c:i for i,c in enumerate(al)}
    letters=[m[c] for c in text]
    dbl=sum(a==b for a,b in zip(text,text[1:]) if a!=' ')/len(text)*1000
    # syllable-ish: split each word into CV chunks via vowels
    import re
    V='aeiouyäöå'
    syl=[]
    for w in words:
        syl+= re.findall(r'[^'+V+r']*['+V+r']+(?:[^'+V+r']*$)?',w) or [w]
    srank={s:i for i,(s,_) in enumerate(__import__('collections').Counter(syl).most_common())}
    wrank={w:i for i,(w,_) in enumerate(__import__('collections').Counter(words).most_common())}
    print(f'[{lang}] letter alphabet={len(al)}, doubled letters per 1000 chars = {dbl:.1f}')
    for name,toks in [('letters',letters),('syllables (top83 rank, folded)',[srank[s]%N for s in syl]),('words (top83 rank, folded)',[wrank[w]%N for w in words])]:
        rawd=sum(a==b for a,b in zip(toks,toks[1:]))/len(toks)*1000
        sim2.GEN[f'{lang} {name}']=(lambda t: (lambda r: t))(toks)
        res[f'{lang} {name}']=rawd
json.dump(res,open('out/rawdbl.json','w'))
from srr import srr
for name,rawd in res.items():
    rows=[]
    for seed in range(3):
        rng=random.Random(seed); toks=sim2.GEN[name](rng)
        PT=build(nodbl(toks),rng); S={k:m7(*PT[k],seed+1) for k in PT}
        d,p=fp(S); a,b=regions(S)
        # doubles if plaintext doubles are NOT removed
        PT2=build(toks,random.Random(seed)); S2={k:m7(*PT2[k],seed+1) for k in PT2}
        d2=sum(1 for s in S2.values() for x,y in zip(s,s[1:]) if x==y)
        rows.append((d2,p,a,b,srr(S)))
    av=lambda i:sum(r[i] for r in rows)/3
    print(f'{name:34} plain-doubles/1000={rawd:5.1f} cipher-doubles={av(0):5.1f} flat-p={av(1):.3f} iso>=5={av(2):5.1f} iso>=3={av(3):6.1f} SR-ratio={av(4):.2f}',flush=True)

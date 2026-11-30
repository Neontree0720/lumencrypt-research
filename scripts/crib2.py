import json
from collections import Counter
from syl import fi_syl, en_syl, words
P={k:tuple(v) for k,v in json.load(open('data/patterns.json')).items()}
C={k:open(f'corpora/{k}.txt',encoding='utf-8').read() for k in ['fi_kalevala','en_kalevala','en_noita']}
def search(t,pt):
    n=len(pt); eq=[(i,j) for i in range(n) for j in range(i+1,n) if pt[i]==pt[j]]
    ex=[];eo=0
    for s in range(len(t)-n+1):
        w=t[s:s+n]
        if all(w[i]==w[j] for i,j in eq):
            eo+=1
            if len(set(w))==max(pt)+1: ex.append(s)
    return ex,eo
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
for cn,txt in C.items():
    f=fi_syl if cn.startswith('fi') else en_syl
    ws=words(txt)
    nosp=[s for w in ws for s in f(w)]
    sp=[]
    for w in ws: sp+=f(w)+['_']
    c=Counter(nosp); top=sum(v for _,v in c.most_common(83))/len(nosp)
    print(f'\n[{cn}] syllable tokens={len(nosp)}, distinct={len(c)}, top-83 cover {top*100:.1f}% of text')
    for tn,t in (('syllables',nosp),('syllables+wordbreak',sp)):
        for pn,pt in P.items():
            ex,eo=search(t,pt)
            print(f'  {tn:20} {pn:8} eq-only={eo:5} exact={len(ex)}')
            if pn!='PA_core':
                for s in ex[:5]: print('   HIT:',' '.join(t[s:s+len(pt)]))
        # how typical is real repeat density at syllable level
        for n,need in ((23,18),(30,25)):
            tot=len(t)-n+1; k=sum(1 for s in range(0,tot,5) if len(set(t[s:s+n]))==need)
            print(f'  {tn:20} share of {n}-windows with exactly {need} distinct: {k/(tot/5)*100:.1f}%')

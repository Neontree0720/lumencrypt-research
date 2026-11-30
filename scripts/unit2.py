import json, re
from collections import Counter
P={k:tuple(v) for k,v in json.load(open('data/patterns.json')).items()}
C={k:open(f'corpora/{k}.txt',encoding='utf-8').read() for k in ['fi_kalevala','en_kalevala','en_noita']}
def letters(s,space):
    s=re.sub(r'[^a-zäöåéü ]+',' ',s.lower()); s=re.sub(r'\s+',' ',s)
    return s if space else s.replace(' ','')
def search(t,pt):
    n=len(pt); eq=[(i,j) for i in range(n) for j in range(i+1,n) if pt[i]==pt[j]]
    ex=[]
    for s in range(len(t)-n+1):
        w=t[s:s+n]
        if all(w[i]==w[j] for i,j in eq) and len(set(w))==max(pt)+1: ex.append(s)
    return ex
def stats(t):
    dbl=sum(a==b for a,b in zip(t,t[1:]))/len(t)*1036
    n=30;tot=len(t)-n+1; dens=sum(1 for s in range(0,tot,7) if len(set(t[s:s+n]))>=25)/(tot/7)*100
    c=Counter(t); N=len(t); ioc=sum(v*(v-1) for v in c.values())/(N*(N-1))*83
    return len(c),dbl,dens,ioc
print('REAL: inventory 83, doubles 0 per 1036, 30-windows with >=25 distinct = see below, IoC(x83) 1.07')
import json as j; S=j.load(open('data/seq.json')); allv=[v for s in S.values() for v in s]
n=30; w=[s[i:i+n] for s in S.values() for i in range(len(s)-n+1)]
print('REAL 30-window >=25 distinct: %.1f%%'%(sum(len(set(x))>=25 for x in w)/len(w)*100))
for cn,txt in C.items():
    for sp in (False,True):
        L=letters(txt,sp); al=sorted(set(L)); idx={ch:i for i,ch in enumerate(al)}; A=len(al)
        units={'letter':list(L),
               'overlap bigram':[L[i-1:i+1] for i in range(1,len(L))],
               'overlap trigram':[L[i-2:i+1] for i in range(2,len(L))],
               'diff mod A':[(idx[L[i]]-idx[L[i-1]])%A for i in range(1,len(L))],
               'sum mod A':[(idx[L[i]]+idx[L[i-1]])%A for i in range(1,len(L))]}
        for un,t in units.items():
            inv,dbl,dens,ioc=stats(t)
            hits={pn:len(search(t,pt)) for pn,pt in P.items() if pn!='PA_core'} if un.startswith('overlap') else {}
            print(f'{cn:11} {"space" if sp else "nospace":7} {un:15} inventory={inv:5} doubles/1036={dbl:6.1f} dens>=25/30={dens:5.1f}% IoCx83={ioc:6.2f} {hits if hits else ""}',flush=True)

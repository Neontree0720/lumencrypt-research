import json, re
P={k:tuple(v) for k,v in json.load(open('data/patterns.json')).items()}
C={k:open(f'corpora/{k}.txt',encoding='utf-8').read() for k in ['fi_kalevala','en_kalevala','en_noita','en_license']}
V='aeiouyäöå'
def letters(s,space=True):
    s=s.lower(); s=re.sub(r'[^a-zäöåéü ]+',' ',s); s=re.sub(r'\s+',' ',s)
    return list(s if space else s.replace(' ',''))
def collapse(t): 
    o=[t[0]]
    for x in t[1:]:
        if x!=o[-1]: o.append(x)
    return o
def longtok(t):
    o=[]
    for x in t:
        if o and o[-1]==x and x!=' ': o[-1]=x+x
        else: o.append(x)
    return o
def words(s): return re.findall(r"[a-zäöåéü']+",s.lower())
def syll(s):
    o=[]
    for w in words(s): o+= re.findall(r'[^'+V+r']*['+V+r']+(?:[^'+V+r']*$)?',w) or [w]
    return o
def ascii_raw(s): return list(re.sub(r'\s+',' ',s))
TOK={'letters+space':lambda s:letters(s),'letters nospace':lambda s:letters(s,False),
     'letters+space, doubles collapsed':lambda s:collapse(letters(s)),'letters nospace, doubles collapsed':lambda s:collapse(letters(s,False)),
     'letters+space, long=1 token':lambda s:longtok(letters(s)),'letters nospace, long=1 token':lambda s:longtok(letters(s,False)),
     'raw chars (case+punct)':ascii_raw,'syllables':syll,'words':words}
def search(t,pt):
    n=len(pt); eq=[(i,j) for i in range(n) for j in range(i+1,n) if pt[i]==pt[j]]
    exact=[];eqonly=0
    for s in range(len(t)-n+1):
        w=t[s:s+n]
        if all(w[i]==w[j] for i,j in eq):
            eqonly+=1
            if len(set(w))==max(pt)+1: exact.append(s)
    return exact,eqonly
res=[]
for cn,txt in C.items():
    for tn,f in TOK.items():
        t=f(txt)
        for pn,pt in P.items():
            ex,eo=search(t,pt)
            res.append((cn,tn,pn,len(t),eo,len(ex)))
            if ex:
                for s in ex[:5]:
                    print('HIT',cn,'|',tn,'|',pn,'@',s,':', repr(''.join(x if len(x)<=2 else '['+x+']' for x in t[s:s+len(pt)]) if tn not in('words','syllables') else ' '.join(t[s:s+len(pt)])))
json.dump(res,open('out/crib_res.json','w'))
print()
print(f'{"corpus":12} {"tokenization":36} {"pattern":8} {"tokens":>8} {"eq-only":>8} {"exact":>5}')
for r in res: print(f'{r[0]:12} {r[1]:36} {r[2]:8} {r[3]:8} {r[4]:8} {r[5]:5}')

import json
T=json.load(open('data/tri.json'))
def val(tr,kind):
    a,b,c=(tr[0],tr[1],tr[2]) if kind=='D' else (tr[1],tr[0],tr[2]); return 25*a+5*b+c
def rowpairs(v):
    # 26 triangles per row pair (last pair shorter)
    out=[];i=0
    M=json.load(open('data/eyes.json'))
    return None
M=json.load(open('data/eyes.json'))
variants={}
def build(fn):
    out={}
    for k,v in T.items():
        vals=[val(tr,kd) for tr,kd in v]
        # split into row pairs using eye counts
        rows=M[k]; sizes=[]
        for i in range(0,len(rows),2):
            n=len(rows[i]['v'])+len(rows[i+1]['v']); sizes.append(n//3)
        chunks=[];p=0
        for s in sizes: chunks.append(vals[p:p+s]); p+=s
        assert p==len(vals)
        out[k]=fn(chunks)
    return out
variants['standard']=build(lambda ch:sum(ch,[]))
variants['swap D/U within each group']=build(lambda ch:sum([sum([c[i:i+2][::-1] for i in range(0,len(c),2)],[]) for c in ch],[]))
variants['all D then all U per rowpair']=build(lambda ch:sum([c[0::2]+c[1::2] for c in ch],[]))
variants['right-to-left per rowpair']=build(lambda ch:sum([c[::-1] for c in ch],[]))
variants['rowpairs reversed order']=build(lambda ch:sum(ch[::-1],[]))
variants['boustrophedon rowpairs']=build(lambda ch:sum([c if i%2==0 else c[::-1] for i,c in enumerate(ch)],[]))
for name,S in variants.items():
    json.dump(S,open('out/var_'+name.split()[0]+'.json','w'))
    d=sum(1 for s in S.values() for a,b in zip(s,s[1:]) if a==b)
    print(f'{name:32} doubles={d}')
json.dump({n:'out/var_'+n.split()[0]+'.json' for n in variants},open('data/variants.json','w'))

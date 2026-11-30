import random, sys
sys.argv=['x']
exec(open('crib.py').read().split('res=[]')[0])
# positive control: pick random windows from a corpus that have the same "shape" as PA_long (23 tokens, 5 equal pairs, all else distinct) under the long=1-token nospace fi tokenization
t=TOK['letters nospace, doubles collapsed'](C['fi_kalevala'])
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
n=23; found=0; tries=0
r=random.Random(3)
for _ in range(20):
    s=r.randrange(len(t)-n); pt=pat(t[s:s+n])
    ex,eo=search(t,pt); tries+=1
    found+= s in ex
    print(f'window@{s} distinct={max(pt)+1} -> recovered={s in ex}, exact hits={len(ex)}')

import json
S=json.load(open('data/seq.json'))
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
# anchor family: align on west-1@32 window; find all windows isomorphic to longest common core
core=S['west-1'][32:32+16]
cp=pat(core)
fam=[(k,i) for k in S for i in range(len(S[k])-16+1) if pat(S[k][i:i+16])==cp]
print('family occurrences (len16):',fam)
print('core pattern',cp)
for k,i in fam: print(f'{k:7}@{i:3}',' '.join(f'{v:2}' for v in S[k][i:i+16]))
# mapping tables between each pair: same offset comparison
import itertools
maps={}
for (k1,i1),(k2,i2) in itertools.permutations(fam,2):
    maps[(k1,i1,k2,i2)]=dict(zip(S[k1][i1:i1+16],S[k2][i2:i2+16]))
# any two pair-mappings that agree on overlapping domain?
print('\npairs of mappings sharing >=3 identical x->y assignments:')
keys=list(maps)
for a,b in itertools.combinations(keys,2):
    if a[:2]==b[:2] or True:
        ma,mb=maps[a],maps[b]
        agree=[x for x in ma if x in mb and ma[x]==mb[x]]
        if len(agree)>=3 and not (a[0:2]==b[0:2] and a[2:]==b[2:]):
            if a[0:2]!=b[0:2] and a[2:]!=b[2:]:
                print(a,b,agree)

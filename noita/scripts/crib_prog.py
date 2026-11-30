"""Crib search under the progressive model:  c_t = sigma_phrase( f(p_t) + k*t  mod 83 ),
   f = a natural letter numbering, k = per-phrase step (unknown, solved per window), sigma unknown.
   Cipher equality pattern must equal pattern of q_t = f(p_t)+k*t.  For each window, k is forced by the
   first equal pair (83 prime -> unique), then all other equalities AND all inequalities are verified."""
import json, re, sys
P={k:tuple(v) for k,v in json.load(open('data/patterns.json')).items()}
CORP=sys.argv[1] if len(sys.argv)>1 else 'corpora'
C={k:open(f'{CORP}/{k}.txt',encoding='utf-8').read() for k in ['fi_kalevala','en_kalevala','en_noita','en_license']}
INV={d:pow(d,-1,83) for d in range(1,83)}
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
def numberings(txt):
    low=re.sub(r'\s+',' ',txt.lower())
    fi_al=' abcdefghijklmnopqrstuvwxyzåäö'
    L=re.sub(r'[^a-zåäö ]+',' ',low); L=re.sub(r' +',' ',L)
    yield 'alphabet, space=0', [fi_al.index(c) for c in L]
    yield 'alphabet, space=last', [(fi_al.index(c)-1)%len(fi_al) for c in L]
    ns=L.replace(' ','')
    yield 'alphabet, no space', [fi_al.index(c)-1 for c in ns]
    for name,al in (('a-z0-9 (36)','abcdefghijklmnopqrstuvwxyz0123456789'),('0-9a-z (36)','0123456789abcdefghijklmnopqrstuvwxyz'),
                    ('space+a-z+0-9 (37)',' abcdefghijklmnopqrstuvwxyz0123456789'),('a-z+space+.,!?\'- (33)','abcdefghijklmnopqrstuvwxyz .,!?\'-')):
        T=''.join(c for c in low if c in al)
        yield name,[al.index(c) for c in T]
    raw=re.sub(r'\s+',' ',txt)
    yield 'ASCII/Unicode code (raw text)', [ord(c) for c in raw]
    yield 'ASCII code - 32 (raw text)', [ord(c)-32 for c in raw]
def search(nums,pt):
    n=len(pt); eq=[(i,j) for i in range(n) for j in range(i+1,n) if pt[i]==pt[j]]
    i0,j0=eq[0]; hits=[]
    for s in range(len(nums)-n+1):
        w=nums[s:s+n]
        k=(-(w[j0]-w[i0])*INV[j0-i0])%83
        if k==0: continue
        q=[(w[t]+k*t)%83 for t in range(n)]
        if pat(q)==pt: hits.append((s,k))
    return hits
if __name__=='__main__':
    for cn,txt in C.items():
        for nn,nums in numberings(txt):
            out=[]
            for pn in ('PA_long','PB','PA_core'):
                h=search(nums,P[pn]); out.append(f'{pn}={len(h)}')
                if h and pn!='PA_core':
                    for s,k in h[:3]: print(f'   HIT {cn} | {nn} | {pn} @ {s} k={k}')
            print(f'{cn:12} {nn:30} '+'  '.join(out),flush=True)

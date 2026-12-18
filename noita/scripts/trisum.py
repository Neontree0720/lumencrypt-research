"""§37: Toboter's observation (progress document) that sums of adjacent trigram values repeat at the same position of
 different messages much less often than expected at random.

 For two messages a, b and a position t, the pair (a[t], a[t+1]) vs (b[t], b[t+1]) is counted only when BOTH symbols
 differ (a[t] != b[t] and a[t+1] != b[t+1]); otherwise equal sums are forced (shared text) or impossible (one symbol
 equal), which would make the same-position count depend on how many agreements there are (§32-§35).
 Statistics at alignment offset o (b shifted by o; o = 0 is the same position):
   sum   : a[t]+a[t+1] == b[t+o]+b[t+o+1] (integer sums, Toboter's statistic)
   sum83 : the two sums differ by exactly 83 (the part of the mod-83 sum test that is not an integer equality)
   diff  : a[t+1]-a[t] == b[t+o+1]-b[t+o] (mod 83)
 Nulls
   offsets : the same count at every offset 2 <= |o| <= 60 (keeps each message's own structure); rank of o = 0
   poisson : Poisson with the mean rate of the offsets
   models  : decaycurve generators (real tree, Finnish plaintext) at o = 0; symbols are arbitrary labels there, so a
             deficit at o = 0 can come only from the selection, not from arithmetic
 Also by region (t <= 45 / t > 45) and without the resync pairs.  Output out/trisum.txt.
 First numeric argument = keys per model (default 300)."""
import sys, json, random, zlib
import numpy as np
from scipy.stats import poisson
_keep=sys.argv[:]
K=int(next((x for x in _keep[1:] if x.isdigit()),'300'))
d=json.load(open('data/seq.json')); M=list(d)
SK=({'east-1','west-1'},{'east-4','east-5'})
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
KINDS=('sum','sum83','diff')
OFFS=[o for o in range(-60,61) if abs(o)>=2]

def count(seqs,off,skip=False,region=None):
    """per kind: (coincidences, trials) at offset off over ordered pairs (unordered at off = 0)"""
    k={x:0 for x in KINDS}; n=0
    for i in range(9):
        for j in range(9):
            if i==j or (off==0 and j<i): continue
            if skip and {M[i],M[j]} in SK: continue
            a,b=seqs[M[i]],seqs[M[j]]
            for t in range(len(a)-1):
                u=t+off
                if u<0 or u+1>=len(b): continue
                if region=='early' and t>45: continue
                if region=='late' and t<=45: continue
                if a[t]==b[u] or a[t+1]==b[u+1]: continue
                n+=1; sa=a[t]+a[t+1]; sb=b[u]+b[u+1]
                k['sum']+= sa==sb; k['sum83']+= abs(sa-sb)==83
                k['diff']+= (a[t+1]-a[t]-b[u+1]+b[u])%83==0
    return k,n

def report(tag,skip=False,region=None):
    k0,n0=count(d,0,skip,region); R=[c for c in (count(d,o,skip,region) for o in OFFS) if c[1]>=200]   # offsets with enough trials
    row=[]
    for x in KINDS:
        r=np.array([kk[x]/nn for kk,nn in R]); lam=r.mean()*n0
        row.append(f'{x}: {k0[x]}/{n0} = {1000*k0[x]/n0:.2f}/1000, offsets {1000*r.mean():.2f}+-{1000*r.std():.2f} '
                   f'(rank P(off<=real) {np.mean(r<=k0[x]/n0):.3f}), Poisson P(<=) {poisson.cdf(k0[x],lam):.4f}, P(>=) {poisson.sf(k0[x]-1,lam):.3f}')
    Pr(f'{tag}\n   '+'\n   '.join(row))

if __name__=='__main__':
    Pr('pairs counted only where both symbols differ; offsets 2<=|o|<=60 as the null')
    report('real, all pairs, all positions')
    report('real, without E1/W1 and E4/E5',skip=True)
    report('real, positions t <= 45',region='early')
    report('real, positions t > 45',region='late')
    # where the same-position integer-sum coincidences are
    ev=[]
    for i in range(9):
        for j in range(i+1,9):
            a,b=d[M[i]],d[M[j]]
            for t in range(min(len(a),len(b))-1):
                if a[t]!=b[t] and a[t+1]!=b[t+1] and a[t]+a[t+1]==b[t]+b[t+1]: ev.append(f'{t}:{M[i]}/{M[j]}')
    Pr('   same-position integer-sum coincidences: '+' '.join(ev))
    # model generators at o = 0
    sys.argv=['x']+[str(K)]
    import decaycurve as dc
    sys.argv=_keep
    Pr(f'\nmodels at o = 0 ({K} keys each, real tree, Finnish plaintext); real sum rate {1000*count(d,0)[0]["sum"]/count(d,0)[1]:.2f}/1000')
    rs=count(d,0)
    for name,s in [('random',None),('deck s=1',1),('deck s=2',2),('progL L=20',20),('wordprog',None)]:
        r=random.Random(zlib.crc32(name.encode())); V={x:[] for x in KINDS}
        for _ in range(K):
            P=dc.plaintexts(r)
            sym=(dc.enc_random(P,r) if name=='random' else dc.enc_deck(P,dc.keygen('outside',s,r)) if name.startswith('deck')
                 else dc.enc_progL(P,r,s) if name.startswith('progL') else dc.enc_word(P,r))
            kk,nn=count(sym,0)
            for x in KINDS: V[x].append(kk[x]/nn)
        Pr(f'  {name:10} '+'  '.join(f'{x}: mean {1000*np.mean(V[x]):.2f}, P(<=real) {np.mean(np.array(V[x])<=rs[0][x]/rs[1]+1e-12):.3f}' for x in KINDS))
    open('out/trisum.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

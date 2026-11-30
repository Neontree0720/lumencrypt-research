"""Can the step k be detected from distance depletion? Validate on simulated fixed-k data, then apply to real."""
import sys, random, json
sys.argv=['x']
exec(open('scripts/prog_sim.py').read().split("def distprofile")[0])
def signed(x): x%=83; return x-83 if x>41 else x
def prof(S,D=25):
    return [sum(1 for s in S.values() for i in range(len(s)-d) if s[i]==s[i+d]) for d in range(D+1)]
def expected(S,D=25,T=60):
    r=random.Random(0); e=[0]*(D+1)
    for _ in range(T):
        sh={k:r.sample(v,len(v)) for k,v in S.items()}; p=prof(sh,D); e=[a+b/T for a,b in zip(e,p)]
    return e
def score(S,A=29,D=25):
    o=prof(S,D); e=expected(S,D); res=[]
    for k in range(1,42):
        forb=[d for d in range(2,D+1) if abs(signed(-k*d))>A-1]     # exclude d=1 (shared by many k)
        if not forb: continue
        allow=[d for d in range(2,D+1) if d not in forb]
        rf=sum(o[d] for d in forb)/max(sum(e[d] for d in forb),1e-9); ra=sum(o[d] for d in allow)/max(sum(e[d] for d in allow),1e-9)
        res.append((rf/ra,k))
    return sorted(res)
txt=letters(txt_fi)
for seed in range(4):
    rng=random.Random(seed); PT=build(txt,rng); S={k:enc_prog('fixed')(*PT[k],seed+1) for k in PT}
    sc=score(S); rank=[k for _,k in sc].index(37)+1
    print(f'sim fixed k=37 seed{seed}: best k={sc[0][1]} (ratio {sc[0][0]:.2f}), true k rank={rank}/41, true ratio={dict((k,r) for r,k in sc)[37]:.2f}')
real=json.load(open('data/seq.json'))
sc=score(real); print('REAL: top-5 k by depletion:',[(k,round(r,2)) for r,k in sc[:5]])
r0=random.Random(5); nb=[]
for t in range(20):
    sh={k:r0.sample(v,len(v)) for k,v in real.items()}
    nb.append(score(sh)[0][0])
nb.sort(); print('NULL (shuffled real, 20x) best ratio: min %.2f median %.2f max %.2f'%(nb[0],nb[10],nb[-1]))

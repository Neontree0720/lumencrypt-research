"""Positive control for kfeas: simulated progressive-model data (Finnish letters, A=29, k=37).
   Then real data with tighter spans (core windows), to rule out phrase-boundary contamination."""
import sys, random, re, json
sys.argv=['x']
exec(open('scripts/kfeas.py').read().split("T=table(SPANS)")[0])
txt=open('corpora/fi_kalevala.txt',encoding='utf-8').read().lower()
txt=re.sub(r'[^a-zäö ]+',' ',txt); txt=re.sub(r' +',' ',txt); al=' abcdefghijklmnopqrstuvwxyzäö'
nums=[al.index(c) for c in txt]   # A=29
r=random.Random(4); ok=0
for t in range(20):
    # one phrase of length 28, enciphered with fixed k=37 under a random table
    s=r.randrange(len(nums)-30); ph=nums[s:s+28]; tab=list(range(83)); r.shuffle(tab)
    c=[tab[(x+37*u)%83] for u,x in enumerate(ph)]
    ok+= feasible(c,37,29)
print('positive control: true k=37 feasible in',ok,'/ 20 simulated phrases (A=29)')
CORE={'PA_core e2@37 u0..15':('east-2',37,52),'PA_long e2@37 u2..24':('east-2',39,61),
      'PB e4@68 u0..29':('east-4',68,97),'B0 e4@46..67':('east-4',46,67),
      'PA_core e1@32 u0..15':('east-1',32,47),'PA_core e3@93 u0..15':('east-3',93,108)}
for A in (26,27,29,30,32,35):
    ks=[k for k in range(1,83) if abs(signed(-k))>A-1]
    per={n:{k for k in ks if feasible(S[m][a:b+1],k,A)} for n,(m,a,b) in CORE.items()}
    inter=set.intersection(*per.values())
    print(f'A={A}: '+' | '.join(f'{n.split()[0]}:{sorted(x for x in v if x<=41)}' for n,v in per.items())+f'  -> common {sorted(x for x in inter if x<=41)}')

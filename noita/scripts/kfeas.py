"""Falsification test of the progressive model c = sigma_phrase(f(p) + k*u) with FIXED k, letters f in [0,A-1].
 Inside one phrase occurrence: c_i == c_j  <=>  f(p_j) - f(p_i) == -k*(j-i)  (mod 83).
 For A <= 41 the mod is irrelevant: the difference must equal s = signed(-k*d) and |s| <= A-1.
 Equal pairs -> exact difference constraints (union-find with offsets, cycle consistency, span <= A-1).
 Unequal pairs inside one component must NOT have offset difference == s.
 Also 'no doubles anywhere' requires |signed(-k)| > A-1.
 A k must work for ALL families simultaneously (same k)."""
import json, random
S=json.load(open('data/seq.json'))
def signed(x): x%=83; return x-83 if x>41 else x
SPANS={  # independent phrase windows with internal repeats (one representative occurrence per family)
 'A  (east-2@37 u-3..31 region w/ west-1@29 alignment)': ('east-2',34,61),
 'A2 (east-2@37 vs east-2@72 clean u2..31)':           ('east-2',39,68),
 'B  (east-4@68..97)':                                   ('east-4',68,97),
 'B0 (east-4@46..67)':                                   ('east-4',46,67),
}
def feasible(seq,k,A):
    n=len(seq); par=list(range(n)); off=[0]*n      # p_i = p_root + off_i
    def find(i):
        if par[i]==i: return i
        r=find(par[i]); off[i]+=off[par[i]]; par[i]=r; return r
    for i in range(n):
        for j in range(i+1,n):
            if seq[i]==seq[j]:
                s=signed(-k*(j-i))
                if abs(s)>A-1: return False
                ri,rj=find(i),find(j)
                if ri==rj:
                    if off[j]-off[i]!=s: return False
                else:   # attach rj under ri so that p_j = p_i + s
                    par[rj]=ri; off[rj]=off[i]+s-off[j]
    comps={}
    for i in range(n): r=find(i); comps.setdefault(r,[]).append(off[i])
    if any(max(v)-min(v)>A-1 for v in comps.values()): return False
    for i in range(n):
        for j in range(i+1,n):
            if seq[i]!=seq[j] and find(i)==find(j) and off[j]-off[i]==signed(-k*(j-i)): return False
    return True
def table(spans):
    out={}
    for A in range(20,42):
        ks=[k for k in range(1,83) if abs(signed(-k))>A-1]                 # no doubles
        per={name:{k for k in ks if feasible(S[m][a:b+1],k,A)} for name,(m,a,b) in spans.items()}
        out[A]=(per,set.intersection(*per.values()))
    return out
T=table(SPANS)
for A,(per,inter) in T.items():
    if A in (22,26,27,29,30,33,36,41) or inter:
        print(f'A={A:2}: '+' | '.join(f'{n.split()[0]}:{len(v)}' for n,v in per.items())+f'  -> common k ({len(inter)}): {sorted(k for k in inter if k<=41)} (k and 83-k equivalent)')

# ---- null: shuffle each span's symbols (no adjacent equals), how often is there a common k?
if __name__=='__main__':
    r=random.Random(3); NT=150; hit={A:0 for A in range(20,42)}
    for t in range(NT):
        sp={}
        for name,(m,a,b) in SPANS.items():
            seq=S[m][a:b+1][:]
            while True:
                r.shuffle(seq)
                if all(x!=y for x,y in zip(seq,seq[1:])): break
            sp[name]=seq
        for A in range(20,42):
            ks=[k for k in range(1,83) if abs(signed(-k))>A-1]
            inter=set(ks)
            for seq in sp.values():
                inter&={k for k in inter if feasible(seq,k,A)}
                if not inter: break
            hit[A]+=bool(inter)
    print('\nNULL P(common k exists) by A:', {A:round(hit[A]/NT,2) for A in range(20,42) if A%2==0 or A in(29,35,37)})

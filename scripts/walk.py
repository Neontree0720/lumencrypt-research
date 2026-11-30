import json, random, re
from ortools.sat.python import cp_model
S=json.load(open('data/seq.json'))
def feasible(seq,k,t=20):
    m=cp_model.CpModel(); syms=sorted(set(seq))
    T={s:m.NewIntVar(0,k-1,f't{s}') for s in syms}; H={s:m.NewIntVar(0,k-1,f'h{s}') for s in syms}
    code={s:m.NewIntVar(0,k*k-1,f'c{s}') for s in syms}
    for s in syms: m.Add(code[s]==T[s]*k+H[s])
    m.AddAllDifferent(list(code.values()))
    for a,b in zip(seq,seq[1:]): m.Add(H[a]==T[b])
    sv=cp_model.CpSolver(); sv.parameters.max_time_in_seconds=t; sv.parameters.num_workers=8
    r=sv.Solve(m)
    return {cp_model.OPTIMAL:True,cp_model.FEASIBLE:True,cp_model.INFEASIBLE:False}.get(r,None)
def mink(seq,lo=None,hi=40):
    d=len(set(seq)); k=max(2,int(d**0.5)) if lo is None else lo
    while k<=hi:
        f=feasible(seq,k)
        if f: return k
        if f is None: return f'>={k}?(timeout)'
        k+=1
    return f'>{hi}'
if __name__=='__main__':
    tests={'PA_long span (e2@37+2..24)':S['east-2'][39:62],'PB span (e4@68..97)':S['east-4'][68:98]}
    for name,seq in tests.items(): print(f'{name:34} len={len(seq)} distinct={len(set(seq))} min letters k = {mink(seq)}',flush=True)
    for k_,s in S.items():
        print(f'{k_:8} whole message len={len(s)} distinct={len(set(s))} min k (single table) = {mink(s)}',flush=True)

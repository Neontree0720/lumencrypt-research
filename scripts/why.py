import json
S=json.load(open('data/seq.json'))
def forced(seq):
    # union-find on slots T_s / H_s
    par={}
    def f(x):
        par.setdefault(x,x)
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    def u(a,b): par[f(a)]=f(b)
    for a,b in zip(seq,seq[1:]): u(('H',a),('T',b))
    syms=sorted(set(seq)); bad=[]
    for i,s in enumerate(syms):
        for t in syms[i+1:]:
            if f(('T',s))==f(('T',t)) and f(('H',s))==f(('H',t)): bad.append((s,t))
    return bad
seq=S['east-2'][39:62]
print('PA_long seq:',seq)
print('forced-identical distinct symbol pairs:',forced(seq))
for i in range(len(seq)-1): print(i,seq[i],'->',seq[i+1])

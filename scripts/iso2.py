import json
from collections import defaultdict
S=json.load(open('data/seq.json')); ks=list(S)
def pat(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
def nrep(w): return len(w)-len(set(w))
L=8
idx=defaultdict(list)
for k in ks:
    for i in range(len(S[k])-L+1):
        w=S[k][i:i+L]
        if nrep(w)>=2: idx[pat(w)].append((k,i))
seeds=set()
for v in idx.values():
    for a in range(len(v)):
        for b in range(a+1,len(v)):
            (k1,i1),(k2,i2)=v[a],v[b]
            if S[k1][i1:i1+L]!=S[k2][i2:i2+L]: seeds.add((k1,i1,k2,i2))
def ext(k1,i1,k2,i2):
    s1,s2=S[k1],S[k2]; a,b,n=i1,i2,L
    while a>0 and b>0 and pat(s1[a-1:a+n])==pat(s2[b-1:b+n]): a-=1;b-=1;n+=1
    while a+n<len(s1) and b+n<len(s2) and pat(s1[a:a+n+1])==pat(s2[b:b+n+1]): n+=1
    # trim ends that carry no repeat information
    w1=s1[a:a+n]
    return (k1,a,k2,b,n,nrep(w1))
E=sorted({ext(*s) for s in seeds},key=lambda x:(-x[5],-x[4]))
# keep pairs where content differs in most positions (true isomorphs, not shared text)
out=[]
for k1,a,k2,b,n,r in E:
    same=sum(x==y for x,y in zip(S[k1][a:a+n],S[k2][b:b+n]))
    out.append((k1,a,k2,b,n,r,same))
for o in out: print(o)
json.dump(out,open('data/isopairs.json','w'))

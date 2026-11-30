import json, itertools
import sys
S=json.load(open(sys.argv[1])); ks=list(S)
D=30
def diag(s1,s2,a0,b0,n):
    # for each aligned offset t, list repeat-events (t1<t2, t2-t1<=D): +1 if both repeat, -1 if exactly one repeats
    ev=[]
    for t2 in range(n):
        for t1 in range(max(0,t2-D),t2):
            r1=s1[a0+t1]==s1[a0+t2]; r2=s2[b0+t1]==s2[b0+t2]
            if r1 and r2: ev.append((t1,t2,1))
            elif r1!=r2: ev.append((t1,t2,-1))
    return ev
regions=[]
pairs=[(k,k) for k in ks]+list(itertools.combinations(ks,2))
for k1,k2 in pairs:
    s1,s2=S[k1],S[k2]
    for sh in range(-len(s2)+1,len(s1)):
        if k1==k2 and sh<=0: continue
        a0=max(0,sh); b0=max(0,-sh); n=min(len(s1)-a0,len(s2)-b0)
        if n<10: continue
        ev=diag(s1,s2,a0,b0,n)
        # find maximal intervals [L,R] with no -1 event inside and >=3 +1 events with differing content
        pos=[e for e in ev if e[2]==1]
        if len(pos)<3: continue
        neg=[e for e in ev if e[2]==-1]
        for (t1,t2,_) in pos:
            # grow interval from [t1,t2] while no neg event fully inside
            L,R=t1,t2
            while L>0 and not any(L-1<=x and y<=R for x,y,_ in neg): L-=1
            while R<n-1 and not any(L<=x and y<=R+1 for x,y,_ in neg): R+=1
            inside=[p for p in pos if L<=p[0] and p[1]<=R]
            same=sum(s1[a0+t]==s2[b0+t] for t in range(L,R+1))
            if len(inside)>=3 and same<=(R-L+1)//2:
                regions.append((k1,a0+L,a0+R,k2,b0+L,b0+R,len(inside),same))
regions=sorted(set(regions),key=lambda r:(-r[6],r[0],r[1]))
# dedupe nested
final=[]
for r in regions:
    if not any(f[0]==r[0] and f[3]==r[3] and f[1]-f[4]==r[1]-r[4] and f[1]<=r[1] and r[2]<=f[2] for f in final):
        final.append(r)

print('COUNT',sum(r[6]>=5 for r in final),sum(r[6]>=3 for r in final))

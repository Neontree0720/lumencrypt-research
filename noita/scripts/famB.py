import json
S=json.load(open('data/seq.json'))
def show(occ,L,R):
    print('u   :',' '.join(f'{u:>3}' for u in range(L,R)))
    for k,p in occ:
        row=[]
        for u in range(L,R):
            q=p+u; row.append(f'{S[k][q]:>3}' if 0<=q<len(S[k]) else '  .')
        print(f'{k[:1]}{k[-1]}@{p:<3}',' '.join(row))
    # repeat events per pair
def conflicts(o1,o2,L,R,D=30):
    (k1,p1),(k2,p2)=o1,o2; plus=[];neg=[]
    for u2 in range(L,R):
        for u1 in range(max(L,u2-D),u2):
            try:
                r1=S[k1][p1+u1]==S[k1][p1+u2]; r2=S[k2][p2+u1]==S[k2][p2+u2]
            except IndexError: continue
            if min(p1+u1,p2+u1)<0: continue
            if r1 and r2: plus.append((u1,u2))
            elif r1!=r2: neg.append((u1,u2))
    return plus,neg
for name,occ,L,R in [('B',[('east-4',68),('east-5',69),('west-4',71)],-40,40),
                     ('B2',[('east-4',46),('east-5',47)],-15,25),
                     ('A',[('east-1',32),('east-1',60),('east-2',37),('east-2',72),('east-3',93),('west-1',62)],-10,32)]:
    print('\n== family',name); show(occ,L,R)
    for i in range(len(occ)):
        for j in range(i+1,len(occ)):
            plus,neg=conflicts(occ[i],occ[j],L,R)
            # maximal clean interval containing most plus
            best=None
            for a in range(L,R):
                for b in range(a+5,R):
                    if any(a<=x and y<=b for x,y in neg): break
                    pin=[pp for pp in plus if a<=pp[0] and pp[1]<=b]
                    if best is None or (len(pin),b-a)>(best[0],best[2]-best[1]): best=(len(pin),a,b,pin)
            print(occ[i],occ[j],'clean u-span',best[1],'..',best[2],'repeats',best[3])

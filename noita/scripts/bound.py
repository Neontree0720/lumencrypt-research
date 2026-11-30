import json
S=json.load(open('data/seq.json'))
def events(k1,k2,shift,lo,hi,D=40):
    s1,s2=S[k1],S[k2]; plus=[];neg=[]
    for i2 in range(lo,hi):
        for i1 in range(max(lo,i2-D),i2):
            j1,j2=i1+shift,i2+shift
            if not(0<=j1<len(s2) and 0<=j2<len(s2)): continue
            r1=s1[i1]==s1[i2]; r2=s2[j1]==s2[j2]
            if r1 and r2: plus.append((i1,i2))
            elif r1!=r2: neg.append((i1,i2,'L' if r1 else 'R'))
    return plus,neg
for k1,k2,sh,lo,hi in [('east-4','east-5',1,21,110),('east-4','west-4',3,21,110),('east-5','west-4',2,21,110)]:
    plus,neg=events(k1,k2,sh,lo,hi)
    print(f'\n{k1} vs {k2} (shift {sh}), positions in {k1}:')
    print(' repeats matching:',plus)
    # short-range conflicts (distance<=12) are the informative boundary markers
    print(' conflicts (dist<=12):',[n for n in neg if n[1]-n[0]<=12])

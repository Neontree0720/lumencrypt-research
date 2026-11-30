import json,random,sys
S=json.load(open('data/seq.json')); random.seed(int(sys.argv[1]))
out={}
for k,s in S.items():
    # shuffle within message, then repair doubles
    x=s[:]
    while True:
        random.shuffle(x)
        if all(a!=b for a,b in zip(x,x[1:])): break
    out[k]=x
# keep the shared header region identical as in real data? -> no; we test isomorphs only
json.dump(out,open(f'out/shuf{sys.argv[1]}.json','w'))

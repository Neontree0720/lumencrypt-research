import sys
sys.argv=['x']
exec(open('crib.py').read().split('res=[]')[0])
for cn in ['fi_kalevala','en_kalevala','en_noita']:
    for tn in ['letters+space','letters nospace, doubles collapsed','raw chars (case+punct)','syllables','words']:
        t=TOK[tn](C[cn])
        for n,need in ((23,18),(30,25)):
            tot=len(t)-n+1; c=sum(1 for s in range(0,tot,3) if len(set(t[s:s+n]))>=need)
            print(f'{cn:12} {tn:36} window {n}: share with >= {need} distinct = {c/(tot/3)*100:6.2f}%')

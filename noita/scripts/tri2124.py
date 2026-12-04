"""§31 side test: positions 21..25 in the three messages that share the 20-symbol header (east-4, east-5, west-4).
   east-4/east-5: D D D D S     east-4/west-4: D D D S D     east-5/west-4: D S D D D
 wordprog (symbol = H(word index, word prefix)) allows S after D only at a word start with equal word index, so
   east-5/west-4 S at 22  -> word start at 22 in east-5 and west-4
   east-4/west-4 S at 24  -> word start at 24 in east-4 and west-4
   east-4/east-5 S at 25  -> word start at 25 in east-4 and east-5
 => east-4 has a ONE-LETTER word at 24, unless one of the single agreements is a 1/83 collision.
 A letter-level memoryless model only needs two of the 12 letter pairs to be equal.
 Numbers: one-letter word rate per corpus; agreements among three random distinct 4-letter corpus words."""
import re, json, random
from collections import Counter
d=json.load(open('data/seq.json')); M=('east-4','east-5','west-4')
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
for m in M: Pr(f'{m} 19..27: '+' '.join(f'{x:2d}' for x in d[m][19:28]))
for a in range(3):
    for b in range(a+1,3):
        Pr(f'{M[a]}/{M[b]} 21..25: '+' '.join('S' if x==y else 'D' for x,y in zip(d[M[a]][21:26],d[M[b]][21:26])))
p=1/83
Pr(f'pure collisions (no word start inside 21..24): P(>=1 of 12 pair-positions)={1-(1-p)**12:.3f}  P(>=2)={1-(1-p)**12-12*p*(1-p)**11:.4f}')
r=random.Random(0); T=200000
for path in ('corpora/fi_kalevala.txt','corpora/en_kalevala.txt','corpora/en_noita.txt'):
    w=re.sub(r'[^a-zäöå]+',' ',open(path,encoding='utf-8').read().lower()).split()
    one=sum(len(x)==1 for x in w)/len(w); w4=[x for x in w if len(x)==4]; ge1=ge2=n=0
    for _ in range(T):
        a,b,c=r.choice(w4),r.choice(w4),r.choice(w4)
        if a==b or b==c or a==c: continue
        k=sum(x==y for x,y in zip(a,b))+sum(x==y for x,y in zip(a,c))+sum(x==y for x,y in zip(b,c)); n+=1; ge1+=k>=1; ge2+=k>=2
    Pr(f'{path.split("/")[-1]:16} one-letter word rate {one:.4f} | three distinct random 4-letter words: P(>=1 agreement)={ge1/n:.2f}  P(>=2)={ge2/n:.2f}')
open('out/tri2124.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

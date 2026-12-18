"""§38: the published solution (2026-12-15) against our data and conclusions.

 Input: corpora/eyes_plain.txt, nine lines in the canonical order E1 W1 E2 W2 E3 W3 E4 W4 E5 (the plaintexts as
 published in github.com/Amon0x/noita-eyes messages.txt; the fourth line keeps its trailing space).  The file is game
 text and is NOT committed (corpora/ is gitignored); put it there yourself.
 Cipher position t corresponds to plaintext index t - 3 (positions 0-2 = the message number and its separator).
 Checks (no game text is printed):
   1. lengths: len(cipher) == len(plaintext) + 3
   2. header tree: first differing cipher position vs first differing plaintext position + 3, all 36 pairs
   3. same / differ strings for the resync pairs (E1/W1, E4/E5) and the pairs of §17
   4. §32 three-branch events: do the branches have the same plaintext letter there?
   5. after each pair's split, at the same position: P(cipher equal | plaintext equal) and
      P(cipher equal | plaintext different).  A positional letter model (§33 'letter', §35) predicts ~1 and 0.
 Output out/solcheck.txt."""
import json
d=json.load(open('data/seq.json'))
ORDER=['east-1','west-1','east-2','west-2','east-3','west-3','east-4','west-4','east-5']
P=dict(zip(ORDER,open('corpora/eyes_plain.txt',encoding='utf-8').read().split('\n')[:9]))
out=[]; Pr=lambda s='':(print(s,flush=True),out.append(s))
pl=lambda m,t: P[m][t-3] if 3<=t<len(P[m])+3 else None

Pr('1. lengths: '+'  '.join(f'{m}: {len(d[m])}/{len(P[m])+3}' for m in ORDER)
   +f'   all equal: {all(len(d[m])==len(P[m])+3 for m in ORDER)}')

bad=[]
for i,a in enumerate(ORDER):
    for b in ORDER[i+1:]:
        pc=next(t for t in range(1,len(d[a])) if d[a][t]!=d[b][t])
        pp=next(t for t in range(3,len(P[a])+3) if pl(a,t)!=pl(b,t))
        if pc!=pp: bad.append(f'{a}/{b} cipher {pc} plain {pp}')
Pr(f'2. header tree: {36-len(bad)}/36 pairs split at the same position; exceptions: {bad}')

Pr('3. same (=) / differ (.) from one position before the split; c = cipher, p = plaintext')
for a,b in (('east-1','west-1'),('east-4','east-5'),('east-1','east-2'),('east-4','west-4'),('west-4','east-5')):
    n=min(len(d[a]),len(d[b])); lo=next(t for t in range(1,n) if d[a][t]!=d[b][t])-1; hi=min(lo+45,n)
    Pr(f'   {a}/{b} from {lo}\n     c {"".join("=" if d[a][t]==d[b][t] else "." for t in range(lo,hi))}'
       f'\n     p {"".join("=" if pl(a,t)==pl(b,t) else "." for t in range(lo,hi))}')

for t,s in ((20,47),(22,21),(24,1)):
    ms=[m for m in ORDER if d[m][t]==s]
    Pr(f'4. position {t}, symbol {s}: {len(ms)} messages, {len({pl(m,t) for m in ms})} distinct plaintext letters'
       f' (same letter in all: {len({pl(m,t) for m in ms})==1})')

ee=ed=de=dd=0
for i,a in enumerate(ORDER):
    for b in ORDER[i+1:]:
        f=next(t for t in range(1,len(d[a])) if d[a][t]!=d[b][t])
        for t in range(f+1,min(len(d[a]),len(d[b]))):
            pe=pl(a,t)==pl(b,t); ce=d[a][t]==d[b][t]
            ee+=pe and ce; ed+=pe and not ce; de+=(not pe) and ce; dd+=(not pe) and not ce
Pr(f'5. after the split, same position (36 pairs): plaintext equal -> cipher equal {ee}/{ee+ed} = {ee/(ee+ed):.3f};'
   f'  plaintext different -> cipher equal {de}/{de+dd} = {de/(de+dd):.4f}  (1/83 = {1/83:.4f})')
open('out/solcheck.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')

"""§17 follow-up: can the diff/same alternation of shared passages separate
   W = wordprog  (symbol = H(phrase, word index m, prefix of current word); spaces not output)
   L = letter-level memoryless (symbol = H(phrase, position u, letter); spaces not output)
   Lsp = like L but the space is an encrypted letter at its own position
 Plaintext pairs: a run of consecutive Kalevala (fi) words; each word edited with prob q by a LENGTH-PRESERVING
 edit (real resyncs are all at shift 0 -> edits preserved length in every healing model):
   word   : another corpus word of the same length
   ending : same length, same stem (first len-r letters, r=1..3), different ending
   letter : one letter changed
 Pattern = match/mismatch string of the two ciphertexts.  Window = first mismatch .. last match.
 Key structural difference: under W a mismatch inside a word runs to the END of that word (no D->S inside a word);
 under L/Lsp a letter that happens to agree gives an S anywhere.
 Real windows:  east-4/east-5 21..42 = DDDDSSSDSSSDDDSDDSSSDS    east-1/west-1 25..49 = DDDDSSSSDDDD SSSSSSSSSSSSS"""
import random, re, sys
from collections import Counter, defaultdict
txt=open('corpora/fi_kalevala.txt',encoding='utf-8').read().lower()
words=re.sub(r'[^a-zäö]+',' ',txt).split()
bylen=defaultdict(list)
for w in set(words): bylen[len(w)].append(w)
bystem=defaultdict(list)
for w in set(words):
    for r in (1,2,3):
        if len(w)>r: bystem[(w[:-r],len(w))].append(w)
def edit(w,kind,r):
    if kind=='word':
        c=bylen[len(w)]; return r.choice(c) if len(c)>1 else w
    if kind=='ending':
        rr=r.choice((1,2,3))
        if len(w)<=rr: return w
        c=[x for x in bystem[(w[:-rr],len(w))] if x!=w]; return r.choice(c) if c else w
    if kind=='letter':
        i=r.randrange(len(w)); return w[:i]+r.choice([ch for ch in 'abcdefghijklmnopqrstuvwxyzäö' if ch!=w[i]])+w[i+1:]
def enc(ws,model,key):
    out=[]; u=0
    for m,w in enumerate(ws):
        for j,ch in enumerate(w):
            if model=='W': out.append(hash((key,m,w[:j+1]))%83)
            else: out.append(hash((key,u,ch))%83); u+=1
        if model=='Lsp': out.append(hash((key,u,' '))%83); u+=1
    if model=='Lsp': out.pop()
    return out
def pattern(a,b):
    p=''.join('S' if x==y else 'D' for x,y in zip(a,b))
    if 'D' not in p: return ''
    i=p.index('D'); j=p.rfind('S')
    return p[i:j+1] if j>i else ''
def feats(p):
    """D-runs, S-islands (S runs strictly between D runs) and their lengths"""
    runs=[(m.group()[0],len(m.group())) for m in re.finditer(r'S+|D+',p)]
    D=[n for k,n in runs if k=='D']; Sx=[n for k,n in runs[1:-1] if k=='S']
    return D,Sx
REAL={'e4/e5':'DDDDSSSDSSSDDDSDDSSSDS','e1/w1':'DDDDSSSSDDDDSSSSSSSSSSSSS'}
def summ(D,Sx): return (len(D), sum(x==1 for x in D), sum(x==1 for x in Sx))
if __name__=='__main__':
    for k,p in REAL.items(): print(k,p,'D-runs',feats(p)[0],'inner S-runs',feats(p)[1],'summary(nD, D==1, S-island==1)',summ(*feats(p)))
    r=random.Random(0); T=20000
    print('\nP(window has the same (nD, #D-runs of 1, #S-islands of 1) as real) and mean values, per model x edit process')
    for kind in ('word','ending','letter','mix'):
        for q in (0.3,0.5):
            res={}
            for model in ('W','L','Lsp'):
                hit=Counter(); n=0; agg=[0,0,0]
                rr=random.Random(1)
                for _ in range(T):
                    i=rr.randrange(len(words)-12); ws=words[i:i+8]
                    vs=[edit(w,kind if kind!='mix' else rr.choice(('word','ending','letter')),rr) if rr.random()<q else w for w in ws]
                    key=rr.random(); p=pattern(enc(ws,model,key),enc(vs,model,key))
                    if not p: continue
                    n+=1; s=summ(*feats(p)); agg=[a+b for a,b in zip(agg,s)]
                    for name,rp in REAL.items():
                        if s==summ(*feats(rp)): hit[name]+=1
                res[model]=(hit['e4/e5']/n,hit['e1/w1']/n,[a/n for a in agg])
            line=' | '.join(f"{m}: e4e5 {v[0]:.4f} e1w1 {v[1]:.4f} mean(nD,D1,S1)=({v[2][0]:.1f},{v[2][1]:.1f},{v[2][2]:.2f})" for m,v in res.items())
            print(f'{kind:6} q={q}  {line}',flush=True)

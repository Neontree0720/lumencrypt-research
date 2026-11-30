import json, random, re, sys, hashlib
from collections import Counter
from scipy.stats import chi2
N=83
real=json.load(open('data/seq.json')); L={k:len(v) for k,v in real.items()}
txt=open('/usr/share/common-licenses/GPL-3').read().lower()
txt=re.sub(r'[^a-z ]+',' ',txt); txt=re.sub(r' +',' ',txt)
A=' abcdefghijklmnopqrstuvwxyz'
def enc(s): return [A.index(ch) for ch in s]
rng=random.Random(1)
def chunk(n):
    i=rng.randrange(len(txt)-n); return txt[i:i+n]
# ---- build plaintext with the real structural features, as list of segments (text, tag)
H1=chunk(24); H2=chunk(20); H3=chunk(9); H4=chunk(5)
F=chunk(18)          # family-A phrase
G0=chunk(22); G=chunk(34)   # family-B phrases
def msg(segs,n):
    s=''.join(segs)
    while len(s)<n: segs.append(chunk(rng.randint(6,20))); s=''.join(segs)
    return segs
P={}
w=[chunk(4) for _ in range(4)]
base1=[chr(97+0)] and []
P['east-1']=['q',H1, w[0],'abc'[:0]+chunk(3), w[1]]  # placeholder, rebuilt below
def seglist(*parts): return [p for p in parts if p]
e1_mid=chunk(3)
P['east-1']=msg(seglist('a',H1,w[0],chunk(3),' x ',w[1],chunk(10),chunk(10),F,chunk(10),F),L['east-1'])
P['west-1']=msg(seglist('b',H1,w[2],P['east-1'][3],' x ',w[3],P['east-1'][6],chunk(10),F,chunk(12),F),L['west-1'])
P['east-2']=msg(seglist('c',H1,chunk(12),F,chunk(17),F),L['east-2'])
P['east-3']=msg(seglist('d',H2[:9],chunk(30),chunk(30),chunk(23),F),L['east-3'])
P['east-4']=msg(seglist('e',H2,chunk(25),G0,G),L['east-4'])
P['east-5']=msg(seglist('f',H2,chunk(26),G0,G),L['east-5'])
P['west-4']=msg(seglist('g',H2,chunk(50),G),L['west-4'])
P['west-2']=msg(seglist('h',H2[:5],chunk(40)),L['west-2'])
P['west-3']=msg(seglist('i',H2[:5],chunk(40)),L['west-3'])
# convert: first char is message id -> its own symbol; rest letters
def stream(segs,n):
    out=[];starts=[]
    for s in segs:
        starts.append(len(out)); out+= [60+ 'abcdefghi'.index(s)] if len(s)==1 and s in 'abcdefghi' and not out else enc(s)
    return out[:n],[x for x in starts if x<n]
PT={k:stream(v,L[k]) for k,v in P.items()}
# ---- ciphers
def perm(seed):
    r=random.Random(seed); p=list(range(N)); r.shuffle(p); return p
def c_vig(p,starts,k):
    key=[random.Random(7).randrange(N) for _ in range(7)]
    key=[random.Random(70+i).randrange(N) for i in range(7)]
    return [(x+key[i%7])%N for i,x in enumerate(p)]
def c_autokey(p,starts,k):
    out=[];prev=17
    for x in p: out.append((x+prev)%N); prev=x
    return out
def c_chao(p,starts,k):
    left=perm(1); right=perm(2); out=[]
    for x in p:
        i=right.index(x); c=left[i]; out.append(c)
        # permute: rotate both so used index to front, then a simple displacement
        left=left[i:]+left[:i]; left=[left[0]]+left[2:14]+[left[1]]+left[14:]
        right=right[i:]+right[:i]; right=right[1:]+right[:1]; right=right[:2]+right[3:14]+[right[2]]+right[14:]
    return out
def c_pos(p,starts,k):
    return [perm(1000+i)[x] for i,x in enumerate(p)]
def c_block26(p,starts,k):
    return [perm(2000+i//26)[x] for i,x in enumerate(p)]
def c_segidx(p,starts,k):
    out=[];si=-1
    for i,x in enumerate(p):
        if i in starts: si+=1
        out.append(perm(3000+si)[x])
    return out
def c_segpos(p,starts,k):
    out=[];st=0
    for i,x in enumerate(p):
        if i in starts: st=i
        out.append(perm(4000+st)[x])
    return out
C={'1 Vigenere(period7)':c_vig,'2 plaintext autokey':c_autokey,'3 Chaocipher-like':c_chao,
   '4 per-position random table':c_pos,'5 table per 26-block':c_block26,
   '6 table per segment index':c_segidx,'7 table per segment START position':c_segpos}
def stats(S):
    ks=list(S)
    d=sum(1 for s in S.values() for a,b in zip(s,s[1:]) if a==b)
    keep=[v for i,k in enumerate(ks) for p,v in enumerate(S[k]) if not any(p<len(S[j]) and S[j][p]==v for j in ks[:i])]
    c=Counter(keep); e=len(keep)/N; x=sum((c[v]-e)**2/e for v in range(N))
    # resync: east-1 vs west-1 positions where plaintext equal -> ciphertext equal fraction
    pe=[i for i in range(min(len(S['east-1']),len(S['west-1']))) if PT['east-1'][0][i]==PT['west-1'][0][i]]
    rs=sum(S['east-1'][i]==S['west-1'][i] for i in pe)/len(pe)
    return d,chi2.sf(x,82),rs,len(set(sum(S.values(),[])))
out={}
for name,f in C.items():
    S={k:f(*PT[k],k) for k in PT}
    json.dump(S,open('out/sim_'+name[0]+'.json','w'))
    d,p,rs,nd=stats(S); out[name]=(d,p,rs,nd)
    print(f'{name:36} doubles={d:3} flat-p={p:.3g} same-pos-resync={rs:.2f} distinct={nd}')
print('plaintext doubles:',sum(1 for k in PT for a,b in zip(PT[k][0],PT[k][0][1:]) if a==b))

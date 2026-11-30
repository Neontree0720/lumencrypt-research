import re, json, sys
from collections import Counter
import pyphen
V=set('aeiouyäö')
DIPH={'ai','ei','oi','ui','yi','äi','öi','au','eu','iu','ou','ey','iy','äy','öy','ie','uo','yö'}
def fi_syl(w):
    out=[]
    for part in w.split("'"):
        if not part: continue
        b=[0]
        for i in range(1,len(part)):
            a,c=part[i-1],part[i]
            if c not in V and i+1<len(part) and part[i+1] in V and any(ch in V for ch in part[b[-1]:i]): b.append(i)   # consonant rule
            elif a in V and c in V and a!=c and a+c not in DIPH:
                # avoid triple: VV+V
                b.append(i)
            elif a in V and c in V and i>=2 and part[i-2] in V and (part[i-2]+a in DIPH or part[i-2]==a): b.append(i)
        b.append(len(part))
        out+= [part[b[k]:b[k+1]] for k in range(len(b)-1) if part[b[k]:b[k+1]]]
    return out
EN=pyphen.Pyphen(lang='en_US')
def en_syl(w): return EN.inserted(w).split('-')
def words(s): return re.findall(r"[a-zäöåéü']+",s.lower())
if __name__=='__main__':
    print(fi_syl('kalevalainen'),fi_syl('lähteäni'),fi_syl('laulamahan'),fi_syl("saa'ani"),fi_syl('hampahilleni'),fi_syl('kerkiävät'))
    print(en_syl('northland'),en_syl('crystallized'))

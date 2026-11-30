import json
S=json.load(open('data/seq.json'))
def d5(v): return f'{v//25}{(v//5)%5}{v%5}'
# boundaries supported by evidence (message, position = first symbol of new phrase/table)
B=[('east-1',32,'A'),('east-1',60,'A'),('east-2',37,'A'),('east-2',72,'A'),('east-3',93,'A'),('west-1',62,'A'),('west-1',32,'A'),
   ('east-4',68,'B'),('east-5',69,'B'),('west-4',71,'B'),('east-4',46,'B0'),('east-5',47,'B0')]
print('msg      pos fam  prev2 prev1 | first  next | prev1(b5) first(b5) | pos%26 pos%13 | first-prev1 mod83')
for k,p,f in B:
    s=S[k]
    print(f'{k:8} {p:3} {f:3}  {s[p-2]:5} {s[p-1]:5} | {s[p]:5} {s[p+1]:4} | {d5(s[p-1]):9} {d5(s[p]):9} | {p%26:6} {p%13:6} | {(s[p]-s[p-1])%83}')

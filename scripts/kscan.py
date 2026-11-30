"""For a single global step k and plaintext alphabet size A, which distances are forbidden?
   Score against the real repeat counts at short distances (d<=Dmax, where most pairs lie inside one phrase)."""
import json
D=json.load(open('out/distgap.json')); real,exp=D['real'],D['exp']
def signed(x): x%=83; return x-83 if x>41 else x
res=[]
for A in range(10,42):
    for k in range(1,42):                  # k and 83-k are equivalent
        for Dmax in (12,20):
            forb=[d for d in range(1,Dmax+1) if abs(signed(-k*d))>A-1]
            if 1 not in forb: continue      # must explain 'no doubles'
            obs=sum(real[d] for d in forb); ex=sum(exp[d] for d in forb)
            res.append((obs/ex if ex else 9, A,k,Dmax,forb,obs,round(ex,1)))
for Dmax in (12,20):
    sub=sorted([r for r in res if r[3]==Dmax and len(r[4])>=3])
    print(f'\nDmax={Dmax}: best (A,k) with >=3 forbidden distances (ratio = observed/expected repeats at forbidden d; model predicts ~0)')
    for r in sub[:8]: print(f'  A={r[1]:2} k={r[2]:2} forbidden={r[4]} obs={r[5]} exp={r[6]} ratio={r[0]:.2f}')

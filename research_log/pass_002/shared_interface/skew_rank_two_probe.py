"""Small exact-field screen of osculating rank-two curve coefficient spaces.
A full commutator rank is a lower-bound certificate, not an upper-rank guess.
"""
import argparse,json,random,time
from pathlib import Path
from verify_rank_one import rank,mm

def falling(i,h):
 z=1
 for j in range(h):z*=i-j
 return z if i>=h else 0

def family(n,h,p):
 coeff=[[[0]*n for _ in range(n)] for k in range(2*n-1-h)]
 for i in range(n):
  for j in range(n):
   k=i+j-h
   if k>=0:coeff[k][i][j]=(falling(j,h)-falling(i,h))%p
 return coeff

def sample(coeff,rng,p):
 n=len(coeff[0]);w=[rng.randrange(p) for _ in coeff]
 return [[sum(a*c[i][j] for a,c in zip(w,coeff))%p for j in range(n)] for i in range(n)]

def probe(n,h,p,seed):
 rng=random.Random(seed);coeff=family(n,h,p);best=0
 for trial in range(4):
  A=sample(coeff,rng,p);B=sample(coeff,rng,p);AB=mm(A,B,p);BA=mm(B,A,p)
  rr=rank([[(x-y)%p for x,y in zip(r,s)] for r,s in zip(AB,BA)],p)
  best=max(best,rr)
  if rr==n:break
 return dict(n=n,derivative_order=h,prime=p,commutator_rank_lower_bound=best,trials=trial+1)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=21);args=ap.parse_args()
 st=time.perf_counter();out=[]
 for n in range(3,args.max_n+1):
  for h in range(1,min(4,n)):
   out.append(probe(n,h,65521,3000+n*10+h))
 data=dict(elapsed_seconds=time.perf_counter()-st,cases=out)
 Path(__file__).with_name('skew_rank_two_probe.json').write_text(json.dumps(data,indent=2)+'\n')
 print(json.dumps(dict(cases=len(out),full_commutators=sum(r['commutator_rank_lower_bound']==r['n'] for r in out),elapsed_seconds=data['elapsed_seconds'])))

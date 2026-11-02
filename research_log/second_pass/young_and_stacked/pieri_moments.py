"""Exact GL4 branching sums from a 4x4 determinant of interval moments."""
from itertools import permutations
from pieri_scan import dim,scalar,response
from fractions import Fraction as F
import time,json,argparse,itertools
PERMS=[(p,(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))) for p in permutations(range(4))]

def prefix(n,k):
 if n<0:return 0
 if k==0:return n+1
 if k==1:return n*(n+1)//2
 if k==2:return n*(n+1)*(2*n+1)//6
 if k==3:return (n*(n+1)//2)**2
 raise ValueError(k)

def scalar_fast(lam,j):
 if j==0:return dim(lam)
 moments=[]
 for i in range(4):
  lo,hi=lam[i+1],lam[i]
  if i==j-1:lo=hi=lam[j]
  lo+=3-i;hi+=3-i
  moments.append([prefix(hi,k)-prefix(lo-1,k) for k in [3,2,1,0]])
 det=0
 for perm,sgn in PERMS:
  v=sgn
  for i in range(4):v*=moments[i][perm[i]]
  det+=v
 assert det%12==0
 return dim(lam)-det//12

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--width',type=int,default=15);args=ap.parse_args()
 # Compare true sums with determinant formula on the calibration domain.
 for aa in itertools.combinations(range(10),4):
  la=[aa[3]-3,aa[2]-2,aa[1]-1,aa[0],0]
  for j in range(1,4):
   if la[j-1]>la[j]:assert scalar_fast(la,j)==scalar(la,j)
 st=time.perf_counter();count=0;best=[]
 for aa in itertools.combinations(range(args.width+4),4):
  la=[aa[3]-3,aa[2]-2,aa[1]-1,aa[0],0]
  for j in range(1,4):
   if la[j-1]==la[j]:continue
   m,n,tau=response(la,j);psi=min(m,n);rho=scalar_fast(la,j)
   e=F(psi-rho,psi);surp=F(tau,psi)-6;Q=surp/e**2;count+=1
   if len(best)<30 or Q<best[-1][0]:
    best.append((Q,la,j,m,n,rho,tau));best.sort();best=best[:30]
 out=dict(width=args.width,count=count,seconds=time.perf_counter()-st,best=[dict(lam=la,row=j+1,m=m,n=n,rho=rho,tau=tau,quadratic_ratio=str(q),quadratic_ratio_float=float(q)) for q,la,j,m,n,rho,tau in best])
 with open(f'research_log/second_pass/young_and_stacked/quadratic_width_{args.width}.json','w') as f:json.dump(out,f,indent=2)
 print(json.dumps(out,indent=2))

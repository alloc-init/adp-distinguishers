"""Exact dimension computations for GL5 Pieri spaces; no large matrices."""
from math import prod
from fractions import Fraction as F
from itertools import combinations,product
import json,time,argparse

def dim(lam):
 n=len(lam)
 return prod(lam[i]-lam[j]+j-i for i in range(n) for j in range(i+1,n))//prod(j-i for i in range(n) for j in range(i+1,n))

def response(lam,j):
 n=len(lam);nu=list(lam);nu[j]+=1
 assert j==0 or nu[j]<=nu[j-1]
 m=dim(lam);nn=dim(nu);tau=0
 for S in combinations([i for i in range(n) if i!=j],2):
  pi=nu.copy()
  for i in S:pi[i]+=1
  if any(pi[i]<pi[i+1] for i in range(n-1)):continue
  tau+=dim(pi)
 return m,nn,tau

def scalar(lam,j):
 n=len(lam)
 if j==0:return dim(lam)
 # Source branching terms lost exactly when pi_(j-1)=lambda_j.
 ranges=[range(lam[i+1],lam[i]+1) for i in range(n-1)]
 ranges[j-1]=[lam[j]]
 kernel=sum(dim(pi) for pi in product(*ranges))
 return dim(lam)-kernel

def record(lam,j,with_scalar=False):
 m,n,tau=response(lam,j);psi=min(m,n)
 out=dict(lam=lam,row=j+1,m=m,n=n,tau=tau,surplus=str(F(tau,psi)-6))
 if with_scalar:
  rho=scalar(lam,j);e=F(psi-rho,psi);surp=F(tau,psi)-6
  out.update(rho=rho,epsilon=str(e),epsilon_float=float(e),surplus_float=float(surp),quadratic_ratio=float(surp/e**2) if e else None)
 return out

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--width',type=int,default=10);args=ap.parse_args()
 start=time.perf_counter();rows=[];negative=[];count=0
 for aa in combinations(range(args.width+4),4):
  # partitions with last part zero and first part <= width
  lam=[aa[3]-3,aa[2]-2,aa[1]-1,aa[0],0]
  for j in range(1,4):
   if lam[j-1]==lam[j]:continue
   m,n,tau=response(lam,j);count+=1
   r=F(tau,min(m,n))-6
   if r<0:negative.append(record(lam,j))
   rows.append((r,tuple(lam),j))
 rows.sort()
 output=dict(width=args.width,count=count,seconds=time.perf_counter()-start,negative=negative,best=[record(l,j,True) for _,l,j in rows[:30]])
 path=f'research_log/second_pass/young_and_stacked/scan_width_{args.width}.json'
 with open(path,'w') as f:json.dump(output,f,indent=2)
 print(json.dumps({k:v for k,v in output.items() if k!='best'},indent=2))
 print(json.dumps(output['best'][:10],indent=2))

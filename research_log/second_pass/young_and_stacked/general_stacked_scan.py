"""Certified asymptotic necessary-ratio bounds for arbitrary one-cell stacked Pieri.
Uses common-isotypic rank upper bounds for both scalar and K25 responses.
"""
from rectangular_characters import partitions,addbox,lr,decomposition,gl_dim,symmetric_dim
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
import argparse,time,json

@lru_cache(None)
def scalar_decomp(lam,extra=False):
 N=sum(lam);out={}
 for k in range(N+1):
  for alpha in partitions(k):
   for beta in partitions(N-k):
    c=lr(lam,alpha,beta)
    if not c:continue
    for aa in (addbox(alpha) if extra else (alpha,)):
     out[aa,beta]=out.get((aa,beta),0)+c
 return out

@lru_cache(None)
def cached_decomp(lam,e,extra=False):return decomposition(lam,e,extra)

def one(nu,lam,j):
 D=sum(nu);kappa=F(D*symmetric_dim(lam),symmetric_dim(nu))
 if kappa<=5:return None
 norm=F(symmetric_dim(nu),factorial(D))*kappa**D
 T=scalar_decomp(nu);S=scalar_decomp(lam,True)
 rho=F(0);check=F(0)
 for (a,b),v in T.items():
  w=F(symmetric_dim(a)*symmetric_dim(b),factorial(sum(a))*factorial(sum(b)))*(kappa-1)**sum(b)
  rho+=min(v,S.get((a,b),0))*w;check+=v*w
 assert check==norm
 rho/=norm
 T=cached_decomp(nu,2);S=cached_decomp(lam,3,True)
 tau=F(0);check=F(0)
 for (pi,a,b),v in T.items():
  w=F(gl_dim(pi,5)*symmetric_dim(a)*symmetric_dim(b),factorial(sum(a))*factorial(sum(b)))*(kappa-5)**sum(b)
  tau+=min(v,S.get((pi,a,b),0))*w;check+=v*w
 assert check==10*norm
 tau/=norm
 req=4*(1-rho)/(tau-6) if tau!=6 else None
 return dict(nu=nu,lam=lam,row=j+1,kappa=str(kappa),rho_upper=str(rho),tau_upper=str(tau),required_c_lower=str(req) if req is not None else None,rho_upper_float=float(rho),tau_upper_float=float(tau),required_c_lower_float=float(req) if req is not None else None)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=9);args=ap.parse_args()
 st=time.perf_counter();rows=[]
 for D in range(6,args.degree+1):
  for nu in partitions(D):
   for j in range(len(nu)):
    if j+1<len(nu) and nu[j]==nu[j+1]:continue
    la=list(nu);la[j]-=1;la=tuple(x for x in la if x)
    row=one(nu,la,j)
    if row:rows.append(row)
  print('finished degree',D,'candidates',len(rows),'seconds',time.perf_counter()-st,flush=True)
 rows.sort(key=lambda x:x['required_c_lower_float'] or float('inf'),reverse=True)
 out=dict(max_degree=args.degree,seconds=time.perf_counter()-st,rows=rows)
 with open(f'research_log/second_pass/young_and_stacked/general_stacked_degree_{args.degree}.json','w') as f:json.dump(out,f,indent=2)
 print(json.dumps(rows[:12],indent=2),flush=True)

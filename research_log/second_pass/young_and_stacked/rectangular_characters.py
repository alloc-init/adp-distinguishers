"""Representation-only upper ranks for stacked rectangular Pieri spaces.
All computations use exact rational arithmetic and finite symmetric-group characters.
"""
from functools import lru_cache
from math import factorial,prod,comb
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
import time,json,argparse

@lru_cache(None)
def partitions(n,maxpart=None):
 if n==0:return ((),)
 if maxpart is None:maxpart=n
 return tuple((a,)+b for a in range(min(n,maxpart),0,-1) for b in partitions(n-a,a))

def boxes(lam):return {(i,j) for i,a in enumerate(lam) for j in range(a)}

@lru_cache(None)
def z(cyc):
 return prod(k**v*factorial(v) for k,v in Counter(cyc).items())

@lru_cache(None)
def character(lam,cyc):
 if not cyc:return int(not lam)
 r=cyc[0];cells=boxes(lam);out=0
 for mu in partitions(sum(lam)-r):
  if any(a>(lam[i] if i<len(lam) else 0) for i,a in enumerate(mu)):continue
  skew=cells-boxes(mu)
  if len(skew)!=r:continue
  if any((i+1,j) in skew and (i,j+1) in skew and (i+1,j+1) in skew for i,j in skew):continue
  seen={next(iter(skew))}
  while True:
   new=seen|{(i+di,j+dj) for i,j in seen for di,dj in [(1,0),(-1,0),(0,1),(0,-1)] if (i+di,j+dj) in skew}
   if new==seen:break
   seen=new
  if seen!=skew:continue
  out+=(-1)**(len({i for i,j in skew})-1)*character(mu,cyc[1:])
 return out

@lru_cache(None)
def symmetric_dim(lam):return character(lam,(1,)*sum(lam))

@lru_cache(None)
def gl_dim(lam,n):
 if len(lam)>n:return 0
 ans=Q(1)
 for i,a in enumerate(lam):
  for j in range(a):
   hook=a-j+sum(bb>j for bb in lam[i+1:])
   ans*=Q(n+j-i,hook)
 assert ans.denominator==1
 return int(ans)

@lru_cache(None)
def lr(lam,a,b):
 assert sum(lam)==sum(a)+sum(b)
 ans=sum((Q(character(lam,tuple(sorted(u+v,reverse=True)))*character(a,u)*character(b,v),z(u)*z(v)) for u in partitions(sum(a)) for v in partitions(sum(b))),Q(0))
 assert ans.denominator==1 and ans>=0
 return int(ans)

@lru_cache(None)
def kronecker(lam,a,b):
 assert sum(lam)==sum(a)==sum(b)
 ans=sum((Q(character(lam,cyc)*character(a,cyc)*character(b,cyc),z(cyc)) for cyc in partitions(sum(lam))),Q(0))
 assert ans.denominator==1 and ans>=0
 return int(ans)

@lru_cache(None)
def vertical(lam,k,n=5):
 if len(lam)>n:return ()
 la=list(lam)+[0]*(n-len(lam));out=[]
 for S in combinations(range(n),k):
  pi=la.copy()
  for i in S:pi[i]+=1
  if any(pi[i]<pi[i+1] for i in range(n-1)):continue
  out.append(tuple(x for x in pi if x))
 return tuple(out)

@lru_cache(None)
def addbox(lam):
 la=list(lam)+[0];out=[]
 for i in range(len(la)):
  if i and la[i-1]<=la[i]:continue
  pi=la.copy();pi[i]+=1
  out.append(tuple(x for x in pi if x))
 return tuple(out)

def decomposition(lam,ext,extra_column=False):
 """S_lam(E* tensor W + H) tensor Lambda^ext E*, optionally tensor W."""
 N=sum(lam);out={}
 for h in range(N+1):
  for alpha in partitions(h):
   for beta in partitions(N-h):
    c=lr(lam,alpha,beta)
    if not c:continue
    for sigma in partitions(h):
     if len(sigma)>5:continue
     pis=vertical(sigma,ext)
     if not pis:continue
     for theta in partitions(h):
      g=kronecker(alpha,sigma,theta)
      if not g:continue
      etas=addbox(theta) if extra_column else (theta,)
      for pi in pis:
       for eta in etas:
        key=pi,eta,beta
        out[key]=out.get(key,0)+c*g
 return out

def upper_for_rectangle(a,b):
 nu=(a,)*b;lam=nu[:-1]+((a-1,) if a>1 else ())
 D=a*b
 target=decomposition(nu,2);source=decomposition(lam,3,True)
 total=Q(0);target_total=Q(0)
 for (pi,eta,beta),mult in target.items():
  weight=Q(gl_dim(pi,5)*symmetric_dim(eta)*symmetric_dim(beta)*(D-5)**sum(beta),factorial(sum(eta))*factorial(sum(beta)))
  target_total+=mult*weight
  total+=min(mult,source.get((pi,eta,beta),0))*weight
 norm=Q(symmetric_dim(nu)*D**D,factorial(D))
 assert target_total/norm==10
 tau_upper=total/norm
 delta=Q(D-1,D)**D
 required=4*delta/(tau_upper-6) if tau_upper!=6 else None
 return dict(a=a,b=b,area=D,tau_upper=str(tau_upper),tau_upper_float=float(tau_upper),delta_limit=str(delta),required_c_lower=str(required) if required is not None else None,required_c_lower_float=float(required) if required is not None else None,source_types=len(source),target_types=len(target))

def validate(N=6):
 for n in range(N+1):
  for a in partitions(n):
   assert symmetric_dim(a)==factorial(n)//prod(a[i]-j+sum(bb>j for bb in a[i+1:]) for i,j in boxes(a))
   for b in partitions(n):
    inner=sum((Q(character(a,c)*character(b,c),z(c)) for c in partitions(n)),Q(0))
    assert inner==int(a==b)
 print('Character orthogonality and hook dimensions verified through degree',N,flush=True)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('a',type=int);ap.add_argument('b',type=int);args=ap.parse_args()
 validate(min(args.a*args.b,6))
 st=time.perf_counter();out=upper_for_rectangle(args.a,args.b);out['seconds']=time.perf_counter()-st
 print(json.dumps(out,indent=2),flush=True)
 with open(f'research_log/second_pass/young_and_stacked/rectangle_{args.a}_{args.b}.json','w') as f:json.dump(out,f,indent=2)

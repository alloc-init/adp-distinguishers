"""Certified representation-theoretic K25 upper bound for GL_n Pieri spaces.
Branch GL_n to GL5 x GL_(n-5); rank <= common multiplicity sum.
No assertion that all common irreducibles occur in the image.
"""
from functools import lru_cache
from itertools import product,combinations,permutations
from math import prod,comb
from fractions import Fraction as F
import json,time,argparse

@lru_cache(None)
def dim(lam):
 n=len(lam)
 return prod(lam[i]-lam[j]+j-i for i in range(n) for j in range(i+1,n))//prod(j-i for i in range(n) for j in range(i+1,n))

def branches(lam):
 for pi in product(*(range(lam[i+1],lam[i]+1) for i in range(len(lam)-1))):
  yield tuple(pi),sum(lam)-sum(pi)

def restriction(lam):
 states={(lam,()):1}
 while len(next(iter(states))[0])>5:
  nxt={}
  for (la,weights),mult in states.items():
   for pi,w in branches(la):
    key=pi,weights+(w,)
    nxt[key]=nxt.get(key,0)+mult
  states=nxt
 return states

def reductive_restriction(lam):
 states=restriction(lam);h=len(lam)-5
 if h<=1:return states
 rho=tuple(reversed(range(h)))
 W=[(perm,(-1)**sum(perm[i]>perm[j] for i in range(h) for j in range(i+1,h))) for perm in permutations(range(h))]
 highest={}
 for (la,weights),mult in states.items():
  if any(weights[i]<weights[i+1] for i in range(h-1)):continue
  value=0
  for perm,sign in W:
   mu=tuple(weights[i]+rho[i]-rho[perm[i]] for i in range(h))
   value+=sign*states.get((la,mu),0)
  assert value>=0
  if value:highest[la,weights]=value
 assert sum(v*dim(la)*dim(w) for (la,w),v in highest.items())==dim(lam)
 return highest

def exterior(states,p):
 out={}
 for (la,weights),mult in states.items():
  for S in combinations(range(5),p):
   pi=list(la)
   for i in S:pi[i]+=1
   if any(pi[i]<pi[i+1] for i in range(4)):continue
   key=tuple(pi),weights
   out[key]=out.get(key,0)+mult
 return out

def determinant(A):
 A=[list(row) for row in A];n=len(A);den=1;sign=1
 for k in range(n-1):
  if not A[k][k]:
   kk=next(i for i in range(k+1,n) if A[i][k]);A[k],A[kk]=A[kk],A[k];sign=-sign
  pivot=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    value=A[i][j]*pivot-A[i][k]*A[k][j]
    assert value%den==0;A[i][j]=value//den
  for i in range(k+1,n):A[i][k]=0
  den=pivot
 return sign*A[-1][-1]

@lru_cache(None)
def prefix(n,k):
 if n<0:return 0
 if k==0:return n+1
 return ((n+1)**(k+1)-sum(comb(k+1,j)*prefix(n,j) for j in range(k)))//(k+1)

def scalar(lam,j):
 n=len(lam)-1
 if j==0:return dim(lam)
 M=[]
 for i in range(n):
  lo,hi=lam[i+1],lam[i]
  if i==j-1:lo=hi=lam[j]
  lo+=n-1-i;hi+=n-1-i
  M.append([prefix(hi,k)-prefix(lo-1,k) for k in reversed(range(n))])
 den=prod(j-i for i in range(n) for j in range(i+1,n))
 kernel=determinant(M)//den
 return dim(lam)-kernel

def response(lam,j):
 nu=list(lam);nu[j]+=1;nu=tuple(nu)
 source=reductive_restriction(nu);target=reductive_restriction(lam)
 D=exterior(source,2);C=exterior(target,3)
 upper=sum(min(mult,C.get(key,0))*dim(key[0])*dim(key[1]) for key,mult in D.items())
 m=dim(lam);n=dim(nu);psi=min(m,n);rho=scalar(lam,j)
 e=F(psi-rho,psi);s=F(upper,psi)-6
 return dict(lam=lam,row=j+1,m=m,n=n,rho=rho,tau_upper=upper,epsilon=str(e),surplus_upper=str(s),quadratic_upper=float(s/e**2),epsilon_float=float(e),source_branch_states=len(source),target_branch_states=len(target),common_types=sum(key in C for key in D))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--half',type=int,default=3);ap.add_argument('--p',type=int,default=1);args=ap.parse_args()
 k,p=args.half,args.p;lam=(2*p+1,)*k+(p,)+(0,)*k
 st=time.perf_counter();out=response(lam,k);out['seconds']=time.perf_counter()-st
 print(json.dumps(out,indent=2))
 with open(f'research_log/second_pass/young_and_stacked/restriction_k{k}_p{p}.json','w') as f:json.dump(out,f,indent=2)

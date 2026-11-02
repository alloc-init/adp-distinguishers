"""Exact finite-size necessary-ratio bounds from common-type rank upper bounds."""
from rectangular_characters import decomposition,gl_dim
from fractions import Fraction as F
import time,json,argparse

def scan(a,b,ss):
 nu=(a,)*b;lam=nu[:-1]+((a-1,) if a>1 else ());D=a*b;c=a-b
 target=decomposition(nu,2);source=decomposition(lam,3,True)
 common=[(pi,eta,beta,min(mult,source.get((pi,eta,beta),0))) for (pi,eta,beta),mult in target.items()]
 rows=[]
 for s in ss:
  n=D*s-c;H=n-5*s
  if H<0:continue
  B=gl_dim(nu,n);assert B==s*gl_dim(lam,n)
  r=B-gl_dim(nu,n-1);delta=gl_dim(nu,n-s);G=B-delta+r
  upper=sum(mult*gl_dim(pi,5)*gl_dim(eta,s)*gl_dim(beta,H) for pi,eta,beta,mult in common)
  c_req=F(4*(B-G),upper-6*B) if upper!=6*B else None
  rows.append(dict(a=a,b=b,s=s,n=n,psi=B,r=r,delta=delta,gate=G,tau_upper=upper,gate_ratio=float(F(G,B)),tau_upper_ratio=float(F(upper,B)),required_c_lower=float(c_req) if c_req is not None else None))
 return rows

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('a',type=int);ap.add_argument('b',type=int);args=ap.parse_args()
 st=time.perf_counter();rows=scan(args.a,args.b,[2,3,4,5,6,8,10,15,20,30,50,100]);out=dict(seconds=time.perf_counter()-st,rows=rows)
 with open(f'research_log/second_pass/young_and_stacked/rectangle_finite_{args.a}_{args.b}.json','w') as f:json.dump(out,f,indent=2)
 print('seconds',out['seconds']);print(json.dumps([{k:r[k] for k in ['a','b','s','gate_ratio','tau_upper_ratio','required_c_lower']} for r in rows],indent=2))

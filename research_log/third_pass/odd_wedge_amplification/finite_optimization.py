"""Exhaust the current finite bound under D<2^240; exact rational arithmetic.
This optimizes the proved sufficient bound, not the unknown actual ranks.
"""
from fractions import Fraction as F
from math import comb,prod
from pathlib import Path
import sys,time,json,argparse
sys.path.insert(0,'research_log/second_pass/young_and_stacked')
from plateau_reverse_limit import one
sys.set_int_max_str_digits(0)

def root_floor(n,q):
 if q==1:return n
 x=1<<((n.bit_length()+q-1)//q)
 while True:
  y=((q-1)*x+n//x**(q-1))//q
  if y>=x:break
  x=y
 while (x+1)**q<=n:x+=1
 while x**q>n:x-=1
 return x

def degree_bound(m,q,a,efficient):
 n=2*a+q
 if not efficient:return m*n**q-1
 c=2*q-2
 return m*(comb(n+2*q-2,q)-sum(comb(c,j) for j in range(1,q+1)))-1

def maximum_a(m,q,cap,efficient):
 if not efficient:return (root_floor(cap//m,q)-q)//2
 hi=max(1,q*root_floor(cap//m,q)//2);lo=0
 while degree_bound(m,q,hi,True)<cap:hi*=2
 while hi-lo>1:
  mid=(lo+hi)//2
  if degree_bound(m,q,mid,True)<cap:lo=mid
  else:hi=mid
 return lo

def record(p,q,a,eps,theta,capbits,efficient):
 m=2*p+1;k=5*m;es=F(2*m*(m+1)*q*q,a);ek=F(2*k*(k+1)*q*q,a)
 r=F(p+1,m)*prod(F(a+j,2*a+j) for j in range(1,q+1))
 A=eps*(1-es)-r;U=theta+(10-theta)*ek
 if A<=0:return None
 c=F(4)*A/(U-6) if U>6 else None
 degree=degree_bound(m,q,a,efficient);assert degree<2**capbits
 return dict(p=p,q=q,a=a,m=m,degree_bits=degree.bit_length(),degree=str(degree),score=c,gamma=1-A,tau=U,scalar_error=es,padding_error=ek)

def serial(r):
 if r is None:return None
 out={k:(str(v) if isinstance(v,F) else v) for k,v in r.items()}
 for k in ['score','gamma','tau','scalar_error','padding_error']:
  out[k+'_float']=float(r[k]) if r[k] is not None else None
 return out

def main(capbits,efficient):
 start=time.perf_counter();cap=2**capbits;cache={};best=None;by_q=[];checked=0
 for q in range(1,100,2):
  if 5*51**q>=cap:break
  p=2;local=None;positive=0
  while True:
   m=2*p+1;k=5*m;a=maximum_a(m,q,cap,efficient)
   if a<k*q:reason='minimum_a_exceeds_degree_cap';break
   eps=F(comb(m,p),2**m)
   if eps<=F(1,2**(q+1)):reason='curve_floor_exceeds_scalar_deficit';break
   ek=F(2*k*(k+1)*q*q,a)
   if ek>=1:reason='padding_error_at_least_one_gives_score_at_most_one_half';break
   checked+=1
   es=F(2*m*(m+1)*q*q,a)
   r=F(p+1,m)*prod(F(a+j,2*a+j)for j in range(1,q+1))
   if eps*(1-es)>r:
    positive+=1
    if p not in cache:
     raw=one(p);cache[p]=6+F(raw['surplus'])
    rr=record(p,q,a,eps,cache[p],capbits,efficient)
    assert rr is not None and rr['score'] is not None
    if local is None or rr['score']>local['score']:local=rr
    if best is None or rr['score']>best['score']:best=rr
   p+=1
  entry=dict(q=q,last_p_checked=p-1,first_excluded_p=p,exclusion_reason=reason,positive_bound_cases=positive,best=serial(local))
  by_q.append(entry)
  print(json.dumps(dict(q=q,stop_p=p,reason=reason,best_p=local['p'] if local else None,best_c=float(local['score']) if local else None,elapsed=round(time.perf_counter()-start,3))),flush=True)
 result=dict(cap_bits=capbits,curve='combinadic' if efficient else 'base_n',scope='Exact optimization of the retained finite rank bound; not optimization of actual tester ranks.',parameters_checked=checked,theta_evaluations=len(cache),first_infeasible_odd_q=q,by_q=by_q,best=serial(best),seconds=time.perf_counter()-start)
 Path(__file__).with_name(f'finite_optimization_{capbits}'+('_combinadic' if efficient else '')+'.json').write_text(json.dumps(result,indent=2)+'\n')
 print('BEST',json.dumps({k:v for k,v in serial(best).items()if k in ['p','q','a','degree_bits','score_float','gamma_float','tau_float']}),flush=True)
 print('SECONDS',result['seconds'],flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--cap-bits',type=int,default=240);ap.add_argument('--efficient-curve',action='store_true');args=ap.parse_args();main(args.cap_bits,args.efficient_curve)

"""Optimize the audited weighted-kernel bound for tensor-vector amplification."""
from finite_optimization import root_floor,serial
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys,time,json
sys.path.insert(0,'research_log/second_pass/young_and_stacked')
from plateau_reverse_limit import one
sys.set_int_max_str_digits(0)

def bounds(p,q,a,eps,theta):
 m=2*p+1;s=5*m;A=F(q,a)
 r=F(p+1,m)*F(a+1,2*a+1)**q
 ge=A*(F(m*m-1,2)*eps+F(m+1,2))
 te=A*(F(s*s-1,2)*(10-theta)+5*(s+1))
 return 1-eps+r+ge,theta+te,ge,te

def main(capbits=240):
 start=time.perf_counter();cap=2**capbits;cache={};best=None;by_q=[];checked=0
 for q in range(1,100,2):
  if 5*51**q>=cap:break
  p=2;local=None;positive=0
  while True:
   m=2*p+1;s=5*m;nmax=root_floor(cap//m,q);a=(nmax-1)//2
   if a<s:reason='minimum_a_exceeds_degree_cap';break
   eps=F(comb(m,p),2**m)
   if eps<=F(1,2**(q+1)):reason='curve_floor_exceeds_scalar_deficit';break
   A=F(q,a)
   if A*F(s*s-1,2)>=1:reason='weighted_padding_bound_at_least_ten_so_score_at_most_one_half';break
   checked+=1
   r=F(p+1,m)*F(a+1,2*a+1)**q
   ge=A*(F(m*m-1,2)*eps+F(m+1,2))
   if eps-r-ge>0:
    positive+=1
    if p not in cache:cache[p]=6+F(one(p)['surplus'])
    theta=cache[p];G,U,ge,te=bounds(p,q,a,eps,theta)
    assert U>6
    score=4*(1-G)/(U-6);degree=m*(2*a+1)**q-1;assert degree<cap
    rr=dict(p=p,q=q,a=a,m=m,degree_bits=degree.bit_length(),degree=str(degree),score=score,gamma=G,tau=U,scalar_error=ge,padding_error=te)
    if local is None or score>local['score']:local=rr
    if best is None or score>best['score']:best=rr
   p+=1
  by_q.append(dict(q=q,last_p_checked=p-1,first_excluded_p=p,exclusion_reason=reason,positive_bound_cases=positive,best=serial(local)))
  print(json.dumps(dict(q=q,stop_p=p,reason=reason,best_p=local['p'] if local else None,best_c=float(local['score']) if local else None,elapsed=round(time.perf_counter()-start,3))),flush=True)
 result=dict(cap_bits=capbits,family='balanced tensor-vector odd amplification',scope='Exact optimization of weighted finite kernel bounds, not actual unknown response.',parameters_checked=checked,theta_evaluations=len(cache),first_infeasible_q=q,by_q=by_q,best=serial(best),seconds=time.perf_counter()-start)
 Path(__file__).with_name(f'finite_weighted_optimization_{capbits}.json').write_text(json.dumps(result,indent=2)+'\n')
 print('BEST',json.dumps({k:v for k,v in serial(best).items()if k in ['p','q','a','degree_bits','score_float','gamma_float','tau_float']}),flush=True)
 print('SECONDS',result['seconds'])
if __name__=='__main__':main()

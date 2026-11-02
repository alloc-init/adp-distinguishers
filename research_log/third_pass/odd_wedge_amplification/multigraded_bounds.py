"""Exact finite bounds for products of central exterior testers.
Q odd auxiliary factors; equal A minimizes leading degree for fixed error.
"""
from finite_amplifier_bounds import parameters,decimal_bound
from fractions import Fraction as F
import json,time

def bounds(p,Q,A,delta,theta):
 m=2*p+1;M=5*m
 em=F(2*m*(m+1)*Q,A);eM=F(2*M*(M+1)*Q,A)
 r=F(p+1,m)*F(A+1,2*A+1)**Q
 return 1-(1-em)*delta+r,theta+(10-theta)*eM,r,em,eM

def certificate(p,Q,c,buffer=F(11,10)):
 assert Q%2
 delta,theta=parameters(p,Q);m=2*p+1;M=5*m
 assert 4*(1-delta+F(p+1,m*2**Q))+c*theta-(4+6*c)<0
 def margin(A):
  g,t,*_=bounds(p,Q,A,delta,theta)
  return 4*g+c*t-(4+6*c)
 lo=M;hi=lo
 while margin(hi)>=0:hi*=2
 while hi-lo>1:
  mid=(lo+hi)//2
  if margin(mid)<0:hi=mid
  else:lo=mid
 A=(hi*buffer.numerator+buffer.denominator-1)//buffer.denominator
 g,t,r,em,eM=bounds(p,Q,A,delta,theta);J=4*g+c*t-(4+6*c);degree=m*(2*A+1)**Q-1
 assert J<0 and A>=M
 return dict(p=p,Q=Q,c=str(c),A=A,smallest_A_for_this_bound=hi,block_dimension=2*A+1,m=m,
             delta=str(delta),theta=str(theta),eta_scalar=str(em),eta_padding=str(eM),
             curve_rank_ratio=str(r),gamma_ratio_upper=str(g),tau_ratio_upper=str(t),normalized_margin_upper=str(J),
             gamma_ratio_upper_decimal=decimal_bound(g,up=True),tau_ratio_upper_decimal=decimal_bound(t,up=True),
             normalized_margin_upper_decimal=decimal_bound(J,up=True),necessary_c_lower_decimal=decimal_bound(4*(1-g)/(t-6)),
             degree_bound=str(degree),degree_bits=degree.bit_length(),below_2_240=degree<2**240,below_2_256=degree<2**256)

if __name__=='__main__':
 st=time.perf_counter();rows=[]
 for p,Q,c in [(50,5,F(3)),(200,5,F(4)),(300,5,F(5)),(200,7,F(6))]:
  r=certificate(p,Q,c);rows.append(r)
  print(json.dumps({key:r[key] for key in ['p','Q','c','A','degree_bits','gamma_ratio_upper_decimal','tau_ratio_upper_decimal','normalized_margin_upper_decimal','necessary_c_lower_decimal','below_2_240','below_2_256']}),flush=True)
 with open('research_log/third_pass/odd_wedge_amplification/multigraded_bounds.json','w') as f:json.dump(dict(seconds=time.perf_counter()-st,rows=rows),f,indent=2)

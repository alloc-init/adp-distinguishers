"""Degree-bounded exact polynomial identities for the all-s area-six family."""
from fractions import Fraction as F
from math import comb
import json
from rectangular_finite import scan

def psi(s):return F(s*s*(6*s-1)**2*(6*s+1)*(3*s-1),2)
def tau(s):return F(s*s*(179165*s**4-92823*s**3+6545*s*s-2937*s+770),72)
def hdim(n):return F(n*n*(n+1)**2*(n+2)*(n-1),144)
def gate(s):return 2*psi(s)-hdim(5*s-1)-hdim(6*s-2)
def positive(x):return 54964800+348900150*x+867407860*x*x+1061021599*x**3+640831400*x**4+153282311*x**5

if __name__=='__main__':
 rows=scan(3,2,list(range(1,11))+[20,100])
 for row in rows:
  s=row['s'];B=psi(s);T=tau(s);G=gate(s)
  assert B==row['psi'] and T==row['tau_upper'] and G==row['gate']
  margin=39197*4*G+31250*T-(4*39197+6*31250)*B
  assert 3*margin==positive(s-1)>0
  assert T>6*B
  M=2592*(4*G+T-10*B)-883*B
  x=s-1
  assert 2*M==2334790+15029273*x+37681678*x*x+46314477*x**3+28037430*x**4+6710148*x**5>0
 out=dict(critical_ratio='31250/39197',critical_ratio_float=31250/39197,tau_coefficients_in_s=['0','0','385/36','-979/24','6545/72','-30941/24','179165/72'],three_scaled_margin_coefficients_in_s_minus_one=[54964800,348900150,867407860,1061021599,640831400,153282311],two_scaled_one_padding_margin_coefficients_in_s_minus_one=[2334790,15029273,37681678,46314477,28037430,6710148],checked_s=[r['s'] for r in rows])
 with open('research_log/second_pass/young_and_stacked/area6_polynomial_certificate.json','w') as f:json.dump(out,f,indent=2)
 print(json.dumps(out,indent=2))

"""Rigorous symbolic upper bound for response; floats only for displayed ratios."""
from symmetric_scan import H
from fractions import Fraction as F
from math import comb
import json

def one(s,d):
 m=(s-1)*d+s
 if m<5*s:return None
 D=d+1;M=m-5*s;b=comb(m+d,d+1);u=comb(m+d-1,d)
 assert b==s*u
 delta=comb(m-s+d,d+1);G=b+u-delta
 defect=sum(H(s,j)*(comb(M+D-j-1,D-j) if M else int(j==D)) for j in range(D+1))
 upper_tau=10*b-defect
 lower_c=F(4*(b-G),upper_tau-6*b)
 return dict(s=s,d=d,m=m,gate_ratio=float(F(G,b)),tau_upper_ratio=float(F(upper_tau,b)),required_c_lower=float(lower_c))
if __name__=='__main__':
 rows=[r for s in [3,4,5,8,10,20,50,100] for d in [5,6,10,20,50,100] if (r:=one(s,d))]
 with open('research_log/pass_001/koszul_families/symmetric_finite_results.json','w') as f:json.dump(rows,f,indent=2)
 print(json.dumps(sorted(rows,key=lambda r:r['required_c_lower'],reverse=True)[:10],indent=2))

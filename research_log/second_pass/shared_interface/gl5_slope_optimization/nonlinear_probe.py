"""Exact bivariate positivity probes, variables a>=0 and h=p-a>=0."""
from fractions import Fraction as F
from itertools import product

def add(a,b):
 r=a.copy()
 for k,v in b.items():r[k]=r.get(k,F(0))+v
 return {k:v for k,v in r.items() if v}
def sc(a,c):return {k:v*c for k,v in a.items() if v*c}
def mul(a,b):
 r={}
 for (i,j),v in a.items():
  for (k,l),w in b.items():r[i+k,j+l]=r.get((i+k,j+l),F(0))+v*w
 return {k:v for k,v in r.items() if v}
def pw(a,n):
 r={(0,0):F(1)}
 for _ in range(n):r=mul(r,a)
 return r
one={(0,0):F(1)}
x={(1,0):F(1),(0,1):F(1),(0,0):F(5,2)}
y={(1,0):F(1),(0,0):F(3,2)}
A=add(pw(x,2),pw(y,2));q=mul(x,y);s=add(x,y)
U=add(pw(x,2),sc(one,-F(1,4)));W=add(pw(y,2),sc(one,-F(1,4)))
num=add(add(A,q),sc(one,-F(1,4)));eps_num=pw(num,2);eps_den=sc(mul(pw(q,2),pw(s,2)),4)
sur_num=sc(add(add(U,W),sc(one,4)),4);sur_den=mul(U,W)
# 9 surplus * (1-beta epsilon^2) -128 epsilon^2.
beta=F(17,9)
cert=add(sc(mul(sur_num,add(eps_den,sc(eps_num,-beta))),9),sc(mul(sur_den,eps_num),-128))
assert len(cert)==37 and all(v>0 for v in cert.values())
import json
from pathlib import Path
result=dict(beta=str(beta),positive_monomials=len(cert),coefficients={f"a^{i} h^{j}":str(v) for (i,j),v in sorted(cert.items())})
Path(__file__).with_name('nonlinear_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))

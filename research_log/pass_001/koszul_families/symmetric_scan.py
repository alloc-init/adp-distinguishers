"""Stacked symmetric-power family: certified response UPPER bounds.
The cokernel lower bound is proved in symmetric_family.md; equality is not claimed.
"""
from fractions import Fraction
from math import comb
import json

def dim(part,n):
    if len(part)>n: return 0
    a,b=(list(part)+[0,0])[:2]
    if n==1:return 1 if b==0 else 0
    return (a-b+1)*comb(n+a-1,a)*comb(n+b-2,b)//(a+1)

def H(s,j):
    return sum(dim((j-k+1,k+1),5)*dim(tuple(x for x in (j-k,k) if x),s) for k in range(j//2+1))

def numerator(s):
    F=Fraction
    return [F(10),20*(s-3),F(5,2)*(s-3)*(7*s-20),
        F(2,3)*(s-3)*(s-4)*(11*s-25),
        F(1,12)*(s-2)*(s-3)*(s-4)*(19*s-75),
        F(1,6)*(s-2)*(s-3)**2*(s-4)*(s-5),
        F(1,144)*(s-2)*(s-3)**2*(s-4)**2*(s-5)]

def limit(s):
    x=Fraction(1,s)
    defect=(1-x)**(3*s-6)*sum(c*x**j for j,c in enumerate(numerator(s)))
    gate=1+x-(1-x)**s
    return dict(s=s,tau_upper=float(10-defect),gamma=float(gate),required_c_lower=float(4*(1-gate)/(4-defect)))
if __name__=='__main__':
    print(json.dumps([limit(s) for s in [3,4,5,6,8,10,15,20,30,50,100]],indent=2))

"""Weighted free-module profiles motivating the finite odd-form stack search.

The canonical ranks are exact; the displayed q-dependent curve profile
is a limiting dimension calculation. This file alone supplies no finite
tester certificate and makes no generic-exactness assumption after substitution.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

def C(n,k):return comb(n,k) if 0<=k<=n else 0

def profile(s):
    h=sum(F((a-b+1)*(a+3)*(a+4)*(a+5)*(b+2)*(b+3)*(b+4),144)
          *(C(s,a)*C(s,b)-C(s,a+1)*C(s,b-1))*F(1,s)**(a+b)
          for a in range(s+1) for b in range(a+1))
    rho=1-(1+F(1,s))**(-s)
    tau=10-h/(1+F(1,s))**(5*s)
    return dict(s=s,weighted_scalar_ratio=str(rho),weighted_padding_ratio=str(tau),
                proposed_profile_ratios=[dict(q=q,curve_ratio=(1+s**(1/q))**(-q),
                    ratio=4*(1-float(rho)-(1+s**(1/q))**(-q))/(float(tau)-6))
                    for q in (1,3,5,7)])

if __name__=='__main__':
    result=dict(scope=__doc__,rows=[profile(s) for s in (1,2,3,4,5,8,10,20,100)])
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Saved nine canonical profiles; finite bounds are in ../new_quiver_families/.')

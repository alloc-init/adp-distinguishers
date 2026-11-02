"""Exact arithmetic audit of the GL5 plateau formulas, standard library only."""
from fractions import Fraction as F
import json
from pieri_scan import dim,response,scalar

def verify(p):
 q=p+2;lam=(2*p+1,2*p+1,p,0,0)
 m,n,tau=response(lam,2)
 B=F(q**4*(q*q-1)*(4*q*q-1),72)
 delta=F((q*q-1)*q**5,24)
 predicted_tau=F(q*q*(4*q*q-1)*(3*q**4+q*q+8),36)
 assert m==n==B
 assert tau==predicted_tau
 rho=scalar(lam,2);assert B-rho==delta
 image=[(2*p+2,2*p+2,p+1,0,0),(2*p+2,2*p+1,p+1,1,0),(2*p+1,2*p+1,p+1,1,1)]
 assert sum(dim(x) for x in image)==tau
 epsilon=F(B-rho,B);surplus=F(tau,B)-6
 assert epsilon==F(3*q,4*q*q-1)
 assert surplus==F(8*(q*q+2),q*q*(q*q-1))
 assert (surplus<16*epsilon**2/(1-epsilon**2))==(p>=2)
 return dict(parameter=p,psi=m,rho=rho,tau=tau,epsilon=str(epsilon),surplus=str(surplus),quadratic_coefficient=float(surplus/epsilon**2),image_dimensions=[dim(x) for x in image])

if __name__=='__main__':
 samples=[]
 for p in range(201):
  r=verify(p)
  if p in [0,1,2,3,5,10,20,50,100,200]:samples.append(r)
 with open('research_log/second_pass/young_and_stacked/gl5_plateau_results.json','w') as f:json.dump(dict(verified_parameters=201,samples=samples),f,indent=2)
 print('All 201 exact checks passed.')
 print(json.dumps(samples,indent=2))

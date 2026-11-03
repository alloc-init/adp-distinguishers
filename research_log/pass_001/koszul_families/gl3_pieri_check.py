"""Exact arithmetic audits for gl3_pieri_theorem.md. Python standard library."""
from fractions import Fraction as F
import json

def dim3(lam):
    x,y,z=(list(lam)+[0,0,0])[:3]
    return (x-y+1)*(x-z+2)*(y-z+1)//2

def parameters(a,b):
    L=a+b+3
    m=dim3((a+b+1,a)); n=dim3((a+b+1,a+1)); psi=min(m,n)
    rho=m-(a+1)*(a+2)//2
    assert rho==n-(b+1)*(b+2)//2
    h=dim3((a+b+2,a+1))+dim3((a+b+1,a+1,1))
    assert h==m+n+L
    tau=m+n+2*h
    eps=F(psi-rho,psi);surplus=F(tau,psi)-6
    assert surplus>=16*eps**2/(1-eps**2)
    assert (surplus==16*eps**2/(1-eps**2))==(a==b)
    A=min(a,b)+1; d=abs(b-a)
    N=(3*d+4)*((A+d+1)**2*(2*A+d+1)**2-(A+1)**2)-16*A*(A+d+1)*(A+1)**2
    expected=d*(12*A**4+68*A**3+108*A**2+68*A+16)+d*d*(36*A**3+130*A*A+126*A+36)+d**3*(39*A*A+78*A+34)+d**4*(18*A+16)+3*d**5
    assert N==expected
    return dict(a=a,b=b,m=m,n=n,psi=psi,rho=rho,h=h,tau=tau,epsilon=str(eps),surplus=str(surplus))

if __name__=='__main__':
    for a in range(40):
        for b in range(40):parameters(a,b)
    rows=[parameters(a,b) for a,b in [(0,0),(1,1),(2,2),(4,4),(9,9),(0,1),(1,2),(4,5),(9,10),(2,7)]]
    print('1600 exact parameter pairs verified; central equality and off-central strictness verified.')
    with open('research_log/pass_001/koszul_families/gl3_pieri_results.json','w') as f:json.dump(rows,f,indent=2)
    print(json.dumps(rows,indent=2))

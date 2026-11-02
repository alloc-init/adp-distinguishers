"""Exact GL5 slope audit; standard library only, no large matrices."""
from fractions import Fraction as F
from itertools import permutations, combinations, product
from math import comb, prod
import time,json
from pathlib import Path

def trim(a):
    a=list(map(F,a))
    while len(a)>1 and not a[-1]:a.pop()
    return a

def add(a,b):
    z=[F(0)]*max(len(a),len(b))
    for i,x in enumerate(a):z[i]+=x
    for i,x in enumerate(b):z[i]+=x
    return trim(z)

def mul(a,b):
    z=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return trim(z)

def scale(a,c):return trim([x*c for x in a])
def pw(a,n):
    z=[F(1)]
    for _ in range(n):z=mul(z,a)
    return z

def sgn(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def pdet(A):
    z=[F(0)]
    for p in permutations(range(len(A))):
        v=[F(sgn(p))]
        for i,j in enumerate(p):v=mul(v,A[i][j])
        z=add(z,v)
    return z

def moment(lo,hi,k):return scale(add(pw(hi,k+1),scale(pw(lo,k+1),-1)),F(1,k+1))
def dim(lam):
    n=len(lam)
    return prod(lam[i]-lam[j]+j-i for i in range(n) for j in range(i+1,n))//prod(j-i for i in range(n) for j in range(i+1,n))
def det(A):
    return sum(sgn(p)*prod(A[i][p[i]] for i in range(len(A))) for p in permutations(range(len(A))))
def sums(lo,hi):return [sum(x**k for x in range(lo,hi+1)) for k in (3,2,1,0)]
def delta(p,a):
    return det([sums(p+a+4,2*p+4),[(p+2)**k for k in (3,2,1,0)],sums(p-a+1,p+1),sums(0,p-a)])//12

def dimensions(p,a):
    lam=[2*p+1,p+a+1,p,p-a,0]
    nu=lam.copy();nu[2]+=1
    b=dim(lam);assert b==dim(nu)
    tau=0
    for s in combinations([0,1,3,4],2):
        pi=nu.copy()
        for i in s:pi[i]+=1
        if all(pi[i]>=pi[i+1] for i in range(4)):tau+=dim(pi)
    return b,tau,delta(p,a)

def main():
    start=time.perf_counter()
    mat=[[moment([1,1],[2],k) for k in (3,2,1,0)],[[F(1)]]*4,[moment([1,-1],[1],k) for k in (3,2,1,0)],[moment([0],[1,-1],k) for k in (3,2,1,0)]]
    integral=pdet(mat)
    predicted=scale(mul(mul(pw([0,1],2),pw([1,-1],2)),mul([1,1],[1,1,1])),F(1,12))
    assert integral==predicted
    direct_checks=0
    for p in range(1,14):
        for a in range(0,p+1):
            lam=[2*p+1,p+a+1,p,p-a,0]
            direct=sum(dim(mu) for mu in product(range(lam[1],lam[0]+1),[p],range(lam[3],p+1),range(lam[4],lam[3]+1)))
            assert delta(p,a)==direct,(p,a,delta(p,a),direct)
            direct_checks+=1
    formula_checks=0
    for p in range(0,51):
        for a in range(0,p+1):
            b,tau,de=dimensions(p,a)
            x=F(2*p+5,2);y=F(2*a+3,2);U=x*x-F(1,4);W=y*y-F(1,4)
            assert F(de,b)==(x*x+x*y+y*y-F(1,4))/(2*x*y*(x+y))
            assert F(tau,b)-6==4*(U+W+4)/(U*W)
            assert (F(tau,b)-6)/(F(de,b)**2)>F(128,9)
            formula_checks+=1
    rows=[]
    for t in [F(1,10),F(1,4),F(1,2),F(3,4),F(9,10),F(1)]:
        c=(t*t+t+1)/(2*t*(t+1));limit=4*(1+1/(t*t))/(c*c)
        for p in (100,1000,10000):
            a=int(t*p);b,tau,de=dimensions(p,a)
            eps=F(de,b);surplus=F(tau,b)-6
            rows.append(dict(p=p,a=a,t=str(t),c_limit=float(c),p_epsilon=float(p*eps),quadratic_limit=float(limit),quadratic_ratio=float(surplus/(eps*eps))))
    result=dict(integral_polynomial=[str(x) for x in integral],branching_checks=direct_checks,finite_formula_checks=formula_checks,rows=rows,seconds=time.perf_counter()-start)
    Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()

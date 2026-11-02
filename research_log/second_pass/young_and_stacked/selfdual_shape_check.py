"""Exact branching determinant checks for self-dual central-cell shapes.
No matrix rank is inferred from these arithmetic checks.
"""
from fractions import Fraction as F
from math import prod,comb,factorial
from itertools import product
from higher_plateau_check import dim
import time,json

def moments(n,maxdegree):
    if n<0:return [0]*(maxdegree+1)
    out=[]
    for d in range(maxdegree+1):
        t=(n+1)**(d+1)-sum(comb(d+1,j)*out[j] for j in range(d))
        assert t%(d+1)==0
        out.append(t//(d+1))
    return out

def det(M):
    a=[[F(x) for x in row] for row in M];out=F(1);n=len(a)
    for j in range(n):
        i=next((i for i in range(j,n) if a[i][j]),None)
        if i is None:return 0
        if i!=j:a[i],a[j]=a[j],a[i];out=-out
        pivot=a[j][j];out*=pivot
        for c in range(j,n):a[j][c]/=pivot
        for r in range(j+1,n):
            v=a[r][j]
            for c in range(j+1,n):a[r][c]-=v*a[j][c]
    assert out.denominator==1
    return int(out)

def missing(la,row):
    d=len(la)-1;M=[]
    for i in range(d):
        lo,hi=la[i+1],la[i]
        if i==row-1:lo=hi=la[row]
        lo+=d-i-1;hi+=d-i-1
        A=moments(hi,d-1);B=moments(lo-1,d-1)
        M.append([A[j]-B[j] for j in range(d-1,-1,-1)])
    a=det(M);b=prod(factorial(j) for j in range(1,d))
    assert a%b==0
    return a//b

def shape(slopes,p):
    a=[int(c*p) for c in slopes];k=len(a);P=max(a)
    return tuple(P+1+x for x in a)+(P,)+tuple(P-x for x in reversed(a))

def laplace_c(slopes):
    x=[1/F(c) for c in slopes]
    assert len(set(x))==len(x)
    return sum((x[i]**(2*len(x)-1)/prod(x[i]**2-x[j]**2 for j in range(len(x)) if j!=i) for i in range(len(x))),F(0))/2

if __name__=='__main__':
    st=time.perf_counter();checks=0;rows=[]
    for k in range(1,4):
        la=shape(list(range(k,0,-1)),1)
        fixed=k-1
        intervals=[range(la[i+1],la[i]+1) if i!=fixed else [la[k]] for i in range(2*k)]
        naive=sum(dim(al) for al in product(*intervals))
        assert naive==missing(la,k);checks+=1
    for slopes in [[1],[2,1],[3,2,1],[4,3,2,1],[5,4,3,2,1],[6,5,4,3,2,1],[7,3,2],[9,8,2,1]]:
        k=len(slopes);c=laplace_c(slopes);S=sum((1/F(t)**2 for t in slopes),F(0));A=4*S/c**2
        plateau=F(4*16**k,k*comb(2*k,k)**2)
        assert A>=plateau
        for p in [10,100,1000]:
            la=shape(slopes,p);B=dim(la);delta=missing(la,k)
            rows.append(dict(slopes=slopes,p=p,psi=B,delta=delta,p_epsilon=float(F(p*delta,B)),scalar_limit=str(c),scalar_limit_float=float(c),coefficient=str(A),coefficient_float=float(A),plateau_coefficient=str(plateau)))
    out=dict(seconds=time.perf_counter()-st,naive_calibrations=checks,rows=rows)
    with open('research_log/second_pass/young_and_stacked/selfdual_shape_results.json','w') as f:json.dump(out,f,indent=2)
    print(json.dumps(dict(seconds=out['seconds'],samples=[r for r in rows if r['p']==1000]),indent=2))

"""Exact Weyl/branching arithmetic for the higher plateau proof.
This does not test the geometric cohomology argument or infer actual ranks
from a character upper bound. k=1,2 have known exact response; k=3 uses the
separately derived cohomological correction formula recorded in the note.
"""
from fractions import Fraction as Q
from math import prod,comb,pi
import json,time

def dim(lam,n=None):
    if n is None:n=len(lam)
    la=tuple(lam)+(0,)*(n-len(lam))
    a=prod(la[i]-la[j]+j-i for i in range(n) for j in range(i+1,n))
    b=prod(j-i for i in range(n) for j in range(i+1,n))
    assert a%b==0
    return a//b

def sizes(k,p):
    la=(2*p+1,)*k+(p,)+(0,)*k
    nu=(2*p+1,)*k+(p+1,)+(0,)*k
    B=dim(la); assert B==dim(nu)
    delta=sum(dim((2*p+1,)*(k-1)+(p,v)+(0,)*(k-1)) for v in range(p+1))
    if k==1:assert delta==(p+1)*(p+2)//2
    if k==2:assert Q(delta,B)==Q(3*(p+2),4*(p+2)**2-1)
    return B,delta

def euler_ratio(k,p):
    R=lambda a:prod((1-Q(a,(p+j)*(p+j+1)) for j in range(1,k+1)),start=Q(1))
    B=dim((2*p+1,)*k+(p,)+(0,)*k)
    for t,a in [(-1,2),(-2,6)]:
        assert Q(dim((2*p+1,)*k+(p+t,)+(0,)*k),B)==R(a)
    ans=10-5*R(2)+R(6)
    if k==1:assert ans-6==Q(4,(p+1)*(p+2))
    if k==2:
        q=p+2
        assert ans-6==Q(8*(q*q+2),q*q*(q*q-1))
    return ans

def gl7_correction(p):
    a=2*p+2
    return sum((p-j+1)*dim((a,a,a-j),5) for j in range(p+1))

if __name__=='__main__':
    st=time.perf_counter();rows=[]
    for k in range(1,9):
        c=Q(k*comb(2*k,k),4**k); A=Q(4*16**k,k*comb(2*k,k)**2)
        for p in [2,10,100,1000]:
            B,delta=sizes(k,p);eps=Q(delta,B);eu=euler_ratio(k,p)
            correction=gl7_correction(p) if k==3 else (0 if k<3 else None)
            tau=int(eu*B)-correction if correction is not None else None
            if tau is not None:assert (eu*B).denominator==1 and tau>=6*B
            rows.append(dict(k=k,p=p,psi=B,delta=delta,p_epsilon=float(p*eps),scalar_limit=str(c),
                             euler_surplus=float(eu-6),p2_euler_surplus=float(p*p*(eu-6)),
                             predicted_quadratic_limit=str(A),predicted_quadratic_limit_float=float(A),
                             cohomological_correction=correction,actual_tau=tau,
                             actual_quadratic_ratio=float((Q(tau,B)-6)/eps**2) if tau is not None else None))
    out=dict(seconds=time.perf_counter()-st,scope='Arithmetic checks, not a substitute for the geometric proof.',
             limiting_coefficient=4*pi,rows=rows)
    with open('research_log/second_pass/young_and_stacked/higher_plateau_results.json','w') as f:json.dump(out,f,indent=2)
    print(json.dumps(dict(seconds=out['seconds'],limits=[(r['k'],r['predicted_quadratic_limit_float'],r['p_epsilon'],r['p2_euler_surplus'],r['actual_quadratic_ratio']) for r in rows if r['p']==1000]),indent=2))

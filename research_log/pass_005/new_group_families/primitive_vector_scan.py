"""Exact finite upper certificates for primitive symplectic vector stacks.

Uses the ordinary exterior row-stack Casimir rank polynomial and the
rigorous quotient inequality tau_A(a)<=tau_E(a)-tau_E(a-2).
"""
from functools import lru_cache
from fractions import Fraction
from math import comb
from pathlib import Path
from time import perf_counter
import argparse
import json


def C(n,k):return comb(n,k) if 0<=k<=n else 0
def P(N,k):return C(N,k)-C(N,k-2) if k>=0 else 0


@lru_cache(maxsize=None)
def kappa(s,degree):
    out=[0]*(degree+1)
    for a in range(min(s,degree)+1):
        for b in range(min(a,degree-a)+1):
            e=(a-b+1)*(a+3)*(a+4)*(a+5)*(b+2)*(b+3)*(b+4)//144
            f=C(s,a)*C(s,b)-C(s,a+1)*C(s,b-1)
            out[a+b]+=e*f
    return tuple(out)


def one(N,a,s):
    if s<2 or 5*s>N:return None
    A=P(N,a);B=P(N,a+1);source=s*A;b=min(source,B)
    if max(source,B)>2**64:return None
    r=P(N-1,a)
    rho=B-max(0,P(N-s,a+1))
    gamma=rho+r
    kk=kappa(s,a+1)
    cok=sum(v*P(N-5*s,a+1-i) for i,v in enumerate(kk))
    tau=10*B-cok
    tau=min(tau,10*b)
    if gamma>=b:return None
    denominator=tau-6*b
    c=Fraction(4*(b-gamma),denominator) if denominator>0 else None
    return dict(N=N,a=a,s=s,source=source,target=B,b=b,r=r,rho=rho,
                gamma=gamma,tau_upper=tau,padding_exact=(2*a<=N-5*s),
                necessary_c=str(c) if c is not None else 'unbounded',
                decimal=float(c) if c is not None else float('inf'))


def run(maxN):
    start=perf_counter();items=[];count=0
    for N in range(6,maxN+1,2):
        # P(72,36)>2^64; primitive dimensions at any k>=36, N>=2k
        # are at least that large. Thus every admissible target has a<=34.
        for a in range(1,min(N//2,35)):
            A=P(N,a);B=P(N,a+1)
            if B>2**64:continue
            s=B//A
            for candidate in sorted(set([s-1,s,s+1,s+2])):
                count+=1
                item=one(N,a,candidate)
                if item is not None:items.append(item)
    items.sort(key=lambda x:x['decimal'],reverse=True)
    exact=[x for x in items if x['padding_exact']]
    result=dict(maxN=maxN,checked=count,retained=len(items),padding_exact_count=len(exact),
                seconds=perf_counter()-start,best=items[:30],
                best_exact=exact[0] if exact else None,
                best_unresolved_padding=next((x for x in items if not x['padding_exact']),None))
    Path(__file__).with_name(f'primitive_vector_scan_{maxN}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--maxN',type=int,default=200)
    run(parser.parse_args().maxN)

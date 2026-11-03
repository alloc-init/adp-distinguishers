"""Exact diagonal-coefficient witnesses for odd rectangular Schur testers.

This scans finite sufficient upper-response bounds, not actual generic ranks.
All arithmetic is integral/rational; no tester matrices are constructed.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod
from pathlib import Path
import json, time


def C(n,k):
    return comb(n,k) if 0 <= k <= n else 0


@lru_cache(None)
def rectangle(n,k,q):
    if k < 0 or k > n:
        return 0
    z=prod((F(q+j-i,j-i) for i in range(k) for j in range(k,n)),start=F(1))
    assert z.denominator==1
    return int(z)


def middle_characters(n,q):
    """det^d multiplicities in (direct_sum_{r=1}^{q-1} Lambda^r W)^l.

    Exterior Cauchy gives det^k multiplicities rectangle(l,k,q) in
    (Lambda W)^tensor l. Remove empty/full rows by binomial inversion.
    """
    rows=[[1]]
    for ell in range(1,n+1):
        row=[]
        for k in range(ell+1):
            z=rectangle(ell,k,q)
            for j in range(ell):
                z-=C(ell,j)*sum(h*C(ell-j,k-d) for d,h in enumerate(rows[j]))
            assert z >= 0,(ell,k,q,z)
            if k*q < ell or k*q > ell*(q-1):
                assert z==0
            row.append(z)
        rows.append(row)
    return rows


def diagonal_product_rank(n,k,q,s,rows):
    if s > n or k < 0 or k+s > n:
        return 0
    return sum(C(n,ell)*h*C(n-ell-s,k-d)
               for ell in range(n-s+1)
               for d,h in enumerate(rows[ell]))


def bounds(a,q):
    n=2*a+1;b=rectangle(n,a,q);r=rectangle(n-1,a,q)
    rows=middle_characters(n,q)
    prev=rectangle(n,a-1,q)
    scalar_witness=diagonal_product_rank(n,a-1,q,1,rows)
    prior=max(prev//2+1,scalar_witness)
    gate=b-prior+r
    h={}
    for j in (3,4,5):
        k=a-j
        direct=diagonal_product_rank(n,k,q,5,rows)
        left=rectangle(n,k,q)
        right=rectangle(n,a-(4-j),q)
        numerator=max(left+right-b,0)
        sylvester=(numerator+31)//32
        h[j]=max(direct,sylvester)
    tau=10*b-50*h[3]-40*h[4]-10*h[5]
    assert tau>=0
    deficit=b-gate
    score=F(4*deficit,tau-6*b) if deficit>0 and tau>6*b else None
    return dict(a=a,q=q,n=n,b=b,b_bits=b.bit_length(),curve_rank=r,
                previous_dimension=prev,diagonal_previous_rank=scalar_witness,
                gate_upper=gate,padding_upper=tau,
                free_product_ranks=h,gate_deficit_lower=deficit,
                ratio_lower=str(score) if score is not None else None,
                ratio_lower_float=float(score) if score is not None else None)


def main():
    start=time.perf_counter()
    calibration=[bounds(3,3),bounds(5,3)]
    calibration_seconds=time.perf_counter()-start
    print('Calibration seconds',calibration_seconds,flush=True)
    # q>=3 and a>=3 are all parameters that can improve the old 1.244...
    # threshold with this specific padding bound: a<3 has no kernel counts
    # and hence tau_upper=10b, forcing a certified ratio at most one.
    rows=[]
    for a in range(3,34):
        for q in range(3,1001,2):
            if rectangle(2*a+1,a,q)>2**64:
                break
            z=bounds(a,q);rows.append(z)
    positive=[z for z in rows if z['ratio_lower'] is not None]
    best=max(positive,key=lambda z:F(z['ratio_lower'])) if positive else None
    out=dict(scope='Exhaustive q>=3,a>=3 with b<=2^64 for this sufficient bound; q=1 is old vector family. No optimality of actual ranks claimed.',
             cap=2**64,cases=len(rows),positive_cases=len(positive),
             calibration_seconds=calibration_seconds,seconds=time.perf_counter()-start,
             best=best,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['cases','positive_cases','seconds','best']},indent=2),flush=True)

if __name__=='__main__':
    main()

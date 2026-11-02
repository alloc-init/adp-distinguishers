"""Nonrectangular SL_3-isotypic exterior sectors; exact sufficient bounds.

No ambient tester is built, and these bounds do not exclude better actual ranks.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path
import json, time


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@lru_cache(None)
def sector(n, k, mu):
    q = len(mu)
    if k < 0 or mu[0] + k > n:
        return 0
    heights = [m+k for m in mu]
    ans = F(1)
    for i, h in enumerate(heights):
        ans *= F(factorial(n+i), factorial(n+i-h)*factorial(h+q-1-i))
    ans *= prod(heights[i]-heights[j]+j-i
                for i in range(q) for j in range(i+1,q))
    assert ans.denominator == 1
    return int(ans)


def middle_characters(n, mu):
    """Multiplicity of S_(mu+d^q) W in H^tensor ell, H=Lambda^(1..q-1) W."""
    rows = []
    q, weight = len(mu), sum(mu)
    for ell in range(n+1):
        row=[]
        for k in range(max(0,ell-mu[0]+1)):
            z=sector(ell,k,mu)
            for j in range(ell):
                z-=C(ell,j)*sum(h*C(ell-j,k-d) for d,h in enumerate(rows[j]))
            assert z >= 0, (ell,k,mu,z)
            if weight+k*q < ell or weight+k*q > ell*(q-1):
                assert z == 0
            row.append(z)
        rows.append(row)
    return rows


def product_rank(n,k,mu,s,rows):
    if k < 0 or mu[0]+k+s > n:
        return 0
    return sum(C(n,ell)*h*C(n-ell-s,k-d)
               for ell in range(n-s+1)
               for d,h in enumerate(rows[ell]))


def cubic_kernel_witness(n,k,mu,rows):
    """Universal degree-three syzygies, including active modules of size 3,4.

    Projection/generation ranks are certified in every odd characteristic
    by the pivot-prime audit in canonical_projection_audit.py.
    """
    kernels={0:{},1:{},2:{},3:{3:10},4:{3:30,4:10},5:{3:50,4:40,5:10}}
    total=0
    for ell,row in enumerate(rows):
        active=n-ell; core=min(active,5); free=max(active-5,0)
        for d,h in enumerate(row):
            total+=C(n,ell)*h*sum(z*C(free,k-d-j) for j,z in kernels[core].items())
    return total


def sector_bounds(a,mu):
    n=2*a+mu[0]+1
    B=sector(n,a,mu); r=sector(n-1,a,mu)
    rows=middle_characters(n,mu)
    previous=sector(n,a-1,mu)
    diagonal=product_rank(n,a-1,mu,1,rows)
    # Strict scalar/nc theorem at previous, rectangular source dimension.
    prior=max(previous//2+1 if previous else 0,diagonal)
    gate=B-prior+r
    h={}
    for j in (3,4,5):
        left=sector(n,a-j,mu)
        right=sector(n,a-(4-j),mu)
        sylvester=(max(left+right-B,0)+31)//32
        h[j]=max(product_rank(n,a-j,mu,5,rows),sylvester)
    tau=10*B-50*h[3]-40*h[4]-10*h[5]
    cubic_kernel=cubic_kernel_witness(n,a,mu,rows)
    cubic_tau=10*B-cubic_kernel
    assert cubic_tau<=tau
    score=F(4*(B-gate),tau-6*B) if B>gate and tau>6*B else None
    cubic_score=F(4*(B-gate),cubic_tau-6*B) if B>gate and cubic_tau>6*B else None
    return dict(a=a,b=mu[0]//2,mu=mu,n=n,size=B,size_bits=B.bit_length(),
                marked_rank=r,previous_dimension=previous,
                diagonal_previous_rank=diagonal,gate_upper=gate,
                padding_upper=tau,product_rank_lower=h,
                ratio=str(score) if score else None,
                ratio_float=float(score) if score else None,
                cubic_padding_upper=cubic_tau,
                cubic_ratio=str(cubic_score) if cubic_score else None,
                cubic_ratio_float=float(cubic_score) if cubic_score else None)


def bounds(a,b):
    return sector_bounds(a,(2*b,b,0))


def main():
    start=time.perf_counter()
    calibration=[bounds(3,0),bounds(3,2)]
    print('Calibration seconds',time.perf_counter()-start,flush=True)
    rows=[]
    # The central column has height (n-1)/2, so Weyl's dimension
    # formula gives size >= C(n,(n-1)/2). Thus n<=67, a+b<=33.
    for a in range(34):
        for b in range(34-a):
            if sector(2*a+2*b+1,a,(2*b,b,0)) > 2**64:
                continue
            rows.append(bounds(a,b))
    positive=[z for z in rows if z['ratio']]
    best=max(positive,key=lambda z:F(z['ratio']))
    new=[z for z in positive if z['b']]
    out=dict(scope='All a,b>=0 in SL_3 self-dual sectors mu=(2b,b,0), size<=2^64. Bounds only; no rank exclusion.',
             cases=len(rows),positive_cases=len(positive),seconds=time.perf_counter()-start,
             best=best,best_nonrectangular=max(new,key=lambda z:F(z['ratio'])),
             best_cubic=max(rows,key=lambda z:F(z['cubic_ratio'] or 0)),
             best_nonrectangular_cubic=max([z for z in rows if z['b']],key=lambda z:F(z['cubic_ratio'] or 0)),rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k != 'rows'},indent=2))


if __name__ == '__main__':
    main()

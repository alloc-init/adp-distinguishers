"""Finite upper-response certificates for compressed rectangular odd-form stacks.

Uses already proved free-module product witnesses. No ambient matrices built.
The finite scan is explicitly restricted to near-balanced shapes and n<=100.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import argparse,json,sys,time

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research_log/fourth_pass/finite_odd_forms'))
from pooled_volume_bounds import pooled_polynomial
from finite_witness_bounds import C,mul,coefficient


def dim_schur(n,partition):
    if len(partition)>n:return 0
    p=list(partition)+[0]*(n-len(partition));out=F(1)
    for i in range(n):
        for j in range(i+1,n):out*=F(p[i]-p[j]+j-i,j-i)
    assert out.denominator==1
    return out.numerator


@lru_cache(None)
def cokernel(s,j):
    out=0
    for a in range(s+1):
        b=j-a
        if 0<=b<=a:
            out+=dim_schur(5,[a+1,b+1])*dim_schur(s,[2]*b+[1]*(a-b))
    return out


@lru_cache(None)
def kernels(s,padding):
    count=5*s if padding else s
    if padding:return tuple(max(0,10*s*C(count,j)-10*C(count,j+1)+cokernel(s,j+1)) for j in range(count+1))
    return tuple(s*C(s,j)-C(s,j+1) for j in range(s+1))


@lru_cache(None)
def product_ranks(n,q,factors):
    blocks,rem=divmod(n,q)
    pooled=mul(pooled_polynomial(q,blocks,factors),[C(rem,i) for i in range(rem+1)])
    out=[]
    for k in range(n+1):
        values=[coefficient(pooled,k)]
        # Common symplectic form, with one unused coordinate if necessary.
        if n>=factors:
            spare=(n-factors)%2;w=n-factors-spare
            values.append(sum(C(spare,l)*min(C(w,k-l),C(w,k-l+factors*(q-1))) for l in range(spare+1)))
        dims=[C(n,k+i*q) for i in range(factors+1)]
        nc=max(0,sum(min(dims[i],dims[i+1]) for i in range(factors))-sum(dims[1:-1]))
        values.append((nc+2**factors-1)//2**factors)
        out.append(max(values))
    return tuple(out)


def one(n,a,q,s):
    A=s*C(n,a);B=C(n,a+q);b=min(A,B);r=C(n-q,a)
    sk=kernels(s,False);pk=kernels(s,True)
    sr=product_ranks(n,q,s);pr=product_ranks(n,q,5*s)
    hs=[sr[a-j*q] if 0<=a-j*q<=n else 0 for j in range(s+1)]
    hp=[pr[a-j*q] if 0<=a-j*q<=n else 0 for j in range(5*s+1)]
    rho=min(b,A-sum(x*y for x,y in zip(sk,hs)))
    tau=min(10*b,10*A-sum(x*y for x,y in zip(pk,hp)))
    gamma=min(2*b,rho+r)
    assert 0<=rho<=b and 0<=tau<=10*b
    score=F(4*(b-gamma),tau-6*b) if tau>6*b else None
    return dict(n=n,a=a,q=q,s=s,source=A,target=B,b=b,curve_rank_upper=r,
                scalar_upper=rho,gate_upper=gamma,tau_upper=tau,
                gate_ratio=float(F(gamma,b)),tau_ratio=float(F(tau,b)),
                score=str(score) if score is not None else None,
                score_float=float(score) if score is not None else None,
                scalar_product_ranks=hs,padding_product_ranks=hp)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');args=ap.parse_args()
    start=time.perf_counter();rows=[];cap=2**(24 if args.calibrate else 64)
    for q in [3,5]:
        for s in [2,3,4,5]:
            for n in range(2*q+1,101):
                for a in range(q,n-q+1):
                    A=s*C(n,a);B=C(n,a+q)
                    if max(A,B)>cap or min(A,B)*2<max(A,B):continue
                    rows.append(one(n,a,q,s))
    good=[r for r in rows if r['score'] is not None]
    best=max(good,key=lambda r:F(r['score'])) if good else None
    byfamily=[]
    for q in [3,5]:
        for s in [2,3,4,5]:
            rs=[r for r in good if r['q']==q and r['s']==s]
            if rs:byfamily.append(max(rs,key=lambda r:F(r['score'])))
    out=dict(scope='n<=100,q in {3,5},s in {2,3,4,5},a>=q,source/target between1/2 and2; both dimensions<=cap. Free-product certificate only.',
             cap=cap,cases=len(rows),seconds=time.perf_counter()-start,best=best,byfamily=byfamily,rows=rows)
    suffix='stacked_odd_forms_calibration.json' if args.calibrate else 'stacked_odd_forms_bounds.json'
    Path(__file__).with_name(suffix).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(cases=len(rows),seconds=out['seconds'],best=best,byfamily=byfamily),indent=2))

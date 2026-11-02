"""Exact product witnesses with every form using the same volume blocks.
This extends, and does not overwrite, the earlier finite-witness scan.
"""
from finite_witness_bounds import C, mul, coefficient, free_generator_polynomial, bounds
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import json,time

@lru_cache(None)
def pooled_polynomial(q,blocks,s):
    if s>blocks:return (0,)
    H=[C(q,j) if 0<j<q else 0 for j in range(q+1)]
    hp=[1];result=[0]*(q*blocks+1)
    for ell in range(blocks-s+1):
        t=blocks-ell-s
        active=[0]*(q*t+1)
        for j in range(t+1):active[q*j]=C(t,j)
        part=mul(hp,active)
        for k,v in enumerate(part):result[k]+=C(blocks,ell)*v
        hp=mul(hp,H)
    if s==1:
        assert tuple(result)==free_generator_polynomial(q,blocks)
    return tuple(result)

def one(q,a):
    old=bounds(q,a,True);n=2*a+q;b,rem=divmod(n,q)
    poly=mul(pooled_polynomial(q,b,5),[C(rem,j) for j in range(rem+1)])
    h={j:max(old['product_ranks_lower'][j],coefficient(poly,a-j*q)) for j in range(6)}
    B=old['matrix_size'];G=old['gate_upper'];tau=10*B-50*h[3]-40*h[4]-10*h[5]
    assert 0<=tau<=old['tau_upper']
    score=F(4*(B-G),tau-6*B) if tau>6*B else None
    return dict(q=q,a=a,n=n,matrix_size=B,matrix_size_bits=B.bit_length(),
                curve_rank=old['curve_rank'],scalar_upper=old['scalar_upper'],
                gate_upper=G,tau_upper=tau,old_tau_upper=old['tau_upper'],
                pooled_ranks={j:coefficient(poly,a-j*q) for j in range(6)},product_ranks_lower=h,
                gate_ratio_float=float(F(G,B)),tau_ratio_float=float(F(tau,B)),
                certified_ratio=str(score) if score is not None else None,
                certified_ratio_float=float(score) if score is not None else None)

def main():
    start=time.perf_counter()
    for q in (1,3,5):
        for b in range(1,10):pooled_polynomial(q,b,1)
    rows=[];q=3
    while C(3*q,q)<=2**64:
        a=q
        while C(2*a+q,a)<=2**64:
            rows.append(one(q,a));a+=1
        q+=2
    best=max((r for r in rows if r['certified_ratio'] is not None),key=lambda r:F(r['certified_ratio']))
    result=dict(scope='Rigorous upper-response certificates from explicit pooled-volume product lower witnesses. No exclusion of actual tester ranks.',
                cap=2**64,cases=len(rows),seconds=time.perf_counter()-start,best=best,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(cases=len(rows),seconds=result['seconds'],best=best),indent=2))
if __name__=='__main__':main()

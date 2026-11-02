"""Independent sparse wedge checks for finite odd-form witness formulas."""
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import json, sys, time
from diagonal_witness_check import sparse_rank
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'finite_odd_forms'))
from finite_witness_bounds import free_generator_polynomial,symplectic_witness,mul,C


def masks(n,k):
    return [sum(1<<i for i in I) for I in combinations(range(n),k)]


def action_columns(form,n,k,prime):
    out=[]
    for source in masks(n,k):
        col={}
        for term,value in form.items():
            if term&source:continue
            inversions=sum((source&((1<<i)-1)).bit_count()
                           for i in range(n) if term>>i&1)
            value=value*(-1 if inversions%2 else 1)
            col[source|term]=(col.get(source|term,0)+value)%prime
        out.append({i:v for i,v in col.items() if v})
    return out



def wedge_forms(left,right,prime):
    out={}
    for x,a in left.items():
        for y,b in right.items():
            if x&y:continue
            inversions=sum((y&((1<<i)-1)).bit_count() for i in range(x.bit_length()) if x>>i&1)
            val=a*b*(-1 if inversions%2 else 1)
            out[x|y]=(out.get(x|y,0)+val)%prime
    return {k:v for k,v in out.items() if v}


def pooled_polynomial(q,blocks,factors):
    H=[C(q,i) if i not in (0,q) else 0 for i in range(q+1)]
    result=[0]*(q*blocks+1)
    for ell in range(blocks-factors+1):
        poly=[C(blocks-factors-ell,k) if k%q==0 else 0 for k in range(q*(blocks-factors-ell)+1)]
        # Rebuild binomial coefficients in q-spaced degrees.
        poly=[C(blocks-factors-ell,k//q) if k%q==0 else 0 for k in range(q*(blocks-factors-ell)+1)]
        for _ in range(ell):poly=mul(poly,H)
        for k,v in enumerate(poly):result[k]+=C(blocks,ell)*v
    return result


def main():
    start=time.perf_counter();rows=[]
    for n,q,s,k in [(9,3,1,2),(13,3,3,2),(17,3,5,1)]:
        power=s*(q-1)//2
        form={}
        for pairs in combinations(range((n-s)//2),power):
            term=(1<<s)-1
            for pair in pairs:term|=3<<(s+2*pair)
            form[term]=factorial(power)
        expected=symplectic_witness(n,q,s,k)
        for prime in [65521,65519]:
            observed=sparse_rank(action_columns(form,n,k,prime),prime)
            assert observed==expected
            rows.append(dict(type='symplectic',n=n,q=q,s=s,k=k,prime=prime,rank=observed))
    for q,blocks in [(3,2),(3,3),(5,2)]:
        n=q*blocks
        form={((1<<q)-1)<<(q*i):1 for i in range(blocks)}
        expected=free_generator_polynomial(q,blocks)
        for k in range(n+1):
            rank=sparse_rank(action_columns(form,n,k,65521),65521)
            assert rank==expected[k]
            rows.append(dict(type='disjoint_volumes',n=n,q=q,blocks=blocks,k=k,prime=65521,rank=rank))
    for q,blocks,factors in [(3,3,2),(3,3,3),(3,4,2),(3,4,3),(5,2,2)]:
        n=q*blocks;form={0:1}
        for i in range(factors):
            phi={((1<<q)-1)<<(q*r):pow(r+1,i,65521) for r in range(blocks)}
            form=wedge_forms(form,phi,65521)
        expected=pooled_polynomial(q,blocks,factors)
        for k in range(n-factors*q+1):
            observed=sparse_rank(action_columns(form,n,k,65521),65521)
            assert observed==expected[k],(q,blocks,factors,k,observed,expected[k])
            rows.append(dict(type='pooled_volumes',n=n,q=q,blocks=blocks,s=factors,k=k,prime=65521,rank=observed))
    data=dict(seconds=time.perf_counter()-start,cases=len(rows),checks=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(dict(seconds=data['seconds'],cases=data['cases'])))

if __name__=='__main__':main()

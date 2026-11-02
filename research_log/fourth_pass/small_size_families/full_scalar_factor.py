"""Exact finite formulas and small padding-map checks; no large tester matrices.

Run from any directory with Python 3. Uses only the standard library.
Modular sample ranks are lower certificates; the note proves matching upper ranks.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
import json


def rank_mod(a, prime):
    a=[row[:] for row in a]; nr=len(a); nc=len(a[0]); rank=0
    for j in range(nc):
        pivot=next((i for i in range(rank,nr) if a[i][j]%prime),None)
        if pivot is None: continue
        a[rank],a[pivot]=a[pivot],a[rank]
        inv=pow(a[rank][j]%prime,-1,prime)
        a[rank]=[(v*inv)%prime for v in a[rank]]
        for i in range(rank+1,nr):
            c=a[i][j]%prime
            if c:
                a[i]=[(x-c*y)%prime for x,y in zip(a[i],a[rank])]
        rank+=1
        if rank==nr:break
    return rank


def padding(p):
    m=2*p+1
    se=list(combinations(range(5),2)); te=list(combinations(range(5),3))
    sf=list(combinations(range(m),p)); tf=list(combinations(range(m),p+1))
    ei={v:i for i,v in enumerate(te)}; fi={v:i for i,v in enumerate(tf)}
    out=[[0]*(len(se)*len(sf)) for _ in range(len(te)*len(tf))]
    for eidx,e in enumerate(se):
        for fidx,f in enumerate(sf):
            col=eidx*len(sf)+fidx
            for i in range(min(5,m)):
                if i in e or i in f:continue
                et=tuple(sorted(e+(i,)));ft=tuple(sorted(f+(i,)))
                sign=(-1)**(sum(x<i for x in e)+sum(x<i for x in f))
                out[ei[et]*len(tf)+fi[ft]][col]+=sign
    return out


def poly_product(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out


def main():
    start=perf_counter(); cap=2**64; rows=[]
    for p in range(1,34):
        m=2*p+1; d=comb(m,p);rho=comb(m-1,p)
        if p==1:t=24
        else:
            ranks=[10,50,100,50,10,0]
            t=sum((comb(m-5,p-h) if 0<=p-h<=m-5 else 0)*v for h,v in enumerate(ranks))
            assert F(t,d)==F(5*(p+1)*(11*p*p-20*p+6),(2*p+1)*(2*p-1)*(2*p-3))
        c=F(4*(d-rho),t-6*d)
        if p>=2:assert c==F(4*p*(2*p-1)*(2*p-3),7*p**3+27*p*p-58*p+12)
        rows.append(dict(p=p,d=d,scalar_rank=rho,padding_rank=t,sufficient_c=str(c),sufficient_c_float=float(c)))
    assert comb(67,33)<=cap<comb(69,34)
    assert all(F(x['sufficient_c'])<F(y['sufficient_c']) for x,y in zip(rows[1:],rows[2:]))
    assert all(F(x['sufficient_c'])<F(12443746,10**7) for x in rows[:7])
    # Exact polynomial numerator of C_(p+1)-C_p, shifted to p=x+2.
    n=[0,12,-32,16];nn=[-4,-4,16,16]
    d=[12,-58,27,7];dd=[-12,17,48,7]
    delta=[a-b for a,b in zip(poly_product(nn,d),poly_product(n,dd))]
    shifted=[sum(delta[i]*comb(i,j)*2**(i-j) for i in range(j,len(delta))) for j in range(len(delta))]
    assert shifted==[4320,11688,11200,4536,656,0,0]
    checks=[]
    for p in [1,2]:
        matrix=padding(p)
        for prime in [2,3,101,65519,65521]:
            rank=rank_mod(matrix,prime)
            if prime>3:assert rank==rows[p-1]['padding_rank']
            if p==1:assert rank==(22 if prime==2 else 24)
            checks.append(dict(p=p,prime=prime,matrix_size=len(matrix),sampled_rank=rank))
    out=dict(scope='Exact formula and small fixed-matrix checks; no sampled upper-bound inference.',
             cap=cap,p_cutoff=33,threshold_within_cap=str(max(F(r['sufficient_c']) for r in rows)),
             rows=rows,small_checks=checks,monotonicity_positive_coefficients=shifted[:5],
             elapsed_seconds=perf_counter()-start)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['p_cutoff','threshold_within_cap','small_checks','elapsed_seconds']},indent=2))

if __name__=='__main__':main()

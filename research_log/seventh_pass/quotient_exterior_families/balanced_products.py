"""Balanced products of primitive symplectic vector maps.

Exact rank witnesses come from flat degenerations of the quadratic
relations to smaller symplectic supports. No large matrix is built.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, prod
from pathlib import Path
import json
import time

HERE=Path(__file__).resolve().parent
CAP=2**64
COEFF=30000
BAR=F(124437,100000)


def C(n,k):
    return comb(n,k) if n>=0 and 0<=k<=n else 0


def P(n,k):
    return max(0,C(n,k)-C(n,k-2)) if k>=0 else 0


def factor(d):
    N=(d+1)**2-3
    a=(d*d+d-2)//2
    B=P(N,a)
    assert B==P(N,a+1)
    return dict(d=d,N=N,a=a,B=B,r=P(N-1,a),radical_dimension=N%2)


@lru_cache(None)
def partials(q,ell):
    if ell==0:return {(0,)*q:1}
    pats=[z for z in product((0,1),repeat=q) if 0<sum(z)<q]
    out=Counter()
    for state,count in partials(q,ell-1).items():
        for z in pats:out[tuple(x+y for x,y in zip(state,z))]+=count
    return dict(out)


PAD={0:(0,),1:(6,0),2:(9,9,0),3:(10,24,10,0),
     4:(10,40,40,10,0),5:(10,50,100,50,10,0)}
KER={0:(0,),1:(0,),2:(0,),3:(0,0,0,10),4:(0,0,0,30,10),5:(0,0,0,50,40,10)}


def profile(tab,k,j):
    if k<=5:
        return tab[k][j] if 0<=j<len(tab[k]) else 0
    return sum(v*C(k-5,j-i) for i,v in enumerate(tab[5]))


def spectator(N,free,degree):
    extra=(N-free)%2
    support=N-free-extra
    return P(support,degree)+(P(support,degree-1) if extra else 0)


def degeneration(fs,offset,free):
    """Ranks on product degree a_i+offset with common free coordinate count."""
    q=len(fs)
    out=dict(source=0,target=0,scalar=0,padding=0,cubic_kernel=0)
    for k in range(free+1):
        ways=C(free,k)
        for partial,coefficient in partials(q,free-k).items():
            for j in range(-1,k+1):
                multiplicity=ways*coefficient*prod(spectator(f['N'],free,f['a']+offset-partial[i]-j)
                                                 for i,f in enumerate(fs))
                if not multiplicity:continue
                out['source']+=multiplicity*C(k,j)
                out['target']+=multiplicity*C(k,j+1)
                out['scalar']+=multiplicity*C(k-1,j)
                out['padding']+=multiplicity*profile(PAD,k,j)
                out['cubic_kernel']+=multiplicity*profile(KER,k,j)
    return out


def one(ds):
    fs=[factor(d) for d in ds]
    q=len(fs);B=prod(f['B'] for f in fs);r=prod(f['r'] for f in fs)
    m=prod(f['N'] for f in fs)
    if B>CAP or m>COEFF:return None
    free=min(ds)
    main=degeneration(fs,0,free)
    assert main['source']==main['target']==B,(ds,main,B)
    prev=prod(P(f['N'],f['a']-1) for f in fs)
    previous=degeneration(fs,-1,free+2)
    assert previous['source']==prev and previous['target']==B
    cubic=degeneration(fs,0,free+2)
    assert cubic['source']==B
    predecessor_rank=max(previous['scalar'],prev//2+1 if prev else 0)
    scalar_upper=B-predecessor_rank
    gate_upper=scalar_upper+r
    padding_upper=10*B-cubic['cubic_kernel']
    scalar_lower=max(main['scalar'],B//2+1)
    gamma_lower=scalar_lower+1
    padding_lower=max(main['padding'],6*scalar_lower)
    cubic_source_capacity=50*prod(P(f['N'],f['a']-3) for f in fs)
    cubic_only_ceiling=(F(4*B,4*B-cubic_source_capacity)
                        if cubic_source_capacity<4*B else None)
    assert main['scalar']<=scalar_upper
    assert gamma_lower<=gate_upper
    assert padding_lower<=padding_upper
    necessary=(F(4*(B-gate_upper),padding_upper-6*B)
               if B>gate_upper and padding_upper>6*B else None)
    sufficient=(F(4*(B-gamma_lower),padding_lower-6*B)
                if padding_lower>6*B else None)
    return dict(factor_parameters=list(ds),factors=fs,odd_factor_count=q,
                size=B,coefficient_dimension=m,curve_degree=m-1,mark=r,
                previous_dimension=prev,previous_scalar_lower=predecessor_rank,
                previous_diagonal_lower=previous['scalar'],
                scalar_diagonal_lower=main['scalar'],scalar_lower=scalar_lower,scalar_upper=scalar_upper,
                gate_lower=gamma_lower,gate_upper=gate_upper,
                gate_deficit_lower=max(0,B-gate_upper),
                padding_lower=padding_lower,padding_upper=padding_upper,
                cubic_kernel_lower=cubic['cubic_kernel'],
                cubic_source_capacity=cubic_source_capacity,
                cubic_only_certificate_ceiling=str(cubic_only_ceiling) if cubic_only_ceiling else None,
                necessary_ratio=str(necessary) if necessary is not None else None,
                necessary_ratio_float=float(necessary) if necessary is not None else None,
                sufficient_ratio=str(sufficient) if sufficient is not None else None,
                sufficient_ratio_float=float(sufficient) if sufficient is not None else None,
                excluded_by_current_lower_bounds=sufficient is not None and sufficient<=BAR,
                pure_rank_ratio=float(F(r,B)),
                gate_upper_ratio=float(F(gate_upper,B)),
                padding_upper_ratio=float(F(padding_upper,B)),
                padding_lower_ratio=float(F(padding_lower,B)))


def main():
    start=time.perf_counter()
    calibrated=one((4,4,4))
    calibration=time.perf_counter()-start
    print('Calibration:',calibration,flush=True)
    rows=[]
    for q in (1,3,5):
        for ds in combinations_with_replacement(tuple(range(2,8)),q):
            z=one(ds)
            if z is not None:rows.append(z)
    new=[z for z in rows if z['odd_factor_count']>=3]
    positive=[z for z in new if z['necessary_ratio'] is not None]
    result=dict(scope='All odd products of individually square vector factors modulo a maximal-rank alternating quadratic relation with coefficient dimension<=30000 and size<=2^64. Proper restrictions and nonsquare balanced products are not covered.',
                matrix_cap=CAP,coefficient_cap=COEFF,
                characteristic='prime characteristic greater than2^250',
                calibration_seconds=calibration,seconds=time.perf_counter()-start,
                all_cases=len(rows),new_product_cases=len(new),
                certified_gate_deficit_cases=len(positive),
                excluded_new_cases=sum(z['excluded_by_current_lower_bounds'] for z in new),
                cubic_only_global_certificate_ceiling=str(max(F(z['cubic_only_certificate_ceiling']) for z in new)),
                best_necessary=max(positive,key=lambda z:F(z['necessary_ratio'])) if positive else None,
                rows=rows)
    HERE.joinpath('balanced_products.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
    print('Rows:',[(x['factor_parameters'],x['necessary_ratio_float'],x['sufficient_ratio_float']) for x in rows])

if __name__=='__main__':main()

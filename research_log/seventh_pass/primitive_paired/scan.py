"""Exact finite screen for a primitive factor times complementary Koszul maps.

All rank upper bounds use universal differentials, never sampled ranks.
The DP operates on at most nine common free coordinates.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
import importlib.util
from math import comb, isqrt
from pathlib import Path
import argparse
import json
import time

HERE=Path(__file__).resolve().parent
LOG=HERE.parents[1]
CAP=2**64
COEFF=30000
BAR=F(124437,100000)

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    result=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result

base=module('balanced_products',HERE.parent/'quotient_exterior_families/balanced_products.py')
colors=module('restricted_color_padding',LOG/'sixth_pass/small_coefficient_families/restricted_color_padding.py')
pv=module('primitive_vector',LOG/'fifth_pass/new_group_families/primitive_vector_scan.py')
LOCAL=json.loads(HERE.joinpath('local_padding.json').read_text())['profiles']
site=module('primitive_three_site_gain',HERE/'three_site_gain.py')
SITE=site.d6_certificate()
C=base.C
P=base.P
factor=base.factor

@lru_cache(None)
def outer_padding(d):
    f=factor(d);N=f['N'];a=f['a'];B=f['B']
    bounds=colors.all_lower_bounds(N,a,1)
    bounds['six_scalar']=6*f['r']
    kk=pv.kappa(1,a+1)
    bounds['five_colors_quotient']=max(0,10*B-sum(v*C(N-5,a+1-i) for i,v in enumerate(kk)))
    if d>=5:
        bounds['five_colors_exact']=10*B-sum(v*(C(N-5,a+1-i)-C(N-5,a-1-i)) for i,v in enumerate(kk))
    q=5 if N%2 else 6
    M=N-q
    exact=sum(P(M,j)*(LOCAL[f'{q}:{min(M//2-j+1,q//2+1)}'][a-j]
                        if 0<=a-j<=q else 0) for j in range(M//2+1))
    bounds['active_block_exact']=exact
    assert exact>=max(bounds.values())
    return {'bounds':bounds,'lower':exact,'exact':exact,'active_dimension':q}

@lru_cache(None)
def data(n,free):
    """Preaggregate common-site occupancy independently of module degrees."""
    out=[]
    for k in range(free+1):
        ways=C(free,k)
        for u,mult in base.partials(3,free-k).items():
            for j in range(-1,k+1):
                src=C(k,j);tgt=C(k,j+1)
                scalar=C(k-1,j)
                pad=base.profile(base.PAD,k,j)
                kernel=base.profile(base.KER,k,j)
                if src or tgt or scalar or pad or kernel:
                    out.append((u,j,ways*mult,src,tgt,scalar,pad,kernel))
    return out

@lru_cache(None)
def degeneration(d,n,a,offset,free):
    f=factor(d);b=n-a-1
    degrees=(f['a']+offset,a+offset,b+offset)
    eps=(f['N']-free)%2
    support=f['N']-free-eps
    A=[P(support,k)+eps*P(support,k-1) for k in range(f['a']+2)]
    ordinary=[C(n-free,k) for k in range(n+1)]
    def get(arr,k):return arr[k] if 0<=k<len(arr) else 0
    out=dict(source=0,target=0,scalar=0,padding=0,cubic_kernel=0)
    for u,j,ways,src,tgt,scalar,pad,kernel in data(n,free):
        weight=ways*get(A,degrees[0]-u[0]-j)*get(ordinary,degrees[1]-u[1]-j)*get(ordinary,degrees[2]-u[2]-j)
        if not weight:continue
        out['source']+=weight*src
        out['target']+=weight*tgt
        out['scalar']+=weight*scalar
        out['padding']+=weight*pad
        out['cubic_kernel']+=weight*kernel
    return out


def parameters():
    for d in range(2,8):
        f=factor(d)
        for n in range(3,isqrt(COEFF//f['N'])+1):
            for a in range(1,(n-1)//2+1):
                L=C(n,a)*C(n,a+1)
                if f['B']*L<=CAP:
                    yield d,n,a


def one(d,n,a,diagonal=True):
    f=factor(d);b=n-a-1
    L=C(n,a)*C(n,a+1);B=f['B']*L
    rpair=C(n-1,a)**2;r=f['r']*rpair
    slots=f['N']*n*n
    assert B<=CAP and slots<=COEFF
    previous=P(f['N'],f['a']-1)*C(n,a-1)*C(n,b-1)
    previous_lower=previous//2+1 if previous else 0
    scalar_lower=max(B//2+1,f['r']*L)
    gate_lower=max(scalar_lower+1,f['r']*(L+rpair))
    padding_lower=outer_padding(d)['lower']*L
    cubic_kernel=0
    main={};prev={}
    if diagonal:
        free=min(d,n)
        main=degeneration(d,n,a,0,free)
        assert main['source']==main['target']==B, (d,n,a,main,B)
        prevfree=min(d+2,n)
        prev=degeneration(d,n,a,-1,prevfree)
        assert prev['source']==previous and prev['target']==B, (d,n,a,prev,previous,B)
        cubic=degeneration(d,n,a,0,prevfree)
        assert cubic['source']==B
        previous_lower=max(previous_lower,prev['scalar'])
        scalar_lower=max(scalar_lower,main['scalar'])
        gate_lower=max(gate_lower,scalar_lower+1,main['scalar']+r)
        padding_lower=max(padding_lower,main['padding'])
        cubic_kernel=cubic['cubic_kernel']
    padding_lower=max(padding_lower,6*scalar_lower)
    base_padding_lower=padding_lower
    padding_three_site_lower=None
    three_site_multiplicity=0
    if d==6:
        three_site_multiplicity=site.paired_multiplicity(n,a)
        padding_three_site_lower=outer_padding(d)['exact']*L+three_site_multiplicity*SITE['gain']
        padding_lower=max(padding_lower,padding_three_site_lower)
    scalar_upper=B-previous_lower
    gate_upper=scalar_upper+r
    padding_upper=10*B-cubic_kernel
    assert scalar_lower<=scalar_upper
    assert gate_lower<=gate_upper
    assert padding_lower<=padding_upper
    needed=(F(4*(B-gate_upper),padding_upper-6*B)
            if gate_upper<B and padding_upper>6*B else None)
    enough=(F(4*max(0,B-gate_lower),padding_lower-6*B)
            if padding_lower>6*B else F(0) if gate_lower>=B and padding_lower>=6*B else None)
    margin=4*(gate_lower-B)+BAR*(padding_lower-6*B)
    base_enough=F(4*max(0,B-gate_lower),base_padding_lower-6*B)
    base_excluded=4*(gate_lower-B)+BAR*(base_padding_lower-6*B)>=0
    return dict(d=d,N=f['N'],primitive_degree=f['a'],primitive_size=f['B'],n=n,a=a,b=b,
                size=B,paired_size=L,coefficient_dimension=slots,curve_degree=slots-1,
                mark=r,pair_mark=rpair,previous_nc_rank=previous,
                previous_scalar_lower=previous_lower,
                previous_diagonal_lower=prev.get('scalar'),
                scalar_lower=scalar_lower,scalar_upper=scalar_upper,
                scalar_diagonal_lower=main.get('scalar'),
                gate_lower=gate_lower,gate_upper=gate_upper,
                gate_product_lower=f['r']*(L+rpair),
                gate_diagonal_lower=main.get('scalar',0)+r if diagonal else None,
                padding_product_lower=outer_padding(d)['lower']*L,
                padding_diagonal_lower=main.get('padding'),
                padding_lower=padding_lower,padding_upper=padding_upper,
                base_padding_lower=base_padding_lower,
                base_sufficient_ratio=str(base_enough),base_excluded=base_excluded,
                padding_three_site_lower=padding_three_site_lower,
                three_site_multiplicity=three_site_multiplicity,
                cubic_kernel_lower=cubic_kernel,
                cubic_source_capacity=50*P(f['N'],f['a']-3)*C(n,a-3)*C(n,b-3),
                gate_deficit_lower=max(0,B-gate_upper),
                necessary_ratio=str(needed) if needed is not None else None,
                necessary_ratio_float=float(needed) if needed is not None else None,
                sufficient_ratio=str(enough) if enough is not None else None,
                sufficient_ratio_float=float(enough) if enough is not None else None,
                excluded=margin>=0,
                gate_upper_ratio=float(F(gate_upper,B)),
                padding_lower_ratio=float(F(padding_lower,B)),
                padding_upper_ratio=float(F(padding_upper,B)))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--calibrate',action='store_true')
    parser.add_argument('--quick',action='store_true')
    args=parser.parse_args()
    start=time.perf_counter()
    pars=list(parameters())
    print('Cap-admissible parameters:',len(pars),dict(Counter(d for d,n,a in pars)),flush=True)
    if args.calibrate:
        checks=[(2,70,2),(4,36,3),(6,5,2),(7,3,1)]
        times=[]
        for p in checks:
            if p not in pars:continue
            t=time.perf_counter();row=one(*p)
            times.append(dict(parameters=p,seconds=time.perf_counter()-t,exclusion=row['sufficient_ratio'],gate_upper_ratio=row['gate_upper_ratio']))
        print(json.dumps(times,indent=2))
        HERE.joinpath('calibration.json').write_text(json.dumps(times,indent=2)+'\n')
        return
    rows=[]
    for i,p in enumerate(pars):
        rows.append(one(*p,diagonal=not args.quick))
        if not args.quick and i%100==99:print('Completed',i+1,'in',time.perf_counter()-start,flush=True)
    frontier=[r for r in rows if not r['excluded']]
    base_frontier=[r for r in rows if not r['base_excluded']]
    gate=[r for r in rows if r['gate_deficit_lower']]
    necessary=[r for r in rows if r['necessary_ratio'] is not None]
    result=dict(scope='One balanced primitive vector factor modulo one maximal-rank alternating quadratic, times two complementary ordinary Koszul factors; full dense coefficient space and explicit pure spanning curve.',
                matrix_cap=CAP,coefficient_cap=COEFF,screen_target=str(BAR),
                characteristic='Prime characteristic greater than 2^250',
                diagonal_certificates=not args.quick,
                count=len(rows),counts_by_d=dict(Counter(r['d'] for r in rows)),
                excluded_count=len(rows)-len(frontier),frontier_count=len(frontier),
                frontier_counts_by_d=dict(Counter(r['d'] for r in frontier)),
                base_frontier_count=len(base_frontier),
                base_smallest_frontier=min(base_frontier,key=lambda r:r['size']) if base_frontier else None,
                base_best_necessary=max(base_frontier,key=lambda r:F(r['necessary_ratio'])) if base_frontier else None,
                base_frontier_final_worst=max(base_frontier,key=lambda r:F(r['sufficient_ratio'])) if base_frontier else None,
                three_site_certificate=SITE,
                certified_gate_deficit_count=len(gate),
                frontier_certified_gate_deficit_count=sum(bool(r['gate_deficit_lower']) for r in frontier),
                smallest_frontier=min(frontier,key=lambda r:r['size']) if frontier else None,
                smallest_gate_deficit=min(gate,key=lambda r:r['size']) if gate else None,
                best_necessary=max(necessary,key=lambda r:F(r['necessary_ratio'])) if necessary else None,
                worst_sufficient=max((r for r in rows if r['sufficient_ratio'] is not None),key=lambda r:F(r['sufficient_ratio']),default=None),
                outer_padding={str(d):outer_padding(d) for d in range(2,8)},
                seconds=time.perf_counter()-start,rows=rows)
    name='quick_scan.json' if args.quick else 'scan.json'
    HERE.joinpath(name).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))

if __name__=='__main__':main()

"""Integer universal K1/K3 relations and coordinate pooled-module witnesses.

Kernel generators are computed over Q in small torus weight blocks and
checked over Z. Modular ranks apply only to their images, not identities.
"""
from itertools import combinations
from collections import defaultdict
from fractions import Fraction as F
from math import gcd,lcm,log2
from functools import lru_cache
from pathlib import Path
import json,time,argparse
from stacked_odd_forms_bounds import C,mul,coefficient,one,kernels


E3=list(combinations(range(5),3))


def weight(e,f,I):
    a=[int(i in e) for i in range(5)];b=[int(i==f) for i in range(2)]
    for h in I:a[h//2]+=1;b[h%2]+=1
    return tuple(a+b)


def differential_column(e,f,I):
    col={}
    for pos,a in enumerate(e):
        h=2*a+f
        if h in I:continue
        row=(tuple(x for x in e if x!=a),tuple(sorted(I+(h,))))
        col[row]=(-1)**(pos+sum(x<h for x in I))
    return col


def nullspace_integer(matrix,ncols,pivot_stats=None):
    a=[[F(x) for x in row] for row in matrix];nr=len(a);piv=[];r=0
    for j in range(ncols):
        z=next((i for i in range(r,nr) if a[i][j]),None)
        if z is None:continue
        a[r],a[z]=a[z],a[r];v=a[r][j]
        if pivot_stats is not None:
            pivot_stats['max_numerator']=max(pivot_stats.get('max_numerator',0),abs(v.numerator))
            pivot_stats['max_denominator']=max(pivot_stats.get('max_denominator',0),v.denominator)
        a[r]=[x/v for x in a[r]]
        for i in range(nr):
            if i!=r and a[i][j]:
                v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        piv.append(j);r+=1
        if r==nr:break
    out=[]
    for j in range(ncols):
        if j in piv:continue
        v=[F(0)]*ncols;v[j]=F(1)
        for i,c in enumerate(piv):v[c]=-a[i][j]
        den=lcm(*(x.denominator for x in v));vv=[int(x*den) for x in v]
        g=gcd(*vv);out.append([x//g for x in vv])
    return out


def generators(j):
    blocks=defaultdict(list)
    for e in E3:
        for f in range(2):
            for I in combinations(range(10),j):blocks[weight(e,f,I)].append((e,f,I))
    out=[];maxshape=[0,0]
    for basis in blocks.values():
        cols=[differential_column(*x) for x in basis]
        rows=sorted({r for c in cols for r in c});maxshape=max(maxshape,[len(rows),len(cols)])
        mat=[[c.get(r,0) for c in cols] for r in rows]
        for v in nullspace_integer(mat,len(cols)):
            rel={basis[i]:c for i,c in enumerate(v) if c}
            check=defaultdict(int)
            for x,c in rel.items():
                for y,z in differential_column(*x).items():check[y]+=c*z
            assert not any(check.values())
            out.append(rel)
    return out,maxshape


def column_span_rank(columns,prime=1009,proof_stats=None):
    # Short columns first improve the retained Hadamard bound.
    columns=sorted(columns,key=lambda c:sum(x*x for x in c.values()))
    basis={};bound=0.0;norm_product=1
    for col in columns:
        v={k:x%prime for k,x in col.items() if x%prime}
        norm=sum(x*x for x in col.values())
        while v:
            p=min(v)
            if p not in basis:
                z=pow(v[p],-1,prime);basis[p]={k:x*z%prime for k,x in v.items()}
                bound+=log2(norm)/2;norm_product*=norm
                if proof_stats is not None and norm_product<(1<<500):
                    proof_stats['safe_rank']=len(basis);proof_stats['safe_hadamard_log2']=bound
                    proof_stats['safe_squared_hadamard_bound']=norm_product
                break
            c=v[p]
            for k,x in basis[p].items():
                z=(v.get(k,0)-c*x)%prime
                if z:v[k]=z
                elif k in v:del v[k]
    return len(basis),bound


def projected_profile(gens,active):
    active=set(active);k=len(active);out=[0]*(k+1)
    grouped=defaultdict(list)
    for rel in gens:
        projected={x:c for x,c in rel.items() if set(x[2])<=active}
        if not projected:continue
        degree=len(next(iter(projected))[2]);available=sorted(active)
        for ell in range(k-degree+1):
            for R in combinations(available,ell):
                col=defaultdict(int)
                for (e,f,I),c in projected.items():
                    if set(I).intersection(R):continue
                    J=tuple(sorted(I+R));sgn=(-1)**sum(i>r for i in I for r in R)
                    col[(e,f,J)]+=c*sgn
                col={x:c for x,c in col.items() if c}
                if not col:continue
                x=next(iter(col));w=weight(*x)
                assert all(weight(*y)==w for y in col)
                grouped[(degree+ell,w)].append(col)
    maxbound=0.0;maxrank=0
    for (j,w),cols in grouped.items():
        r,bd=column_span_rank(cols);out[j]+=r;maxbound=max(maxbound,bd);maxrank=max(maxrank,r)
    return out,maxbound,maxrank


def canonical_kernel_profile():
    profile=[];maxbound=0.0
    for j in range(11):
        blocks=defaultdict(list)
        for e in E3:
            for f in range(2):
                for I in combinations(range(10),j):
                    blocks[weight(e,f,I)].append(differential_column(e,f,I))
        rank=0
        for cols in blocks.values():
            r,bd=column_span_rank(cols);rank+=r;maxbound=max(maxbound,bd)
        profile.append(20*C(10,j)-rank)
    return profile,maxbound


def run_tables(calibrate=False):
    start=time.perf_counter();g1,sh1=generators(1);g3,sh3=generators(3)
    assert len(g1)==5 and len(g3)==475
    print(json.dumps(dict(integer_generators=[len(g1),len(g3)],seconds=time.perf_counter()-start,
                         largest_kernel_block_shapes=[sh1,sh3])),flush=True)
    best={k:[0]*(k+1) for k in range(11)};patterns=[];maxbd=0.0
    for both in range(6):
        for left in range(6-both):
            for right in range(left,6-both-left):
                active=[];a=0
                for _ in range(both):active.extend([2*a,2*a+1]);a+=1
                for _ in range(left):active.append(2*a);a+=1
                for _ in range(right):active.append(2*a+1);a+=1
                k=len(active)
                if calibrate and k>4:continue
                ranks,bd,mr=projected_profile(g1+g3,active);maxbd=max(maxbd,bd)
                for j,r in enumerate(ranks):best[k][j]=max(best[k][j],r)
                patterns.append(dict(both=both,left=left,right=right,k=k,ranks=ranks,
                                     max_hadamard_log2=bd,max_weight_block_rank=mr))
    canonical,d_bound=canonical_kernel_profile()
    assert canonical==list(kernels(2,True))
    if not calibrate:assert best[10]==canonical
    return dict(best=best,patterns=patterns,max_hadamard_log2=maxbd,
                canonical_kernel_profile=canonical,differential_hadamard_log2=d_bound,
                seconds=time.perf_counter()-start,generator_counts=[len(g1),len(g3)],
                largest_kernel_block_shapes=[sh1,sh3],
                largest_generator_coefficient=max(abs(c) for rel in g1+g3 for c in rel.values()))


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');args=ap.parse_args()
    cert=run_tables(args.calibrate)
    name='stacked_cubic_calibration.json' if args.calibrate else 'stacked_cubic_relation_tables.json'
    Path(__file__).with_name(name).write_text(json.dumps(cert,indent=2)+'\n')
    print(json.dumps({k:v for k,v in cert.items() if k!='patterns'}),flush=True)

"""Small weight-block certificates for universal degree-one stack syzygies.

s=2 only. Every matrix entry is integral +/-1. All sampled ranks below
certify lower bounds on a universal syzygy map, hence generic kernel
lower bounds, not specialized tester rank upper bounds.
"""
from itertools import combinations
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from math import comb
from fractions import Fraction as F
import json,time
from stacked_odd_forms_bounds import one,kernels,C,mul,coefficient


def rank_mod(a,p=1009):
    if not a:return 0
    a=[r[:] for r in a];nr=len(a);nc=len(a[0]);r=0
    for j in range(nc):
        z=next((i for i in range(r,nr) if a[i][j]%p),None)
        if z is None:continue
        a[r],a[z]=a[z],a[r];iv=pow(a[r][j]%p,-1,p)
        a[r]=[(x*iv)%p for x in a[r]]
        for i in range(r+1,nr):
            c=a[i][j]%p
            if c:a[i]=[(x-c*y)%p for x,y in zip(a[i],a[r])]
        r+=1
        if r==nr:break
    return r


def coordinate_rank(grid,j):
    k=len(grid)
    if not 1<=j<=k:return 0,0
    blocks=defaultdict(list)
    for I in combinations(range(k),j-1):
        ec=[0]*5;fc=[1,1]
        for h in I:
            a,i=grid[h];ec[a]+=1;fc[i]+=1
        for missing in range(5):
            ebase=[a for a in range(5) if a!=missing]
            weight=tuple(ec[a]+(a!=missing) for a in range(5))+tuple(fc)
            col={}
            for h,(a,i) in enumerate(grid):
                if h in I or a==missing:continue
                et=tuple(x for x in ebase if x!=a);J=tuple(sorted(I+(h,)))
                sign=(-1)**(ebase.index(a)+i+sum(x<h for x in I))
                col[(et,1-i,J)]=sign
            blocks[weight].append(col)
    answer=0;max_rank=0
    for cols in blocks.values():
        rowkeys=sorted({v for col in cols for v in col})
        matrix=[[col.get(key,0) for col in cols] for key in rowkeys]
        r=rank_mod(matrix);answer+=r;max_rank=max(max_rank,r)
    return answer,max_rank


def tables():
    best={k:[0]*(k+1) for k in range(11)};patterns=[];largest=0
    # Row permutation and swapping the two F coordinates account for all
    # coordinate subsets of a 5-by-2 grid through these orbit representatives.
    for both in range(6):
        for left in range(6-both):
            for right in range(left,6-both-left):
                grid=[];a=0
                for _ in range(both):grid.extend([(a,0),(a,1)]);a+=1
                for _ in range(left):grid.append((a,0));a+=1
                for _ in range(right):grid.append((a,1));a+=1
                k=len(grid);ranks=[0]
                for j in range(1,k+1):
                    r,m=coordinate_rank(grid,j);ranks.append(r);largest=max(largest,m)
                    best[k][j]=max(best[k][j],r)
                patterns.append(dict(both=both,left=left,right=right,k=k,ranks=ranks))
    # At most 8 entries +/-1 per column. Every certified minor is bounded
    # by 8^(largest/2); this transfers to every characteristic >2^(3largest/2).
    assert 3*largest<512
    return dict(best=best,patterns=patterns,largest_weight_block_rank=largest,
                hadamard_log2_bound=F(3*largest,2).__str__())


def active_rank(table,k,j):
    if k<=10:return table[k][j] if 0<=j<len(table[k]) else 0
    return sum(C(k-10,l)*active_rank(table,10,j-l) for l in range(k-9))


@lru_cache(None)
def scalar_active(k,j,s=2):
    if j==0:return 0
    if k>=s:return s*C(k,j)-C(k,j+1)+C(k-s,j+1)
    return s*C(k,j)-C(k,j+1)


def pooled_rank_polynomial(n,q,table,scalar=False):
    b,rem=divmod(n,q);H=[C(q,i) if 0<i<q else 0 for i in range(q+1)]
    hp=[1];out=[0]*(n+1)
    for ell in range(b+1):
        k=b-ell;active=[0]*(q*k+1)
        for j in range(k+1):
            active[q*j]=scalar_active(k,j) if scalar else active_rank(table,k,j)
        poly=mul(hp,active)
        for j,v in enumerate(poly):out[j]+=C(b,ell)*v
        hp=mul(hp,H)
    return mul(out,[C(rem,i) for i in range(rem+1)])


if __name__=='__main__':
    start=time.perf_counter();cert=tables();table=cert['best']
    print(json.dumps({k:v for k,v in cert.items() if k!='patterns'}),flush=True)
    rows=[]
    for q in [3,5]:
        for n in range(2*q+1,101):
            pp=pooled_rank_polynomial(n,q,table);sp=pooled_rank_polynomial(n,q,table,True)
            for a in range(q,n-q+1):
                A=2*C(n,a);B=C(n,a+q)
                if max(A,B)>2**64 or max(A,B)>2*min(A,B):continue
                old=one(n,a,q,2);b=old['b'];r=old['curve_rank_upper']
                scalar_kernel=coefficient(sp,a)
                rho=min(old['scalar_upper'],A-scalar_kernel,b)
                s1=coefficient(pp,a);K=kernels(2,True)
                surplus=sum(max(0,K[j]-min(5*C(10,j-1),20*C(10,j)))*h
                            for j,h in enumerate(old['padding_product_ranks']))
                kernel=max(10*A-old['tau_upper'],s1+surplus)
                tau=min(10*b,10*A-kernel);gamma=min(2*b,rho+r)
                score=F(4*(b-gamma),tau-6*b) if tau>6*b else None
                rows.append(dict(n=n,a=a,q=q,s=2,b=b,source=A,target=B,
                    curve_rank=r,scalar_upper=rho,gate_upper=gamma,tau_upper=tau,
                    gate_ratio=float(F(gamma,b)),tau_ratio=float(F(tau,b)),
                    scalar_s1_rank=scalar_kernel,padding_s1_rank=s1,
                    free_surplus=surplus,score=str(score) if score else None,
                    score_float=float(score) if score else None))
    best=max((r for r in rows if r['score'] is not None),key=lambda r:F(r['score']))
    out=dict(scope='Rigorous universal-syzygy lower-rank witnesses; near-balanced s2 grid only.',
             certificate=cert,seconds=time.perf_counter()-start,cases=len(rows),best=best,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(seconds=out['seconds'],cases=len(rows),best=best),indent=2))

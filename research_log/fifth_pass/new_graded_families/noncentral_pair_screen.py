"""Exact diagonal witnesses for K_p tensor K_(a;n) tensor K_(n-a-1;n).

Ranks below are specialization lower bounds, including a marked-gate
specialization; they are never used as generic upper bounds.
"""
from math import comb
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json,time

CAP=2**64
BAR=F(124437,100000)  # conservative rounded-down target


def C(n,k):
    return comb(n,k) if n>=0 and 0<=k<=n else 0


@lru_cache(None)
def local_rank(m,k,u,v):
    """[x^u y^v] ((1+x)^m(1+y)^k-(1+x)^(m-k)(x+y)^k)/(1+xy)."""
    if u<0 or v<0 or u>m or v>k:return 0
    assert k<=m
    out=sum((-1)**j*C(k,v-j)*(C(m,u-j)-C(m-k,u+v-k-2*j))
            for j in range(min(u,v)+1))
    assert out>=0
    return out


def diagonal_rank(n,m,u,x_degree,particles):
    if x_degree<0 or particles<0:return 0
    out=0
    for ell in range(particles//2+1):
        k=particles-2*ell
        mult=C(n,k)*C(n-k,ell)
        if mult:
            out+=mult*local_rank(m,k,u,x_degree-ell)
    return out


def marked_gate_lower(n,a,p):
    """Mark=f_0 eta_1; mask=sum_{i>=2} f_i' eta_i, all f_i' in F_(2p)."""
    mark=C(2*p,p)*C(n-1,a)**2
    residual=0
    for u in (p,p-1):
        residual+=diagonal_rank(n-1,2*p,u,a,2*a+1)       # site1 empty
        residual+=diagonal_rank(n-1,2*p,u,a-1,2*a-1)     # site1 double
    residual+=diagonal_rank(n-1,2*p,p,a-1,2*a)           # site1 x
    residual+=diagonal_rank(n-1,2*p,p-1,a,2*a)           # site1 y
    return 2*mark+residual


def params(p,a,n):
    m=2*p+1;d=C(m,p);L=C(n,a)*C(n,a+1);N=d*L
    x=F(5*(p+1)*(11*p*p-20*p+6),(2*p+1)*(2*p-1)*(2*p-3))
    tp=x*d;assert tp.denominator==1
    beta=F((n-a)*(a+1),n*n)
    product_gate=F(p+1,2*p+1)*(1+beta)*N
    rho=diagonal_rank(n,m,p,a,2*a+1)
    preceding=diagonal_rank(n,m,p-1,a-1,2*a+1)
    mark=C(2*p,p)*C(n-1,a)**2
    direct_gate=marked_gate_lower(n,a,p) if a<p else 0
    if a<p:assert direct_gate==rho+mark
    lower=max(product_gate,rho+1,direct_gate)
    upper=N-preceding+mark
    assert lower<=upper,(p,a,n,lower,upper)
    threshold=F(4*(N-lower),tp*L-6*N)
    product_threshold=F(4*(N-product_gate),tp*L-6*N)
    cubic_kernel=int((10*d-tp)*C(n,a-3)*C(n,a+4))
    padding_upper=10*N-cubic_kernel
    adverse=F(4*(N-upper),padding_upper-6*N) if upper<N else None
    return dict(p=p,a=a,n=n,size=N,mark=mark,scalar_diagonal_lower=rho,
                preceding_diagonal_rank=preceding,gate_product_lower=str(product_gate),
                gate_diagonal_lower=direct_gate,gate_lower=str(lower),gate_upper=upper,
                padding_lower=int(tp*L),
                cubic_kernel_witness=cubic_kernel,padding_upper=padding_upper,
                certified_adverse_ratio=str(adverse) if adverse is not None else None,
                certified_adverse_ratio_float=float(adverse) if adverse is not None else None,
                exclusion_ratio=str(threshold),exclusion_ratio_float=float(threshold),
                old_product_ratio=str(product_threshold),old_product_ratio_float=float(product_threshold))


def max_n(p,a):
    d=C(2*p+1,p);lo=2*a+1
    if d*C(lo,a)*C(lo,a+1)>CAP:return None
    hi=lo*2
    while d*C(hi,a)*C(hi,a+1)<=CAP:hi*=2
    while hi>lo+1:
        mid=(lo+hi)//2
        if d*C(mid,a)*C(mid,a+1)<=CAP:lo=mid
        else:hi=mid
    return lo


def main():
    start=time.perf_counter()
    print('Calibration',params(8,1,20),flush=True)
    windows=[];best=None;survivors=[];screened=0
    for p in range(8,34):
        for a in range(1,34):
            nmax=max_n(p,a)
            if nmax is None:break
            # Product threshold is increasing in n throughout n>=2a+1.
            cp=F(4*p*(2*p-1)*(2*p-3),7*p**3+27*p*p-58*p+12)
            def old(n):
                return cp*(1-F(p+1,p)*F((n-a)*(a+1),n*n))
            if old(nmax)<=BAR:continue
            lo=2*a+1;hi=nmax
            while lo<hi:
                mid=(lo+hi)//2
                if old(mid)>BAR:hi=mid
                else:lo=mid+1
            assert a<p
            windows.append(dict(p=p,a=a,n_min=lo,n_max=nmax))
            for n in range(lo,nmax+1):
                row=params(p,a,n);screened+=1
                if best is None or F(row['exclusion_ratio'])>F(best['exclusion_ratio']):best=row
                if F(row['exclusion_ratio'])>BAR:survivors.append(row)
    groups={}
    for row in survivors:groups.setdefault((row['p'],row['a']),[]).append(row)
    surviving_windows=[]
    for (p,a),rows in groups.items():
        ranges=[]
        for row in rows:
            n=row['n']
            if ranges and n==ranges[-1][1]+1:ranges[-1][1]=n
            else:ranges.append([n,n])
        surviving_windows.append(dict(p=p,a=a,n_ranges=ranges,count=len(rows),
            first=rows[0],last=rows[-1],
            largest_exclusion=max(rows,key=lambda z:F(z['exclusion_ratio'])),
            strongest_adverse_certificate=max(rows,key=lambda z:F(z['certified_adverse_ratio'] or 0))))
    result=dict(scope='All noncentral paired candidates left by the scalar-full factor bound, p>=8 and size<=2^64; pure marks minimize the gate by rank-one degeneration, so exclusions apply to every spanning curve. a=0 is ordinary full matrices.',
                cap=CAP,target=str(BAR),windows=windows,screened=screened,
                seconds=time.perf_counter()-start,best=best,survivor_count=len(survivors),
                surviving_windows=surviving_windows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('windows','surviving_windows')},indent=2))
    print('survivors',len(survivors),flush=True)


if __name__=='__main__':main()

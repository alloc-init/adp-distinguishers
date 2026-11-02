"""Exact auxiliary scalar/padding ranks for two central vector exterior factors.
Only representation dimensions and Vandermonde convolution are computed.
The actual gate uses its proved upper bound rho+r, not an asserted equality.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
import json, sys, time
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'second_pass/young_and_stacked'))
from higher_plateau_check import dim
from plateau_exact_joint import hook_dim

def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0

def canonical_padding_kernels(p):
    m=2*p+1;s=5*m;d=comb(m,p)
    H=[[0]*(s+1) for _ in range(3)]
    # Cohomology strands can lie outside [0,s]. Include them when testing
    # cancellation, though only middle-domain degrees [0,s] are needed.
    strands=[{} for _ in range(3)]
    for h in range(3):
        v=p+h-2
        if v<0:continue
        for hi0 in combinations_with_replacement(range(v,m+1),h):
            hi=tuple(reversed(hi0))
            for lo0 in combinations_with_replacement(range(v+1),5-h):
                lo=tuple(reversed(lo0));lam=hi+(v,)+lo
                mu=tuple(x+1 for x in hi)+lo
                lt=tuple(sum(x>col for x in lam) for col in range(m))
                term=dim(mu,5)*(hook_dim(lt,m) if any(lt) else 1)
                J=s+2-sum(mu)
                strands[h][J]=strands[h].get(J,0)+term
    K=[]
    for j in range(s+1):
        z=5*choose(m,p-1)*choose(s,j-1)-choose(m,p-2)*choose(s,j-2)
        z+=strands[0].get(j,0)-strands[1].get(j,0)+strands[2].get(j,0)
        assert 0<=z<=10*d*choose(s,j)
        K.append(z)
    return K

def one(p,a,K):
    m=2*p+1;s=5*m;n=2*a+1;d=comb(m,p);B=comb(n,a);N=d*B
    assert n>=s
    scalar=sum(d*min(choose(m,j),choose(m,j+1))*choose(n-m,a-j) for j in range(m+1))
    tau=sum((10*d*choose(s,j)-K[j])*choose(n-s,a-j) for j in range(s+1))
    r=comb(2*p,p)*comb(2*a,a)
    G=scalar+r
    score=F(4*(N-G),tau-6*N) if tau>6*N else None
    return dict(p=p,a=a,n=n,psi=str(N),psi_bits=N.bit_length(),scalar_rank=str(scalar),curve_rank=str(r),gate_upper=str(G),padding_upper_characteristic_zero_rank=str(tau),gate_ratio=float(F(G,N)),padding_ratio=float(F(tau,N)),certified_necessary_ratio=str(score) if score is not None else None,certified_necessary_ratio_float=float(score) if score is not None else None)

def main():
    start=time.perf_counter();rows=[];minimum=[]
    for p in range(1,20):
        m=2*p+1;s=5*m;d=comb(m,p);amin=(s-1)//2
        Nmin=d*comb(2*amin+1,amin)
        minimum.append(dict(p=p,minimum_a=amin,minimum_N=str(Nmin),minimum_bits=Nmin.bit_length()))
        if Nmin>2**64:break
        K=canonical_padding_kernels(p)
        for a in range(amin,80):
            if d*comb(2*a+1,a)>2**64:break
            rows.append(one(p,a,K))
    best=max((z for z in rows if z['certified_necessary_ratio_float'] is not None),key=lambda z:z['certified_necessary_ratio_float'])
    result=dict(scope='Exact characteristic-zero scalar and padding ranks for n>=5m; characteristic-independent upper bounds by integral reduction. Gate is its proved rho+r upper bound. Search not an actual-rank exclusion theorem.',cap=2**64,seconds=time.perf_counter()-start,minimum_dimensions=minimum,cases=len(rows),best=best,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(cases=len(rows),seconds=result['seconds'],best=best),indent=2))
if __name__=='__main__':main()

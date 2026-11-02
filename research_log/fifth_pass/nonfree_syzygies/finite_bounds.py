"""Generic padding-kernel lower bounds from universal cubic syzygies.

Specialized ranks are used only for the polynomial syzygy map, whose
generic image is contained in the padding kernel. This distinction is
essential. Arithmetic is exact; no large tester is assembled.
"""
from pathlib import Path
from math import comb
from functools import lru_cache
from fractions import Fraction as F
import json,sys,time
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research_log/fourth_pass/finite_odd_forms'))
from pooled_volume_bounds import one as previous
from finite_witness_bounds import mul,coefficient

def C(n,k):return comb(n,k) if 0<=k<=n else 0

@lru_cache(None)
def K(active):
    if active<3:return (0,)
    if active==3:return (0,0,0,10)
    if active==4:return (0,0,0,30,10)
    return tuple(mul([0,0,0,50,40,10],[C(active-5,j) for j in range(active-4)]))

@lru_cache(None)
def pooled_kernel(q,blocks):
    H=[C(q,j) if 0<j<q else 0 for j in range(q+1)]
    hp=[1];out=[0]*(q*blocks+1)
    for ell in range(blocks+1):
        kp=K(blocks-ell);part=[0]*(q*(len(kp)-1)+1)
        for j,v in enumerate(kp):part[q*j]=v
        prod=mul(hp,part)
        for j,v in enumerate(prod):out[j]+=C(blocks,ell)*v
        hp=mul(hp,H)
    return out

def pooled_one(q,a):
    old=previous(q,a);n=2*a+q;b,r=divmod(n,q);N=old['matrix_size']
    kernel=coefficient(mul(pooled_kernel(q,b),[C(r,j) for j in range(r+1)]),a)
    # Another specialization: phi_i=v_i omega^((q-1)/2).
    # A cubic syzygy contributes omega^(3(q-1)/2); the coefficient
    # active degree j has W-source degree a-j-3(q-1).
    symp=sum(K(5)[j]*min(C(n-5,a-j-3*(q-1)),C(n-5,a-j)) for j in range(3,6)) if n>=5 else 0
    tau=min(old['tau_upper'],10*N-max(kernel,symp))
    score=F(4*(N-old['gate_upper']),tau-6*N) if tau>6*N else None
    return dict(q=q,a=a,n=n,N=str(N),N_bits=N.bit_length(),gate_upper=str(old['gate_upper']),
                pooled_syzygy_kernel=str(kernel),symplectic_syzygy_kernel=str(symp),
                tau_upper=str(tau),old_tau_upper=str(old['tau_upper']),
                gate_ratio=float(F(old['gate_upper'],N)),tau_ratio=float(F(tau,N)),
                certified_necessary_ratio=str(score) if score is not None else None,
                certified_necessary_ratio_float=float(score) if score is not None else None)

def main():
    start=time.perf_counter();rows=[];q=3
    while C(3*q,q)<=2**64:
        a=q
        while C(2*a+q,a)<=2**64:rows.append(pooled_one(q,a));a+=1
        q+=2
    best=max(rows,key=lambda z:F(z['certified_necessary_ratio']))
    result=dict(scope='Rigorous generic upper responses using polynomial universal cubic syzygies, with exact specialized lower witnesses for their image. No actual-rank exclusion.',
                characteristic='odd; symplectic option additionally characteristic greater than n',
                cap=2**64,cases=len(rows),seconds=time.perf_counter()-start,best=best,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
if __name__=='__main__':main()

"""Calibrated lower certificates for actual cubic osculating curve gates."""
from pathlib import Path
from itertools import combinations
from math import comb
from time import perf_counter
import sys,json,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research_log/third_pass/osculating_odd_forms'))
from probe import entries
sys.path.insert(0,str(ROOT/'research_log/fifth_pass/new_quiver_families'))
from transvectant_hankel_probe import rank,wedge

def one(n,seed=20261102,prime=1009,padding=False):
    t=perf_counter();a=(n-3)//2;data,shape=entries(n,3,a)
    rows,cols,degrees,values=data;N=shape[0];m=3*n-8
    rng=np.random.default_rng(seed)
    def matrix():
        v=rng.integers(0,prime,m);out=np.zeros(shape,dtype=np.int64);out[rows,cols]=values*v[degrees]%prime;return out
    y=matrix();S=list(combinations(range(n),a));T=list(combinations(range(n),a+3));F={0,1,2}
    cs=[i for i,I in enumerate(S) if F.intersection(I)]
    rs=[i for i,I in enumerate(T) if not F.issubset(I)]
    rr=comb(n-3,a);rho=rank(y,prime);gamma=2*rr+rank(y[np.ix_(rs,cs)],prime)
    # This bound assumes the upper ambient nc rank N, so certifies pass
    # without needing full nc rank: RHS grows in b.
    universal=(216*N-7*(N-rho)+35)//36
    out=dict(n=n,a=a,size=N,coefficient_dimension=m,curve_degree=m-1,curve_rank=rr,
        rho_lower_modular=rho,gamma_lower_modular=gamma,universal_padding_lower_if_b_equals_size=universal,
        pass_using_ambient_nc_upper=(400000*(gamma-N)+124437*(universal-6*N)>=0))
    if padding:
        ks,_,_=wedge(5,2);ys=[y]+[matrix() for _ in range(4)];z=sum(np.kron(k,x) for k,x in zip(ks,ys))%prime
        out['padding_lower_modular']=rank(z,prime)
    out['seconds']=perf_counter()-t
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=11);ap.add_argument('--padding',action='store_true');args=ap.parse_args()
    results=[]
    for n in range(5,args.max_n+1,2):
        r=one(n,padding=args.padding);results.append(r);print(json.dumps(r),flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n')

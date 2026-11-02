"""Calibrated exploratory ranks for a degree-minimal odd skew curve.

Modular samples are lower observations only, not field-uniform certificates.
Uses the existing NumPy environment, no new dependencies.
"""
from pathlib import Path
from math import comb
import sys,json,time,argparse
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/new_quiver_families'))
from transvectant_hankel_probe import wedge,rank


def coefficients(n):
    N=2*n+1
    out=[np.zeros((N,N),dtype=np.int64) for _ in range(N)]
    for i in range(n+1):
        for j in range(n+1):
            u=n+i
            v=j
            if u==v:continue
            out[i+j][u,v]+=1
            out[i+j][v,u]-=1
    return out


def run(p,n,prime=1009,seed=20261103,padding=False):
    start=time.perf_counter(); rng=np.random.default_rng(seed+p*100+n)
    K,src,tgt=wedge(2*p+1,p); R=coefficients(n);N=2*n+1
    def sample():
        return sum((np.kron(k,sum((int(c)*r for c,r in zip(rng.integers(0,prime,N),R)),start=np.zeros((N,N),dtype=np.int64))) for k in K),start=np.zeros((len(src)*N,len(src)*N),dtype=np.int64))%prime
    A=sample(); b=len(A);rho=rank(A,prime)
    active_cols={j*N+v for j,I in enumerate(src) if 0 not in I for v in (0,n)}
    active_rows={j*N+v for j,I in enumerate(tgt) if 0 in I for v in (0,n)}
    rows=[j for j in range(b) if j not in active_rows]
    cols=[j for j in range(b) if j not in active_cols]
    r=2*comb(2*p,p)
    gamma=2*r+rank(A[np.ix_(rows,cols)],prime)
    # All nonzero curve points are torus-equivalent. Use point one for
    # the actual generic mark; zero is a possibly lower-rank boundary gate.
    free=[v for v in range(N) if v not in (0,n)]
    Q=np.zeros((N,N-2),dtype=np.int64)
    for j,v in enumerate(free):
        Q[v,j]=1
        if v>n: Q[n,j]=-1; Q[0,j]=1
        else: Q[0,j]=-1
    row_reduced=np.concatenate([Q.T@A[j*N:(j+1)*N,:] if 0 in I else A[j*N:(j+1)*N,:]
                                for j,I in enumerate(tgt)],axis=0)%prime
    residual=np.concatenate([row_reduced[:,j*N:(j+1)*N]@Q if 0 not in I
                             else row_reduced[:,j*N:(j+1)*N]
                             for j,I in enumerate(src)],axis=1)%prime
    generic_gamma=2*r+rank(residual,prime)
    out=dict(p=p,n=n,factor_size=N,size=b,coefficient_dimension=(2*p+1)*N,
             curve_degree=(2*p+1)*N-1,mark_rank=r,prime=prime,seed=seed+p*100+n,
             scalar_lower_observed=rho,gate_at_zero_lower_observed=gamma,
             generic_curve_gate_lower_observed=generic_gamma)
    if padding:
        K25,_,_=wedge(5,2)
        mats=[A]+[sample() for _ in range(4)]
        big=sum((np.kron(k,a) for k,a in zip(K25,mats)),start=np.zeros((10*b,10*b),dtype=np.int64))%prime
        tau=rank(big,prime)
        out['padding_lower_observed']=tau
        if tau>6*b:out['observed_sufficient_ratio']=max(0,4*(b-generic_gamma)/(tau-6*b))
    out['seconds']=time.perf_counter()-start
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');ap.add_argument('--padding',action='store_true');args=ap.parse_args()
    cases=[(1,2)] if args.calibrate else [(p,n) for p in (1,2,3,4) for n in (1,2,3,4,6,8)]
    data=[]
    for p,n in cases:
        row=run(p,n,padding=args.padding);data.append(row);print(json.dumps(row),flush=True)
    path=HERE/('calibration.json' if args.calibrate else 'probe.json')
    path.write_text(json.dumps(data,indent=2)+'\n')

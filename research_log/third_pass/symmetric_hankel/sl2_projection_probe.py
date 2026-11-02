"""Project the symmetric Hankel tester to sums of SL2 irreducible modules."""
from itertools import combinations_with_replacement
from pathlib import Path
from time import perf_counter
import argparse
import json
import sys
import numpy as np
from probe import coefficients
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"research_log/audit_extensions"))
from verify_chain import rank,rref,wedge


def lie(n):
    e=np.zeros((n+1,n+1),dtype=np.int64)
    f=e.copy()
    for j in range(n+1):
        if j:e[j,j-1]=j
        if j<n:f[j,j+1]=n-j
    return e,f


def source_operators(m):
    pairs=list(combinations_with_replacement(range(m),2))
    e,f=lie(m-1)
    ops=[]
    for x in [e,f]:
        op=np.zeros((len(pairs),len(pairs)),dtype=np.int64)
        for col,(i,j) in enumerate(pairs):
            a=np.zeros((m,m),dtype=np.int64)
            a[i,j]=a[j,i]=1
            z=-x.T@a-a@x
            op[:,col]=[z[u,v] for u,v in pairs]
        ops.append(op)
    weights=np.array([2*(m-1)-2*(i+j) for i,j in pairs])
    return *ops,weights


def target_operators(a,m):
    e,f=lie(a-1)
    g,h=lie(m-1)
    ops=[]
    for x,y in [(e,g),(f,h)]:
        op=np.zeros((a*m,a*m),dtype=np.int64)
        for col in range(a*m):
            z=np.zeros((a,m),dtype=np.int64)
            z.flat[col]=1
            op[:,col]=(x@z-z@y).ravel()
        ops.append(op)
    weights=np.array([2*i-2*j+m-a for i in range(a) for j in range(m)])
    return *ops,weights


def decomposition(e,f,weights,labels,prime):
    columns=[]
    groups=[]
    for label in labels:
        positions=np.flatnonzero(weights==label)
        reduced,_,pivots=rref(e[:,positions],prime)
        free=[j for j in range(len(positions)) if j not in pivots]
        assert len(free)==1,(label,free)
        v=np.zeros(len(weights),dtype=np.int64)
        v[positions[free[0]]]=1
        for row,col in enumerate(pivots):
            v[positions[col]]=-reduced[row,free[0]]%prime
        assert not (e@v%prime).any()
        start=len(columns)
        for _ in range(label+1):
            assert v.any()
            columns.append(v)
            v=f@v%prime
        assert not v.any()
        groups.append(list(range(start,len(columns))))
    basis=np.array(columns,dtype=np.int64).T
    reduced,inverse,pivots=rref(basis,prime,True)
    assert len(pivots)==len(weights)
    assert np.array_equal(reduced,np.eye(len(weights),dtype=np.int64))
    return basis,inverse,groups


def scan(a,prime,seed,padding_limit):
    start=perf_counter()
    m=2*a-1
    coeffs=coefficients(a)
    source_labels=[2*(m-1)-4*j for j in range(a)]
    target_labels=[a+m-2-2*j for j in range(a)]
    se,sf,sw=source_operators(m)
    te,tf,tw=target_operators(a,m)
    degree=len(coeffs)-1
    for i,x in enumerate(coeffs):
        erhs=(i+1)*coeffs[i+1] if i<degree else np.zeros_like(x)
        frhs=(degree-i+1)*coeffs[i-1] if i else np.zeros_like(x)
        assert not ((te@x-x@se-erhs)%prime).any()
        assert not ((tf@x-x@sf-frhs)%prime).any()
    source_basis,_,source_groups=decomposition(se,sf,sw,source_labels,prime)
    _,target_inverse,target_groups=decomposition(te,tf,tw,target_labels,prime)
    transformed=np.array([target_inverse@x@source_basis%prime for x in coeffs])
    rng=np.random.default_rng(seed)
    scalar_weights=rng.integers(0,prime,len(coeffs))
    generic=np.tensordot(scalar_weights,transformed,axes=(0,0))%prime
    nc_weights=rng.integers(0,prime,(len(coeffs),2,2))
    full_blowup=sum(np.kron(x,z) for x,z in zip(transformed,nc_weights))%prime
    candidates=[]
    checked=0
    for si in range(1,1<<a):
        cols=[j for k,g in enumerate(source_groups) if si>>k&1 for j in g]
        for ti in range(1,1<<a):
            rows=[j for k,g in enumerate(target_groups) if ti>>k&1 for j in g]
            n=min(len(rows),len(cols))
            curve=transformed[0][np.ix_(rows,cols)]
            y=generic[np.ix_(rows,cols)]
            gate=np.block([[curve,y],[np.zeros_like(curve),curve]])
            gamma=rank(gate,prime)
            checked+=1
            if gamma>=n:continue
            ncrows=[2*i+j for i in rows for j in range(2)]
            nccols=[2*i+j for i in cols for j in range(2)]
            nc=rank(full_blowup[np.ix_(ncrows,nccols)],prime)
            if gamma >= (nc+1)//2:
                continue
            candidate=dict(source_subset=si,target_subset=ti,
                source_labels=[source_labels[j] for j in range(a) if si>>j&1],
                target_labels=[target_labels[j] for j in range(a) if ti>>j&1],
                rows=len(rows),cols=len(cols),possible_nc=n,
                curve_rank=rank(curve,prime),scalar_rank=rank(y,prime),
                gate_rank=gamma,blowup_rank=nc,blowup_size=2)
            if nc==2*n and len(candidates)<padding_limit:
                restricted=transformed[:,rows][:,:,cols]
                masks=[]
                weights=[]
                for _ in range(5):
                    z=rng.integers(0,prime,len(coeffs))
                    weights.append(z.tolist())
                    masks.append(np.tensordot(z,restricted,axes=(0,0))%prime)
                pad=sum(np.kron(w,z) for w,z in zip(wedge(5,2),masks))%prime
                tau=rank(pad,prime)
                candidate["padding_rank"]=tau
                candidate["padding_weights"]=weights
                if tau>6*n:candidate["sampled_threshold"]=4*(n-gamma)/(tau-6*n)
            candidates.append(candidate)
            print(json.dumps({k:v for k,v in candidate.items() if "weights" not in k}),flush=True)
    return dict(a=a,m=m,prime=prime,seed=seed,source_labels=source_labels,
        target_labels=target_labels,checked=checked,candidates=candidates,
        scalar_weights=scalar_weights.tolist(),blowup_substitutions=nc_weights.tolist(),
        elapsed_seconds=round(perf_counter()-start,4))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--a",type=int,default=3)
    parser.add_argument("--prime",type=int,default=65521)
    parser.add_argument("--seed",type=int,default=20261102)
    parser.add_argument("--padding-limit",type=int,default=10)
    parser.add_argument("--output",default="sl2_calibration.json")
    args=parser.parse_args()
    result=scan(args.a,args.prime,args.seed,args.padding_limit)
    print(json.dumps({k:v for k,v in result.items() if k not in ["candidates","scalar_weights","blowup_substitutions"]}),flush=True)
    Path(__file__).with_name(args.output).write_text(json.dumps(result,indent=2)+"\n")

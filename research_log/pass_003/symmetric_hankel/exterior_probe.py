"""Hankel-correlated stacked contractions; calibrated finite-field rank probes."""
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
import argparse
import json
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "research_log/audit_extensions"))
from verify_chain import rank, wedge


def coefficients(a, q):
    m = q*(a+1)-1
    source = list(combinations(range(m), q))
    target = list(combinations(range(m), q-1))
    index = {item:i for i,item in enumerate(target)}
    n = len(source)
    assert n == a*len(target)
    coeffs = np.zeros((a+m-1, n, n), dtype=np.int64)
    for col, item in enumerate(source):
        for j, position in enumerate(item):
            rest = item[:j]+item[j+1:]
            for row in range(a):
                coeffs[row+position, row*len(target)+index[rest], col] = (-1)**j
    return coeffs


def probe(a, q, prime, seed, padding, size):
    start = perf_counter()
    m = q*(a+1)-1
    n = comb(m,q)
    coeffs = coefficients(a,q)
    rng = np.random.default_rng(seed)
    def sample():
        weights = rng.integers(0,prime,len(coeffs),dtype=np.int64)
        return np.tensordot(weights,coeffs,axes=(0,0))%prime, weights
    y,weights=sample()
    curve=sum(pow(7,i,prime)*v for i,v in enumerate(coeffs))%prime
    gate=np.block([[curve,y],[np.zeros_like(curve),curve]])
    substitutions=rng.integers(0,prime,(len(coeffs),size,size))
    blowup=sum(np.kron(v,x) for v,x in zip(coeffs,substitutions))%prime
    r=comb(m-1,q-1)
    rho=n-comb(m-a,q)
    result=dict(a=a,q=q,m=m,size=n,coefficient_dimension=len(coeffs),
        prime=prime,seed=seed,curve_rank=rank(curve,prime),
        scalar_rank=rank(y,prime),gate_rank=rank(gate,prime),
        expected_curve_rank=r,expected_scalar_rank=rho,expected_gate_rank=rho+r,
        blowup_size=size,blowup_rank=rank(blowup,prime),
        blowup_substitutions=substitutions.tolist(),scalar_weights=weights.tolist())
    result["pre_padding_seconds"]=round(perf_counter()-start,4)
    print(json.dumps({k:v for k,v in result.items() if "substitutions" not in k and "weights" not in k}),flush=True)
    if padding:
        samples=[sample() for _ in range(5)]
        koszul=sum(np.kron(w,y) for w,(y,_) in zip(wedge(5,2),samples))%prime
        result["padding_rank"]=rank(koszul,prime)
        result["padding_weights"]=[x.tolist() for _,x in samples]
        surplus=result["padding_rank"]-6*n
        result["padding_surplus_if_full_nc"]=surplus
        if surplus>0:
            result["sufficient_c_from_padding_witness"]=4*(n-rho-r)/surplus
    result["elapsed_seconds"]=round(perf_counter()-start,4)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--a",type=int,default=2)
    parser.add_argument("--q",type=int,default=3)
    parser.add_argument("--prime",type=int,default=65521)
    parser.add_argument("--seed",type=int,default=20261102)
    parser.add_argument("--blowup-size",type=int,default=2)
    parser.add_argument("--padding",action="store_true")
    parser.add_argument("--output",type=str,default="exterior_calibration.json")
    args=parser.parse_args()
    result=probe(args.a,args.q,args.prime,args.seed,args.padding,args.blowup_size)
    print(json.dumps({k:v for k,v in result.items() if "substitutions" not in k and "weights" not in k}),flush=True)
    Path(__file__).with_name(args.output).write_text(json.dumps(result,indent=2)+"\n")

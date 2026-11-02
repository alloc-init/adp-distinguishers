"""Small fixed integral witnesses for six-direction symmetric-factor bounds.

All output matrices have entries in {-1,0,1}. The largest certified minor
has order 75 and columns of squared norm at most 30, so its absolute value
is below 30^(75/2)<2^185. Nonzero reduction modulo 65521 therefore also
certifies nonvanishing in every characteristic greater than 2^185.
"""
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json
import random
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "research_log/audit_extensions"))
from verify_chain import rank


def operator(coefficients, j):
    s = len(coefficients)
    n = len(coefficients[0])
    source = list(combinations(range(s), j))
    target = list(combinations(range(s), j+1))
    pos = {v:i for i,v in enumerate(target)}
    matrix = np.zeros((len(target)*n, len(source)*n), dtype=np.int64)
    for col, occupied in enumerate(source):
        for h, a in enumerate(coefficients):
            if h not in occupied:
                row = pos[tuple(sorted(occupied+(h,)))]
                sign = (-1)**sum(k<h for k in occupied)
                matrix[row*n:(row+1)*n,col*n:(col+1)*n] = sign*a
    return matrix


def run():
    rng = random.Random(20261102)
    results = []
    for n in [3,4,5]:
        for trial in range(100):
            coefficients = []
            for h in range(6):
                a = np.zeros((n,n), dtype=np.int64)
                for i in range(n):
                    for j in range(i,n):
                        a[i,j] = a[j,i] = rng.choice([-1,0,1])
                coefficients.append(a)
            stages = []
            start = perf_counter()
            for j in range(3):
                a = operator(coefficients,j)
                stages.append(dict(j=j,rows=a.shape[0],cols=a.shape[1],rank=rank(a,65521)))
            if all(v["rank"]==v["cols"] for v in stages):
                results.append(dict(n=n,trial=trial,coefficients=[a.tolist() for a in coefficients],
                    stages=stages,elapsed=perf_counter()-start))
                print(json.dumps({k:v for k,v in results[-1].items() if k!="coefficients"}),flush=True)
                break
        else:
            raise RuntimeError(f"No six-direction witness for Sym_{n}")
    out=dict(prime=65521,seed=20261102,results=results,
             claim="Fixed integral scalar lower certificates; no sampled upper-rank claim.")
    Path(__file__).with_name("six_direction_witness.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    run()

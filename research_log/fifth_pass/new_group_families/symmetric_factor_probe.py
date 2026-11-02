"""Fixed, integral scalar lower witnesses for symmetric matrix factors.

These are rank lower certificates over Q and over the displayed finite field.
They are not generic upper bounds, nor certificates over arbitrary primes.
"""
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
from fractions import Fraction
import argparse
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "research_log/audit_extensions"))
from verify_chain import rank


def stage(n, j, prime):
    pairs = list(combinations(range(n), 2)) + [(i, i) for i in range(n)]
    s = len(pairs)
    source = list(combinations(range(s), j))
    target = list(combinations(range(s), j + 1))
    positions = {v: i for i, v in enumerate(target)}
    a = np.zeros((len(target) * n, len(source) * n), dtype=np.int64)
    for col, occupied in enumerate(source):
        for h, (u, v) in enumerate(pairs):
            if h in occupied:
                continue
            row = positions[tuple(sorted(occupied + (h,)))]
            sign = (-1) ** sum(k < h for k in occupied)
            a[row*n+u, col*n+v] = sign
            if u != v:
                a[row*n+v, col*n+u] = sign
    start = perf_counter()
    value = rank(a, prime)
    return dict(j=j, rows=a.shape[0], cols=a.shape[1], rank=value,
                seconds=round(perf_counter()-start, 6))


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def run(n, prime):
    s = n * (n + 1) // 2
    stages = []
    for j in range((s-1)//2+1):
        item = stage(n, j, prime)
        stages.append(item)
        print(json.dumps(item), flush=True)
    ranks = [0]*s
    for item in stages:
        ranks[item["j"]] = item["rank"]
        ranks[s-1-item["j"]] = item["rank"]
    scan = []
    for p in range(max(2, (s-1+1)//2), 34):
        m = 2*p+1
        d = comb(m,p)
        if n*d > 2**64:
            continue
        rho = sum(ranks[j]*choose(m-s,p-j) for j in range(s))
        x = Fraction(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))
        c = (4-Fraction(4*rho,d*n))/(x-6)
        scan.append(dict(p=p,size=n*d,rho_lower=rho,rho_fraction=str(Fraction(rho,d*n)),
                         sufficient_c=str(c),sufficient_c_decimal=float(c)))
    return dict(n=n, prime=prime, stages=stages, ranks=ranks, scan=scan)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--n",type=int,default=3)
    parser.add_argument("--prime",type=int,default=65521)
    args=parser.parse_args()
    result=run(args.n,args.prime)
    Path(__file__).with_name(f"symmetric_factor_n{args.n}_p{args.prime}.json").write_text(
        json.dumps(result,indent=2)+"\n")
    print(json.dumps({"ranks":result["ranks"],"max_c":max(x["sufficient_c_decimal"] for x in result["scan"])}))

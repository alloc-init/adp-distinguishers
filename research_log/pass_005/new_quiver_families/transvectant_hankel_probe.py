"""Calibrated modular probes; observed ranks are lower certificates only.

Use research_log/pass_001/audit_extensions/.venv/bin/python. No new packages needed.
"""
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
import argparse
import json
import numpy as np


def wedge(n, p):
    source = list(combinations(range(n), p))
    target = list(combinations(range(n), p + 1))
    positions = {item: i for i, item in enumerate(target)}
    result = []
    for k in range(n):
        a = np.zeros((len(target), len(source)), dtype=np.int64)
        for j, item in enumerate(source):
            if k not in item:
                a[positions[tuple(sorted((k,) + item))], j] = (-1) ** sum(i < k for i in item)
        result.append(a)
    return result, source, target


def rank(a, prime):
    a = a.copy() % prime
    nr, nc = a.shape
    r = 0
    for j in range(nc):
        candidates = np.flatnonzero(a[r:, j])
        if not len(candidates):
            continue
        q = r + int(candidates[0])
        a[[r, q]] = a[[q, r]]
        inv = pow(int(a[r, j]), -1, prime)
        a[r, j:] = a[r, j:] * inv % prime
        active = np.flatnonzero(a[r+1:, j]) + r + 1
        factors = a[active, j].copy()
        a[active, j:] = (a[active, j:] - factors[:, None] * a[r, j:]) % prime
        r += 1
        if r == nr:
            break
    return r


def tester(p, n, rng, prime):
    ws, source, target = wedge(2*p+1, p)
    i, j = np.indices((n+1, n+1))
    out = np.zeros((len(source)*(n+1), len(source)*(n+1)), dtype=np.int64)
    for w in ws:
        # Pad coefficient endpoints: (i,j)=(0,0),(n,n) have factor zero.
        hs = rng.integers(0, prime, 2*n+1)
        out += np.kron(w, (j-i)*hs[i+j])
    return out % prime, source, target


def probe(p, n, prime, seed, padding=False):
    start = perf_counter()
    rng = np.random.default_rng(seed)
    a, source, target = tester(p, n, rng, prime)
    b = len(a)
    active_cols = {k*(n+1)+j for k, s in enumerate(source) if 0 not in s for j in [0,1]}
    active_rows = {k*(n+1)+j for k, s in enumerate(target) if 0 in s for j in [0,1]}
    remaining_rows = [i for i in range(b) if i not in active_rows]
    remaining_cols = [i for i in range(b) if i not in active_cols]
    r = 2*comb(2*p,p)
    rho = rank(a, prime)
    gamma = 2*r + rank(a[np.ix_(remaining_rows,remaining_cols)], prime)
    result = dict(p=p,n=n,b=b,curve_rank=r,prime=prime,seed=seed,
                  rho_lower=rho,gamma_lower=gamma)
    if padding:
        ks,_,_ = wedge(5,2)
        matrices = [a]+[tester(p,n,rng,prime)[0] for _ in range(4)]
        t = sum(np.kron(k,x) for k,x in zip(ks,matrices)) % prime
        tau = rank(t,prime)
        result['tau_lower'] = tau
        if tau > 6*b:
            result['sample_sufficient_c'] = max(0,4*(b-gamma)/(tau-6*b))
    result['elapsed_seconds'] = round(perf_counter()-start,4)
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--calibrate',action='store_true')
    ap.add_argument('--padding',action='store_true')
    ap.add_argument('--out',default='transvectant_hankel_results.json')
    args = ap.parse_args()
    cases = [(1,3)] if args.calibrate else [(p,n) for p in [1,2,3] for n in [3,5,7,9,11,15,19]]
    results=[]
    for p,n in cases:
        for prime in ([1009] if args.calibrate else [1009,1013]):
            row=probe(p,n,prime,20261102+n+p, args.padding)
            results.append(row)
            print(json.dumps(row),flush=True)
    Path(__file__).with_name(args.out).write_text(json.dumps(results,indent=2)+'\n')

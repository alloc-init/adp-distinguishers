"""Small exact modular audits; sampled ranks certify lower bounds only."""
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
    return result


def rref(a, prime, with_transform=False):
    a = np.asarray(a, dtype=np.int64).copy() % prime
    rows, cols = a.shape
    left = np.eye(rows, dtype=np.int64)
    pivots = []
    k = 0
    for j in range(cols):
        candidates = np.flatnonzero(a[k:, j])
        if not len(candidates):
            continue
        q = k + int(candidates[0])
        a[[k, q]] = a[[q, k]]
        if with_transform:
            left[[k, q]] = left[[q, k]]
        inverse = pow(int(a[k, j]), -1, prime)
        a[k] = a[k] * inverse % prime
        if with_transform:
            left[k] = left[k] * inverse % prime
        active = np.flatnonzero(a[:, j])
        active = active[active != k]
        factors = a[active, j].copy()
        a[active] = (a[active] - factors[:, None] * a[k]) % prime
        if with_transform:
            left[active] = (left[active] - factors[:, None] * left[k]) % prime
        pivots.append(j)
        k += 1
        if k == rows:
            break
    return a, left, pivots


def rank(a, prime):
    return len(rref(a, prime)[2])


def coupled_base(s, prime):
    n = 2 * s + 1
    b = s * n
    coefficients = []
    for i in range(s):
        for w in wedge(n, 1):
            a = np.zeros((b, b), dtype=np.int64)
            a[:, i*n:(i+1)*n] = w
            coefficients.append(a % prime)
    mask = sum(coefficients[i*n+i] for i in range(s)) % prime
    reduced, left, pivots = rref(mask, prime, True)
    rho = len(pivots)
    remaining = [j for j in range(b) if j not in pivots]
    perm = np.eye(b, dtype=np.int64)[:, pivots + remaining]
    right = np.eye(b, dtype=np.int64)
    right[:rho, rho:] = -reduced[:rho, remaining] % prime
    right = perm @ right % prime
    normalized = [left @ a @ right % prime for a in coefficients]
    assert np.array_equal(left @ mask @ right % prime, np.diag([1]*rho + [0]*(b-rho)))
    witness = sum(normalized[i*n+s+i] for i in range(s)) % prime
    d = b - rho
    assert d == comb(s+1, 2)
    assert rank(witness[:rho, rho:], prime) == d
    assert rank(witness[rho:, :rho], prime) == d
    transfer = np.kron(wedge(4, 2)[0] @ wedge(4, 1)[1],
                       witness[:rho, rho:] @ witness[rho:, :rho] % prime) % prime
    assert rank(transfer, prime) == 2*d
    return normalized, rho, d


def probe(s, m, prime, seed):
    started = perf_counter()
    base, rho0, d = coupled_base(s, prime)
    b0 = len(base[0])
    b = m*b0
    coefficients = []
    for side in range(m):
        for a in base:
            full = np.zeros((b, b), dtype=np.int64)
            full[side*b0:(side+1)*b0, side*b0:(side+1)*b0] = a
            coefficients.append(full)
    for j in range(m-1):
        full = np.zeros((b, b), dtype=np.int64)
        full[j*b0+rho0:(j+1)*b0, (j+1)*b0+rho0:(j+2)*b0] = np.eye(d, dtype=np.int64)
        coefficients.append(full)
    active = [j*b0+i for j in range(m) for i in range(rho0)]
    ri = active + [j*b0+i for j in range(m-1) for i in range(rho0,b0)] + list(range((m-1)*b0+rho0,b))
    ci = active + [j*b0+i for j in range(1,m) for i in range(rho0,b0)] + list(range(rho0,b0))
    coefficients = [a[np.ix_(ri,ci)] for a in coefficients]
    rho = b-d
    mask = np.diag([1]*rho + [0]*d)
    rng = np.random.default_rng(seed)
    ys = [sum((int(c)*a for c,a in zip(rng.integers(0,prime,len(coefficients)),coefficients)), np.zeros((b,b),dtype=np.int64)) % prime for _ in range(4)]
    for y in ys:
        assert not y[rho:,rho:].any()
        for z in ys:
            assert not (y[rho:,:rho] @ z[:rho,rho:] % prime).any()
    value = sum(np.kron(w,a) for w,a in zip(wedge(5,2),[mask]+ys)) % prime
    observed = rank(value, prime)
    proved = 6*b+2*(m-1)*d
    # Over F_2 a sample can miss the simultaneous generic open set.
    if prime > 100:
        assert observed >= proved
    return dict(s=s, m=m, prime=prime, seed=seed, b=b, rho=rho,
                Delta=d, two_direction_transfer_rank=2*d,
                proved_generic_tau_lower=proved, sampled_tau=observed,
                elapsed_seconds=round(perf_counter()-started,4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--calibrate",action="store_true")
    args = parser.parse_args()
    cases = [(1,2,65521,20261102)] if args.calibrate else [
        (s,m,p,20261102+repeat)
        for s,m in [(1,2),(2,2),(2,3)]
        for p in [2,101,65521]
        for repeat in range(2)
    ]
    results = []
    for case in cases:
        result = probe(*case)
        print(json.dumps(result),flush=True)
        results.append(result)
    if not args.calibrate:
        Path(__file__).with_name("verification_results.json").write_text(json.dumps(results,indent=2)+"\n")

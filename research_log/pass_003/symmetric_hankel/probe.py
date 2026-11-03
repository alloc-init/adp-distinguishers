"""Symmetric-source Hankel family: small modular ranks, with retained witnesses."""
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from time import perf_counter
import argparse
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "research_log/audit_extensions"))
from verify_chain import rank, wedge


def coefficients(a, alternating=False):
    b = 2*a+1 if alternating else 2*a-1
    pairs = list(combinations(range(b), 2) if alternating else combinations_with_replacement(range(b), 2))
    size = a*b
    assert len(pairs) == size
    result = np.zeros((a+b-1, size, size), dtype=np.int64)
    for column, (i, j) in enumerate(pairs):
        for row in range(a):
            result[row+i, b*row+j, column] += 1
            if i != j:
                result[row+j, b*row+i, column] += -1 if alternating else 1
    return result


def sample(coeffs, rng, prime):
    weights = rng.integers(0, prime, len(coeffs), dtype=np.int64)
    return np.tensordot(weights, coeffs, axes=(0, 0)) % prime, weights


def probe(a, prime, seed, padding=False, blowup_size=2, alternating=False):
    start = perf_counter()
    coeffs = coefficients(a, alternating)
    size = len(coeffs[0])
    b = 2*a+1 if alternating else 2*a-1
    rng = np.random.default_rng(seed)
    y, weights = sample(coeffs, rng, prime)
    curve = sum(pow(7, i, prime)*m for i, m in enumerate(coeffs)) % prime
    gate = np.block([[curve, y], [np.zeros_like(curve), curve]])
    witnesses = rng.integers(0, prime, (len(coeffs), blowup_size, blowup_size))
    blowup = sum(np.kron(m, z) for m, z in zip(coeffs, witnesses)) % prime
    result = dict(
        a=a, b=b, size=size, degree=len(coeffs)-1, prime=prime, seed=seed,
        alternating=alternating,
        curve_rank=rank(curve, prime), scalar_rank=rank(y, prime),
        gate_rank=rank(gate, prime), blowup_size=blowup_size,
        blowup_rank=rank(blowup, prime),
        predicted_curve_rank=b-1 if alternating else b,
        predicted_scalar_rank=size-a*(a+1)//2 if alternating else size-a*(a-1)//2,
        predicted_gate_rank=(3*a*a+5*a)//2 if alternating else (3*a*a+3*a-2)//2,
        blowup_substitutions=witnesses.tolist(), scalar_weights=weights.tolist(),
    )
    if padding:
        masks_and_weights = [sample(coeffs, rng, prime) for _ in range(5)]
        value = sum(np.kron(w, m) for w, (m, _) in zip(wedge(5, 2), masks_and_weights)) % prime
        result["padding_rank"] = rank(value, prime)
        result["padding_weights"] = [v.tolist() for _, v in masks_and_weights]
        result["padding_surplus_if_full_nc"] = result["padding_rank"]-6*size
        if result["padding_rank"] > 6*size:
            result["necessary_c_if_full_nc"] = 4*(size-result["gate_rank"])/(result["padding_rank"]-6*size)
    result["elapsed_seconds"] = round(perf_counter()-start, 4)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--a", type=int, nargs="+", default=[2, 3])
    parser.add_argument("--prime", type=int, default=65521)
    parser.add_argument("--seed", type=int, default=20261102)
    parser.add_argument("--blowup-size", type=int, default=2)
    parser.add_argument("--padding", action="store_true")
    parser.add_argument("--alternating", action="store_true")
    parser.add_argument("--output", type=str, default="calibration.json")
    args = parser.parse_args()
    results = []
    for a in args.a:
        result = probe(a, args.prime, args.seed+a, args.padding, args.blowup_size, args.alternating)
        results.append(result)
        print(json.dumps({k:v for k,v in result.items() if "weights" not in k and "substitutions" not in k}), flush=True)
    Path(__file__).with_name(args.output).write_text(json.dumps(results, indent=2)+"\n")

"""The remaining p=1,q=3 amplifier under a 2^64 matrix-size ceiling.

Uses the already proved graded Kostant formula and explicit product-rank
witnesses. These give upper-response certificates, not exact tester ranks.
"""
from itertools import combinations_with_replacement
from fractions import Fraction
from pathlib import Path
import json
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "second_pass" / "young_and_stacked"))
from higher_plateau_check import dim
from plateau_exact_joint import hook_dim
from finite_witness_bounds import C, coefficient, free_generator_polynomial, mul, partitions, symplectic_witness


def canonical_kernels(p):
    m = 2 * p + 1
    s = 5 * m
    homology = [{} for _ in range(3)]
    for i in range(3):
        selected = p + i - 2
        if selected < 0:
            continue
        for hi in combinations_with_replacement(range(selected, m + 1), i):
            hi = tuple(reversed(hi))
            for lo in combinations_with_replacement(range(selected + 1), 5 - i):
                lo = tuple(reversed(lo))
                lam = hi + (selected,) + lo
                mu = tuple(x + 1 for x in hi) + lo
                transpose = tuple(sum(x > col for x in lam) for col in range(m))
                multiplicity = dim(mu, 5) * hook_dim(transpose, m) if any(transpose) else dim(mu, 5)
                J = s + 2 - sum(mu)
                homology[i][J] = homology[i].get(J, 0) + multiplicity
    kernels = {}
    for J in range(-5, s + 6):
        kernels[J] = (5 * C(m, p - 1) * C(s, J - 1) - C(m, p - 2) * C(s, J - 2)
                      + homology[0].get(J, 0) - homology[1].get(J, 0) + homology[2].get(J, 0))
        assert 0 <= kernels[J] <= 10 * C(m, p) * C(s, J)
    return [kernels[J] for J in range(s + 1)]


def product_bounds(a, q, s):
    n = 2 * a + q
    hs = [symplectic_witness(n, q, s, a - j * q) for j in range(s + 1)]
    count, remainder = divmod(n, q)
    for groups in partitions(count, s):
        polynomial = [C(remainder, i) for i in range(remainder + 1)]
        for blocks in groups:
            polynomial = mul(polynomial, free_generator_polynomial(q, blocks))
        for j in range(s + 1):
            hs[j] = max(hs[j], coefficient(polynomial, a - j * q))
    for j in range(s + 1):
        k = a - j * q
        dimensions = [C(n, k + i * q) for i in range(s + 1)]
        sylvester = max(0, sum(min(dimensions[i], dimensions[i + 1]) for i in range(s)) - sum(dimensions[1:s]))
        hs[j] = max(hs[j], (sylvester + 2 ** s - 1) // 2 ** s)
    return hs


def main():
    start = time.perf_counter()
    p, q = 1, 3
    kernels = canonical_kernels(p)
    assert sum(kernels) == 285890
    assert kernels == [0, 5, 75, 525, 2275, 6825, 17640, 38150, 60540,
                       66885, 51415, 27825, 10575, 2705, 420, 30]
    rows = []
    a = q
    while 3 * C(2 * a + q, a) <= 2 ** 64:
        n = 2 * a + q
        B = C(n, a)
        N = 3 * B
        h3 = product_bounds(a, q, 3)
        h15 = product_bounds(a, q, 15)
        scalar = N - 6 * h3[2] - 3 * h3[3]
        curve = 2 * C(2 * a, a)
        gate = scalar + curve
        padding = 10 * N - sum(k * h for k, h in zip(kernels, h15))
        ratio = Fraction(4 * (N - gate), padding - 6 * N)
        rows.append(dict(p=p, q=q, a=a, n=n, matrix_size=N, matrix_size_bits=N.bit_length(),
                         scalar_upper=scalar, curve_rank=curve, gate_upper=gate, padding_upper=padding,
                         scalar_product_lower=h3, padding_product_lower=h15,
                         gate_ratio_upper=str(Fraction(gate, N)), gate_ratio_float=float(Fraction(gate, N)),
                         padding_ratio_upper=str(Fraction(padding, N)), padding_ratio_float=float(Fraction(padding, N)),
                         certified_ratio=str(ratio), certified_ratio_float=float(ratio)))
        a += 1
    best = max(rows, key=lambda row: Fraction(row["certified_ratio"]))
    data = dict(scope="Exact bounds for p=1,q=3,a>=3 within N<=2^64; not exact actual response ranks.",
                canonical_kernels=kernels, cases=len(rows), seconds=time.perf_counter() - start, best=best, rows=rows)
    Path(__file__).with_suffix(".json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({"seconds": data["seconds"], "cases": len(rows), "best": {k: best[k] for k in
                      ["p", "q", "a", "matrix_size_bits", "gate_ratio_float", "padding_ratio_float", "certified_ratio_float"]}}, indent=2))


if __name__ == "__main__":
    main()

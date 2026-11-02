"""Size-restricted p=1 amplification for all multidegree partitions of 3.

Only cases with a potentially nonzero 15-fold product are scanned. All
other cases give zero full-product kernels, hence no certificate above 1.
"""
from fractions import Fraction
from functools import lru_cache
from math import prod
from pathlib import Path
import json
import time

from finite_witness_bounds import C
from small_amplifier import canonical_kernels, product_bounds


@lru_cache(None)
def single_block_lower(q, a, s, j):
    n = 2 * a + q
    k = a - j * q
    if q == 3:
        return cached_cubic(a, s)[j]
    if q % 2:
        return min(C(n - s, k), C(n - s, k + s * (q - 1)))
    # Even q: all forms can be the same symplectic power, whose product
    # has full possible scalar rank between the displayed exterior powers.
    return min(C(n, k), C(n, k + s * q))


@lru_cache(None)
def cached_cubic(a, s):
    return tuple(product_bounds(a, 3, s))


def all_parameters(qs, cap):
    minima = [7 * q for q in qs]

    def rec(index, remaining, chosen):
        if index == len(qs):
            yield tuple(chosen)
            return
        q = qs[index]
        needed = prod(C(2 * minima[i] + qs[i], minima[i]) for i in range(index + 1, len(qs)))
        a = minima[index]
        while C(2 * a + q, a) * needed <= remaining:
            if index and q == qs[index - 1] and a < chosen[-1]:
                a += 1
                continue
            yield from rec(index + 1, remaining // C(2 * a + q, a), chosen + [a])
            a += 1

    yield from rec(0, cap // 3, [])


def h_bounds(qs, aa, s):
    ns = [2 * a + q for q, a in zip(qs, aa)]
    out = []
    for j in range(s + 1):
        dimensions = [prod(C(n, a + (i - j) * q) for n, a, q in zip(ns, aa, qs)) for i in range(s + 1)]
        sylvester = max(0, sum(min(dimensions[i], dimensions[i + 1]) for i in range(s)) - sum(dimensions[1:s]))
        explicit = prod(single_block_lower(q, a, s, j) for q, a in zip(qs, aa))
        out.append(max(explicit, (sylvester + 2 ** s - 1) // 2 ** s))
    return out


def main():
    start = time.perf_counter()
    K = canonical_kernels(1)
    rows = []
    cap = 2 ** 64
    for qs in [(3,), (1, 2), (1, 1, 1)]:
        for aa in all_parameters(qs, cap):
            B = prod(C(2 * a + q, a) for q, a in zip(qs, aa))
            N = 3 * B
            scalar_h = h_bounds(qs, aa, 3)
            padding_h = h_bounds(qs, aa, 15)
            rho = N - 6 * scalar_h[2] - 3 * scalar_h[3]
            curve = 2 * prod(C(2 * a, a) for a in aa)
            gate = rho + curve
            padding = 10 * N - sum(k * h for k, h in zip(K, padding_h))
            score = Fraction(4 * (N - gate), padding - 6 * N)
            rows.append(dict(qs=qs, aa=aa, matrix_size=N, matrix_size_bits=N.bit_length(),
                             scalar_upper=rho, curve_rank=curve, gate_upper=gate, padding_upper=padding,
                             scalar_product_lower=scalar_h, padding_product_lower=padding_h,
                             gate_ratio_upper=str(Fraction(gate, N)), gate_ratio_float=float(Fraction(gate, N)),
                             padding_ratio_upper=str(Fraction(padding, N)), padding_ratio_float=float(Fraction(padding, N)),
                             certified_ratio=str(score), certified_ratio_float=float(score)))
    best = max(rows, key=lambda row: Fraction(row["certified_ratio"]))
    by_partition = []
    for qs in [(3,), (1, 2), (1, 1, 1)]:
        selected = [r for r in rows if r["qs"] == qs]
        top = max(selected, key=lambda row: Fraction(row["certified_ratio"]))
        by_partition.append(dict(qs=qs, cases=len(selected), best={k: top[k] for k in
                                 ["aa", "matrix_size_bits", "gate_ratio_float", "padding_ratio_float", "certified_ratio_float"]}))
    data = dict(scope="Exact full-product proof bounds for all multidegree partitions Q=3 at p=1, N<=2^64, with nonzero-top-product dimension condition; not exact actual ranks.",
                seconds=time.perf_counter() - start, cases=len(rows), by_partition=by_partition, best=best, rows=rows)
    Path(__file__).with_suffix(".json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({k: data[k] for k in ["seconds", "cases", "by_partition"]}, indent=2))


if __name__ == "__main__":
    main()

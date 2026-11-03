"""Exact finite odd-form rank bounds under an ambient matrix-size cap.

No ambient matrices are constructed. Witness ranks are lower bounds on
generic product ranks, yielding upper bounds on the tester responses.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path
import argparse
import json
import time


def C(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


@lru_cache(None)
def free_generator_polynomial(q, blocks):
    """Rank polynomial for wedge by a sum of disjoint q-volume forms."""
    h = [C(q, i) if i not in (0, q) else 0 for i in range(q + 1)]
    hm = [1]
    for _ in range(blocks):
        hm = mul(hm, h)
    f = [C(q * blocks, i) - hm[i] for i in range(q * blocks + 1)]
    for i in range(q, len(f)):
        f[i] -= f[i - q]
    assert min(f) >= 0
    # Verify the entire polynomial decomposition, including its top end.
    lhs = mul(f, [1] + [0] * (q - 1) + [1])
    for i in range(len(lhs)):
        assert lhs[i] == C(q * blocks, i) - (hm[i] if i < len(hm) else 0)
    return tuple(f)


def coefficient(poly, k):
    return poly[k] if 0 <= k < len(poly) else 0


def symplectic_witness(n, q, factors, k):
    """Rank of v_1...v_s wedge omega^(s(q-1)/2), n-s even."""
    if n < factors:
        return 0
    assert (n - factors) % 2 == 0
    t = factors * (q - 1)
    return min(C(n - factors, k), C(n - factors, k + t))


def partitions(total, count, minimum=0):
    """Weakly increasing integer partitions with exactly count entries."""
    if count == 1:
        if total >= minimum:
            yield (total,)
        return
    for first in range(minimum, total // count + 1):
        for tail in partitions(total - first, count - 1, first):
            yield (first,) + tail


def bounds(q, a, optimize_blocks=False):
    assert q >= 1 and q % 2 and a >= q
    n = 2 * a + q
    B = C(n, a)
    curve = C(2 * a, a)
    count, remainder = divmod(n, q)
    remainder_poly = [C(remainder, i) for i in range(remainder + 1)]

    scalar_block_poly = mul(free_generator_polynomial(q, count), remainder_poly)
    scalar_witnesses = {
        "strict_nc_half": C(n, a - q) // 2 + 1,
        "common_symplectic": symplectic_witness(n, q, 1, a - q),
        "disjoint_volume_sum": coefficient(scalar_block_poly, a - q),
    }
    scalar_previous = max(scalar_witnesses.values())

    groupings = [tuple(count // 5 + (i < count % 5) for i in range(5))]
    if optimize_blocks:
        groupings = list(partitions(count, 5))
    product_block_witness = {j: (0, None) for j in range(6)}
    for groups in groupings:
        product = remainder_poly
        for blocks in groups:
            product = mul(product, free_generator_polynomial(q, blocks))
        for j in range(6):
            value = coefficient(product, a - j * q)
            if value > product_block_witness[j][0]:
                product_block_witness[j] = (value, groups)

    product_witnesses = {}
    h = {}
    for j in range(6):
        k = a - j * q
        dims = [C(n, k + i * q) for i in range(6)]
        sylvester = max(0, sum(min(dims[i], dims[i + 1]) for i in range(5)) - sum(dims[1:5]))
        product_witnesses[j] = {
            "multilinear_nc": (sylvester + 31) // 32,
            "common_symplectic": symplectic_witness(n, q, 5, k),
            "disjoint_volume_sums": product_block_witness[j][0],
            "best_block_grouping": product_block_witness[j][1],
        }
        h[j] = max(value for key, value in product_witnesses[j].items() if key != "best_block_grouping")

    scalar_upper = B - scalar_previous
    gate_upper = scalar_upper + curve
    tau_upper = 10 * B - 50 * h[3] - 40 * h[4] - 10 * h[5]
    ratio = Fraction(4 * (B - gate_upper), tau_upper - 6 * B) if tau_upper > 6 * B else None
    return {
        "q": q, "a": a, "n": n, "matrix_size": B, "matrix_size_bits": B.bit_length(),
        "curve_rank": curve, "scalar_upper": scalar_upper,
        "gate_upper": gate_upper, "tau_upper": tau_upper,
        "gate_ratio_upper": str(Fraction(gate_upper, B)),
        "gate_ratio_float": float(Fraction(gate_upper, B)),
        "tau_ratio_upper": str(Fraction(tau_upper, B)),
        "tau_ratio_float": float(Fraction(tau_upper, B)),
        "certified_ratio": str(ratio), "certified_ratio_float": float(ratio) if ratio is not None else None,
        "scalar_previous_witnesses": scalar_witnesses,
        "product_witnesses": product_witnesses,
        "product_ranks_lower": h,
        "block_groupings_checked": len(groupings),
        "coefficient_dimension": C(n, q),
        "original_curve_degree_bound": n ** q - 1,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", type=int, default=64)
    parser.add_argument("--optimize-blocks", action="store_true")
    parser.add_argument("--out", default="finite_witness_bounds.json")
    args = parser.parse_args()
    start = time.perf_counter()
    cap = 2 ** args.bits
    rows = []
    q = 3
    while C(3 * q, q) <= cap:
        a = q
        while C(2 * a + q, a) <= cap:
            rows.append(bounds(q, a, args.optimize_blocks))
            a += 1
        q += 2
    best = max(rows, key=lambda r: Fraction(r["certified_ratio"]))
    by_q = []
    for q in sorted({r["q"] for r in rows}):
        selected = max((r for r in rows if r["q"] == q), key=lambda r: Fraction(r["certified_ratio"]))
        by_q.append({k: selected[k] for k in ["q", "a", "matrix_size_bits", "gate_ratio_float", "tau_ratio_float", "certified_ratio_float"]})
    out = {"scope": "Exact upper-response bounds from explicit product witnesses; no claim that actual ranks attain them.",
           "characteristic": "Characteristic zero or prime greater than n; relevant primes also exceed the curve degree.",
           "matrix_size_cap": str(cap), "cases": len(rows), "seconds": time.perf_counter() - start,
           "best": best, "by_q": by_q, "rows": rows}
    Path(__file__).with_name(args.out).write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in ["cases", "seconds", "by_q"]}, indent=2))


if __name__ == "__main__":
    main()

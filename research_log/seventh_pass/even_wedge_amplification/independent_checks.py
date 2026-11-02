"""Independent arithmetic and characteristic-certificate audit; no large ranks."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CAP = 2**64


def choose(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def audit():
    saved = json.loads((HERE / "screen.json").read_text())
    certificate = json.loads((ROOT / "research_log/fifth_pass/new_quiver_families/paired_rank5_capped_certificate.json").read_text())
    assert certificate["max_pivot_numerator_bits"] < 250
    assert int(certificate["central_safe_squared_hadamard_bound"]) < 2**500
    local = certificate["profiles"]["3"]
    assert len(local) == 16 and local[7] == 169079
    assert local[:-1] == local[-2::-1] and local[-1] == 0
    # These monotone lower bounds rule out every omitted p or a.
    assert 4 * comb(67, 33) > CAP
    assert 3 * comb(66, 32) > CAP
    expected = {(p, a) for p in range(1, 33) for a in range(1, 32)
                if comb(2*p+1, p)*comb(2*a+2, a) <= CAP
                and (2*p+1)*comb(2*a+2, 2) <= 30000}
    actual = {(r["p"], r["a"]) for r in saved["rows"]}
    assert actual == expected and len(actual) == len(saved["rows"])
    worst = (Fraction(-1), None)
    known_worst = (Fraction(-1), None)
    all_padding_exceeds_six = True
    for row in saved["rows"]:
        p, a = row["p"], row["a"]
        m, pairs = 2*p+1, a+1
        d, L = comb(m, p), comb(2*a+2, a)
        N = d*L
        factor_mark = comb(2*a, a)
        gate = comb(2*p, p)*(L+factor_mark)
        tp = Fraction(24) if p == 1 else Fraction(5*(p+1)*(11*p*p-20*p+6)*d, m*(2*p-1)*(2*p-3))
        assert tp.denominator == 1
        # Derive each primitive multiplicity as a difference of weight
        # dimensions, independently of the screen's Catalan division.
        occupancy_dimension = 0
        primitive_multiplicity = 0
        for singles in range(pairs + 1):
            k = pairs-singles
            if k % 2 == 0:
                continue
            multiplicity = comb(pairs, singles)*2**singles
            occupancy_dimension += multiplicity*comb(k, (k-1)//2)
            if k >= 3:
                h = (k-3)//2
                primitive = choose(k-3, h)-choose(k-3, h-1)
                primitive_multiplicity += multiplicity*primitive
        assert occupancy_dimension == L
        gain = 0
        if m >= 20:
            x3 = sum(rank*choose(m-15, p-j) for j, rank in enumerate(local))
            gain = max(0, primitive_multiplicity*(x3-3*tp))
        Q = L*tp+gain
        assert Q.denominator == 1 and Q > 6*N
        ratio = max(Fraction(0), Fraction(4*(N-gate), Q-6*N))
        degree = m*(2*comb(2*a+2, 2)-1)-1
        assert row["size"] == N
        assert Fraction(row["gate_lower"]) == gate
        assert row["padding_lower"] == Q
        assert row["catalan_gain"] == gain
        assert row["available_curve_degree_bound"] == degree
        assert row["coefficient_dimension"] == m*comb(2*a+2, 2)
        assert Fraction(row["sufficient_c"]) == ratio
        assert ratio <= Fraction(124437, 100000)
        if ratio > worst[0]:
            worst = (ratio, [p, a])
        if degree <= 29999 and ratio > known_worst[0]:
            known_worst = (ratio, [p, a])
    result = dict(
        checked=len(actual), all_rows_reproduced=True,
        all_padding_exceeds_six=all_padding_exceeds_six,
        worst=dict(ratio=str(worst[0]), pair=worst[1], decimal=float(worst[0])),
        known_interpolation_curve_worst=dict(ratio=str(known_worst[0]), pair=known_worst[1], decimal=float(known_worst[0])),
        characteristic="Every prime greater than 2^250; retained profile metadata checked.",
    )
    assert len(actual) == saved["checked"] == 527
    assert saved["remaining"] == 0
    assert worst[0] == Fraction(saved["worst"]["sufficient_c"])
    (HERE / "independent_checks.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    audit()

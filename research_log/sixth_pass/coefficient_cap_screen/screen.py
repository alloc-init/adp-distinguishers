"""Exact coefficient-cap screen and Catalan spectator padding witness.

All padding and gate bounds used for exclusion are lower certificates.
The preexisting adverse lower certificate concerns the explicit pure curve.
No large matrix or modular rank computation is performed here.
"""

from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sys
import time

HERE = Path(__file__).resolve().parent
FIFTH = HERE.parents[1] / "fifth_pass"
sys.path.insert(0, str(FIFTH / "new_graded_families"))
from noncentral_pair_screen import params

COEFFICIENT_CAP = 30000
SIZE_CAP = 2**64
TARGET = F(124437, 100000)


def C(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def mixed_occupancy_bound(row, profile3):
    """Use the certified k=3 block and Boolean Lefschetz on k=5 blocks."""
    p, n, a = row["p"], row["n"], row["a"]
    assert a == 2
    m, d = 2*p + 1, C(2*p + 1, p)
    assert m >= 25
    L = C(n, 2)*C(n, 3)
    mult5 = C(n, 5)
    mult3 = C(n, 3)*(n-3)
    mult1 = n*C(n-1, 2)
    assert L == 10*mult5 + 3*mult3 + mult1
    tp, rem = divmod(row["padding_lower"], L)
    assert rem == 0
    x3 = sum(rank*C(m-15, p-j) for j, rank in enumerate(profile3))
    assert x3 >= 3*tp
    padding = 10*mult5*tp + mult3*x3 + mult1*tp
    assert padding == row["padding_lower"] + mult3*(x3-3*tp)
    assert 6*row["size"] < padding <= row["padding_upper"]
    sufficient = F(4*(row["size"]-F(row["gate_lower"])),
                   padding-6*row["size"])
    return {
        "k3_convolution": x3,
        "single_site_rank": tp,
        "k3_multiplicity": mult3,
        "new_padding_lower": padding,
        "padding_gain_over_previous": padding-row["padding_lower"],
        "new_sufficient_c": str(sufficient),
        "new_sufficient_c_float": float(sufficient),
    }


def catalan_spectator_bound(row, profile3):
    """Every odd active-site block retains copies of the k=3 certificate."""
    p, n, a = row["p"], row["n"], row["a"]
    m = 2*p+1
    assert a >= 1 and m >= 20
    L = C(n, a)*C(n, a+1)
    tp, rem = divmod(row["padding_lower"], L)
    assert rem == 0
    x3 = sum(rank*C(m-15, p-j) for j, rank in enumerate(profile3))
    assert x3 >= 3*tp
    assert L == sum(C(n, 2*h+1)*C(n-2*h-1, a-h)*C(2*h+1, h)
                    for h in range(a+1))
    weight = 0
    for h in range(1, a+1):
        catalan, rem = divmod(C(2*h-2, h-1), h)
        assert rem == 0
        weight += C(n, 2*h+1)*C(n-2*h-1, a-h)*catalan
    padding = row["padding_lower"]+weight*(x3-3*tp)
    assert 6*row["size"] < padding <= row["padding_upper"]
    sufficient = F(4*(row["size"]-F(row["gate_lower"])),
                   padding-6*row["size"])
    return {
        "catalan_primitive_multiplicity": weight,
        "catalan_padding_lower": padding,
        "catalan_sufficient_c": str(sufficient),
        "catalan_sufficient_c_float": float(sufficient),
    }


def main():
    started = time.perf_counter()
    frontier = json.loads((FIFTH / "new_graded_families" /
                           "noncentral_remaining_frontier.json").read_text())
    certificate = json.loads((FIFTH / "new_quiver_families" /
                              "paired_rank5_capped_certificate.json").read_text())
    profile3 = certificate["profiles"]["3"]
    # This calculation imports only the retained field-uniform lower profile.
    assert certificate["max_pivot_numerator_bits"] < 250
    assert int(certificate["central_safe_squared_hadamard_bound"]) < 2**500
    calibration_start = time.perf_counter()
    calibration = params(20, 2, 25)
    mixed_occupancy_bound(calibration, profile3)
    calibration_seconds = time.perf_counter()-calibration_start
    print(f"One-case calibration: {calibration_seconds:.6f} seconds", flush=True)

    retained = []
    all_a2 = []
    all_rows = []
    counts = {}
    cap_counts = {}
    n_checked = 0
    for window in frontier["windows"]:
        p, a = window["p"], window["a"]
        for lo, hi in window["n_ranges"]:
            for n in range(lo, hi+1):
                n_checked += 1
                counts[a] = counts.get(a, 0)+1
                row = params(p, a, n)
                assert row["size"] <= SIZE_CAP
                assert F(row["exclusion_ratio"]) > TARGET
                row["coefficient_dimension"] = (2*p+1)*n*n
                row["minimum_full_spanning_curve_degree"] = row["coefficient_dimension"]-1
                if a == 2:
                    row.update(mixed_occupancy_bound(row, profile3))
                    all_a2.append(row)
                row.update(catalan_spectator_bound(row, profile3))
                all_rows.append(row)
                if row["coefficient_dimension"] <= COEFFICIENT_CAP:
                    cap_counts[a] = cap_counts.get(a, 0)+1
                    retained.append(row)
    assert n_checked == frontier["survivor_count"]
    windows = []
    for p in sorted({r["p"] for r in retained}):
        for a in sorted({r["a"] for r in retained if r["p"] == p}):
            values = [r["n"] for r in retained if r["p"] == p and r["a"] == a]
            ranges = []
            for n in values:
                if ranges and n == ranges[-1][1]+1:
                    ranges[-1][1] = n
                else:
                    ranges.append([n, n])
            windows.append(dict(p=p, a=a, n_ranges=ranges, count=len(values)))
    assert all(r["a"] == 2 for r in retained)
    remaining = [r for r in retained if F(r["new_sufficient_c"]) > TARGET]
    overall = max(retained, key=lambda r: F(r["new_sufficient_c"]))
    old_overall = max(retained, key=lambda r: F(r["exclusion_ratio"]))
    strongest_adverse = max(retained, key=lambda r: F(r["certified_adverse_ratio"] or 0))
    all_a2_remaining = [r for r in all_a2 if F(r["new_sufficient_c"]) > TARGET]
    catalan_remaining = [r for r in all_rows if F(r["catalan_sufficient_c"]) > TARGET]
    result = {
        "scope": "Full noncentral paired coefficient spaces; all actual spanning curves for exclusions. Proper coefficient subspaces are not covered automatically.",
        "coefficient_cap": COEFFICIENT_CAP,
        "matrix_size_cap": SIZE_CAP,
        "target": str(TARGET),
        "field_sufficient": "prime characteristic greater than 2^250; actual curve degree less than characteristic",
        "prior_frontier_count": n_checked,
        "prior_counts_by_a": counts,
        "coefficient_cap_count": len(retained),
        "coefficient_cap_counts_by_a": cap_counts,
        "windows_after_coefficient_cap": windows,
        "largest_old_sufficient_ratio": old_overall,
        "strongest_pure_curve_adverse_certificate": strongest_adverse,
        "largest_new_sufficient_ratio": overall,
        "cases_above_target_after_new_bound": len(remaining),
        "unrestricted_a2_count": len(all_a2),
        "unrestricted_a2_above_target_after_new_bound": len(all_a2_remaining),
        "unrestricted_a2_largest_sufficient_ratio": max(all_a2, key=lambda r: F(r["new_sufficient_c"])),
        "catalan_unrestricted_remaining": len(catalan_remaining),
        "catalan_unrestricted_worst": max(all_rows, key=lambda r: F(r["catalan_sufficient_c"])),
        "catalan_cap_worst": max(retained, key=lambda r: F(r["catalan_sufficient_c"])),
        "catalan_unrestricted_worst_by_a": {
            a: max((r for r in all_rows if r["a"] == a),
                   key=lambda r: F(r["catalan_sufficient_c"])) for a in counts
        },
        "calibration_seconds": calibration_seconds,
        "seconds": time.perf_counter()-started,
        "retained_cases": retained,
    }
    HERE.joinpath("screen.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items()
                      if k not in ("retained_cases",)}, indent=2))


if __name__ == "__main__":
    main()

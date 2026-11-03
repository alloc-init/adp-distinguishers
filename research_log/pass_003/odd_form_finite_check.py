"""Exact rational finite-parameter checks for the odd-form adverse family."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json


def bounds(a, q):
    def relative_dimension(j):
        result = Fraction(1)
        for i in range(j*q):
            result *= Fraction(a-i, a+q+i+1)
        return result
    curve = Fraction(1)
    for i in range(1,q+1):
        curve *= Fraction(a+i,2*a+i)
    deficit = relative_dimension(1)/2-curve
    product3 = max(Fraction(0), relative_dimension(3)+relative_dimension(1)-1)
    surplus = 4-(50*product3+40*relative_dimension(4)+10*relative_dimension(5))/32
    assert surplus > 0
    return 4*deficit/surplus, deficit, surplus, curve


def first_parameter(q, threshold):
    lo = hi = 5*q
    while bounds(hi,q)[0] <= threshold:
        hi *= 2
    while lo < hi:
        mid = (lo+hi)//2
        if bounds(mid,q)[0] > threshold:
            hi = mid
        else:
            lo = mid+1
    a = lo
    c, deficit, surplus, curve = bounds(a,q)
    assert c > threshold
    assert bounds(a-1,q)[0] <= threshold
    n = 2*a+q
    return dict(
        q=q, a=a, n=n, required_ratio_lower=float(c),
        exact_required_ratio_lower=str(c),
        actual_curve_rank_over_nc=float(curve),
        gate_upper_over_nc=float(1-deficit),
        padding_upper_over_nc=float(6+surplus),
        exact_gate_upper_over_nc=str(1-deficit),
        exact_padding_upper_over_nc=str(6+surplus),
        coefficient_dimension=comb(n,q), curve_degree_bound=n**q-1,
        preceding_parameter_ratio=float(bounds(a-1,q)[0]),
    )


if __name__ == "__main__":
    threshold = Fraction(124437,100000)
    results = [first_parameter(q,threshold) for q in [3,5,7,9]]
    payload = dict(
        comparison_threshold=str(threshold),
        arithmetic="Exact Fraction products; ignores favorable integer-rounding improvements.",
        monotonicity="Each D_j/B increases with a; r/B decreases, so the certified threshold increases once its numerator is positive.",
        results=results,
    )
    Path(__file__).with_name("odd_form_finite_check.json").write_text(json.dumps(payload,indent=2)+"\n")
    print(json.dumps([{k:v for k,v in row.items() if not k.startswith("exact_")} for row in results],indent=2))

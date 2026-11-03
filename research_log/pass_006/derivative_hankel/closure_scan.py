"""Exact endpoint verification of the derivative-Hankel all-size exclusion."""

from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
CAP = 2**64
BAR = F(124437, 100000)


def C(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def main():
    cert = json.loads(HERE.joinpath("odd_local_profile.json").read_text())
    small = json.loads(HERE.joinpath("small_outer.json").read_text())
    profile = cert["lower_profile"]
    middle = next(row for row in cert["rows"] if row["j"] == 6)
    assert middle["certified_rank"] == 132510
    assert middle["rational_pivot_stats"]["max_numerator"] == 27
    assert all(int(row["max_safe_squared_hadamard_bound"]) < 2**500
               for row in cert["rows"])
    rows = []
    finite_cases = 0
    finite_worst = None
    for p in range(2, 34):
        m = 2*p+1
        d = C(m, p)
        if 3*d > CAP:
            continue
        nmax = CAP//d
        if nmax % 2 == 0:
            nmax -= 1
        tp = F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))*d
        assert tp.denominator == 1
        tp = int(tp)
        rho3 = sum(r*C(m-3,p-j) for j,r in enumerate((3,9,3,0)))
        q = (next(row["padding_lower"] for row in small["results"] if row["p"] == p)
             if p <= 6 else sum(r*C(m-15,p-j) for j,r in enumerate(profile)))
        assert q > 18*d
        core = F(4*(3*d-rho3), q-18*d)
        assert core < BAR
        delta = q-3*tp

        def sufficient(n):
            if n == 3:
                return core
            if p == 2:
                return F(16*n-24, 40*n-30)
            rho = F(n*tp, 10)
            tau = q+(n-3)*tp
            assert tau > 6*n*d
            return F(4*(n*d-rho), tau-6*n*d)

        endpoint_n = 5 if delta < 0 and p >= 3 else nmax
        endpoint = sufficient(endpoint_n)
        assert endpoint < BAR
        limit = F(2,5) if p == 2 else F(4*d-F(2,5)*tp, tp-6*d)
        row = dict(p=p, d=d, maximum_odd_factor_size=nmax,
                   core_scalar_rank=rho3, core_padding_lower=q, single_koszul_padding=tp,
                   padding_difference_from_3tp=delta,
                   core_sufficient_c=str(core), core_sufficient_c_float=float(core),
                   odd_factor_ge5_worst_endpoint=endpoint_n,
                   odd_factor_ge5_sufficient_c=str(endpoint),
                   odd_factor_ge5_sufficient_c_float=float(endpoint),
                   odd_factor_infinite_limit=str(limit),
                   combined_sufficient_c=str(max(core,endpoint)),
                   combined_sufficient_c_float=float(max(core,endpoint)))
        rows.append(row)
        for n in range(3, min(83,nmax)+1, 2):
            score = sufficient(n)
            finite_cases += 1
            if finite_worst is None or score > F(finite_worst["sufficient_c"]):
                finite_worst = dict(p=p, n=n, sufficient_c=str(score), sufficient_c_float=float(score))
            assert score < BAR
    worst = max(rows, key=lambda row:F(row["combined_sufficient_c"]))
    result = dict(scope="All odd derivative-Hankel factor sizes N>=3, p>=2, matrix size N*binom(2p+1,p)<=2^64. Existing full-scalar certificates cover p=1; existing proof covers even N.",
                  target=str(BAR), field_sufficient="prime characteristic greater than2^250",
                  worst=worst, checked_outer_parameters=len(rows),
                  finite_range_checked_cases=finite_cases,
                  finite_range_worst=finite_worst, rows=rows)
    HERE.joinpath("closure_scan.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()

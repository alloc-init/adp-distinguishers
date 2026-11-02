"""Exact integer screens with coefficient dimension <= 30,000.

All scalar/padding formulae are imported from the audited fifth pass.
The primitive vector screen now covers every row count, not only a
near-balanced window.  All other filters retain their original scope.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import importlib.util
import json
from math import comb
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
FIFTH = HERE.parents[1] / "fifth_pass"
COEFFICIENT_CAP = 30_000
MATRIX_CAP = 2**64


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


pv = module("primitive_vector", FIFTH / "new_group_families/primitive_vector_scan.py")
colors = module("restricted_color_padding", HERE / "restricted_color_padding.py")


@lru_cache(maxsize=None)
def exact_primitive_padding(N, a, s):
    assert s >= 1 and 2*a <= N-5*s
    B = pv.P(N, a+1)
    cok = sum(value*pv.P(N-5*s, a+1-i)
              for i,value in enumerate(pv.kappa(s, a+1)))
    return 10*B-cok


@lru_cache(maxsize=None)
def quotient_primitive_padding_lower(N, a, s):
    """C/omega C is a quotient of C, so its dimension is at most dim C."""
    assert s >= 1 and N >= 5*s
    cok = sum(value*pv.C(N-5*s, a+1-i)
              for i,value in enumerate(pv.kappa(s, a+1)))
    return max(0, 10*pv.P(N, a+1)-cok)


def interval_passes(b, gamma, tau_lower):
    """Certify both endpoints of [1.244,1.245], using integers."""
    return (250*4*(gamma-b)+311*(tau_lower-6*b) >= 0
            and 200*4*(gamma-b)+249*(tau_lower-6*b) >= 0)


def filtered_grid(relative, score_key, coefficient_dimension, degree_bound=None):
    data = json.loads((FIFTH / relative).read_text())
    rows = data["rows"]
    kept = []
    for original in rows:
        row = dict(original)
        row["coefficient_dimension"] = coefficient_dimension(row)
        if degree_bound is not None:
            row["available_curve_degree_bound"] = degree_bound(row)
        if row["coefficient_dimension"] <= COEFFICIENT_CAP:
            kept.append(row)
    scored = [row for row in kept if row.get(score_key) is not None]
    scored.sort(key=lambda row: Fraction(row[score_key]), reverse=True)
    within_degree = [row for row in scored
                     if row.get("available_curve_degree_bound", COEFFICIENT_CAP + 1)
                     < COEFFICIENT_CAP]
    return dict(source=relative, original_cases=len(rows), retained=len(kept),
                best=scored[0] if scored else None,
                best_with_available_degree_bound=within_degree[0] if within_degree else None,
                counts_by_q=dict(Counter(str(row.get("q", len(row.get("mu", []))))
                                         for row in kept)), rows=kept)


def primitive_vectors():
    started = perf_counter()
    counts = Counter()
    best = {}
    best_by_degree = {}
    min_coeff_outside = {}
    exclusion_counts = Counter()
    unresolved_examples = {}
    unresolved_parameters = []
    restricted_color_exclusions = Counter()
    # s>=2 and sN<=30000 imply N<=15000.  The previous dimension
    # proof P(72,36)>2^64 bounds a<=34.  a<n is the module range.
    for N in range(4, COEFFICIENT_CAP // 2 + 1, 2):
        for a in range(1, min(N // 2, 35)):
            A, B = pv.P(N, a), pv.P(N, a + 1)
            if B > MATRIX_CAP:
                continue
            for s in range(2, min(COEFFICIENT_CAP // N, MATRIX_CAP // A) + 1):
                counts["all_matrix_and_coefficient_admissible"] += 1
                b = min(s * A, B)
                r = pv.P(N - 1, a)
                rho = B - max(0, pv.P(N - s, a + 1))
                gamma = rho + r
                if 2*a <= N-5*s:
                    region_all = "exact_padding"
                    tau_lower = exact_primitive_padding(N, a, s)
                else:
                    region_all = ("outside_independent_five_rows" if 5*s>N
                                  else "unresolved_lefschetz")
                    t = min(s, (N-2*a)//5)
                    tau_lower = 6*rho
                    if t >= 1:
                        tau_lower = max(tau_lower, exact_primitive_padding(N, a, t))
                    u = min(s, N//5)
                    if u >= 1:
                        tau_lower = max(tau_lower, quotient_primitive_padding_lower(N, a, u))
                # Supplied hybrid_model_writeup.txt, section 4 of the
                # recursive K_(2;5) bound. Round the rational lower bound
                # upward because padding rank is an integer.
                universal_numerator = 216*b-7*(b-rho)+18*max(0,2*b-3*rho)
                tau_lower = max(tau_lower, (universal_numerator+35)//36)
                passed = interval_passes(b, gamma, tau_lower)
                if not passed:
                    color_bounds = colors.all_lower_bounds(N,a,s)
                    if color_bounds:
                        strongest = max(color_bounds, key=color_bounds.get)
                        tau_lower = max(tau_lower, color_bounds[strongest])
                        passed = interval_passes(b, gamma, tau_lower)
                        if passed:
                            restricted_color_exclusions[strongest] += 1
                exclusion_counts[region_all+"_total"] += 1
                exclusion_counts[region_all+("_certified_pass" if passed else "_unresolved")] += 1
                if not passed:
                    unresolved_parameters.append([N, a, s])
                    item = dict(N=N, a=a, s=s, source=s*A, target=B, b=b,
                                r=r, rho=rho, gamma=gamma, padding_lower=tau_lower,
                                coefficient_dimension=s*N, curve_degree=s*N-1)
                    if (region_all not in unresolved_examples
                        or s*N < unresolved_examples[region_all]["coefficient_dimension"]):
                        unresolved_examples[region_all] = item
                if gamma >= b:
                    counts["gate_at_least_b"] += 1
                    continue
                counts["gate_deficit"] += 1
                exclusion_counts["gate_deficit"+("_certified_pass" if passed else "_unresolved")] += 1
                if 5 * s > N:
                    region = "outside_independent_five_rows"
                    counts[region] += 1
                    row = dict(N=N, a=a, s=s, source=s*A, target=B, b=b,
                               r=r, rho=rho, gamma=gamma, coefficient_dimension=s*N,
                               curve_degree=s*N-1)
                    if region not in min_coeff_outside or s*N < min_coeff_outside[region]["coefficient_dimension"]:
                        min_coeff_outside[region] = row
                    continue
                row = pv.one(N, a, s)
                assert row is not None
                assert row["gamma"] == gamma
                row.update(coefficient_dimension=s*N, curve_degree=s*N-1)
                region = "exact_padding" if row["padding_exact"] else "unresolved_lefschetz"
                counts[region] += 1
                if region not in best or Fraction(row["necessary_c"]) > Fraction(best[region]["necessary_c"]):
                    best[region] = row
                key = str(a)
                if key not in best_by_degree or Fraction(row["necessary_c"]) > Fraction(best_by_degree[key]["necessary_c"]):
                    best_by_degree[key] = row
                if not row["padding_exact"]:
                    if region not in min_coeff_outside or s*N < min_coeff_outside[region]["coefficient_dimension"]:
                        min_coeff_outside[region] = row
    intervals = []
    for N,a,s in unresolved_parameters:
        if intervals and intervals[-1][:2] == [N,a] and intervals[-1][3]+1 == s:
            intervals[-1][3] = s
        else:
            intervals.append([N,a,s,s])
    assert sum(hi-lo+1 for N,a,lo,hi in intervals) == len(unresolved_parameters)
    return dict(scope="All even 4<=N<=15000; 1<=a<N/2; s>=2; sN<=30000; max(source,target)<=2^64",
                counts=dict(counts), best=best, best_by_degree=best_by_degree,
                smallest_coefficient_unresolved=min_coeff_outside,
                sufficient_interval=["311/250", "249/200"],
                exclusion_counts=dict(exclusion_counts),
                additional_restricted_color_exclusions=dict(restricted_color_exclusions),
                smallest_coefficient_unexcluded=unresolved_examples,
                unexcluded_parameter_intervals_N_a_smin_smax=intervals,
                unexcluded_ranges={str(a): dict(
                    cases=sum(v[1]==a for v in unresolved_parameters),
                    min_N=min(v[0] for v in unresolved_parameters if v[1]==a),
                    max_N=max(v[0] for v in unresolved_parameters if v[1]==a),
                    min_s=min(v[2] for v in unresolved_parameters if v[1]==a),
                    max_s=max(v[2] for v in unresolved_parameters if v[1]==a))
                    for a in sorted(set(v[1] for v in unresolved_parameters))},
                seconds=perf_counter()-started)


def primitive_first_syzygy():
    """Exhaust the a=q, source<=target first-syzygy construction.

    This only tests whether the old first-syzygy certificate has a gate
    deficit.  Failure is not an upper bound on all possible deficits.
    """
    rows = []
    for q in range(3, 35, 2):
        # a=q and a+q<=N/2 require N>=4q. P(N,q) increases with N.
        if 2 * pv.P(4*q, q) > COEFFICIENT_CAP:
            break
        for N in range(4*q, COEFFICIENT_CAP + 1, 2):
            coeff = pv.P(N, q)
            if 2*coeff > COEFFICIENT_CAP:
                break
            target = pv.P(N, 2*q)
            if target > MATRIX_CAP:
                continue
            for s in range(2, min(COEFFICIENT_CAP // coeff, target // coeff, coeff) + 1):
                r = pv.P(N-q, q)
                deficit = comb(s+1, 2)-r
                rows.append(dict(N=N, q=q, a=q, s=s, coefficient_dimension=s*coeff,
                                 source=s*coeff, target=target, curve_rank=r,
                                 first_syzygy_kernel=comb(s+1, 2),
                                 certified_gate_deficit=deficit,
                                 padding_first_syzygy_available=(5*s<=coeff)))
    return dict(cases=len(rows), positive_deficits=sum(row["certified_gate_deficit"]>0 for row in rows),
                best=max(rows, key=lambda row: row["certified_gate_deficit"]), rows=rows)


def run():
    started = perf_counter()
    result = dict(coefficient_cap=COEFFICIENT_CAP, matrix_cap=MATRIX_CAP)
    result["primitive_vectors"] = primitive_vectors()
    result["primitive_higher_first_syzygy"] = primitive_first_syzygy()
    for name, relative, key, dimension, degree in [
        ("odd_forms", "nonfree_syzygies/finite_bounds.json", "certified_necessary_ratio",
         lambda r: comb(r["n"], r["q"]), lambda r: r["n"]**r["q"]-1),
        ("odd_row_stacks", "new_quiver_families/stacked_odd_forms_bounds.json", "score",
         lambda r: r["s"]*comb(r["n"], r["q"]), lambda r: r["s"]*r["n"]**r["q"]-1),
        ("odd_row_stacks_cubic", "new_quiver_families/stacked_cubic_pooled_bounds.json", "score",
         lambda r: r["s"]*comb(r["n"], r["q"]), lambda r: r["s"]*r["n"]**r["q"]-1),
        ("isotypic_q3", "new_graded_families/isotypic_sector_scan.json", "cubic_ratio",
         lambda r: comb(r["n"]+2, 3), lambda r: 3*(comb(r["n"]+2, 3)-1)),
        ("isotypic_higher", "new_graded_families/higher_isotypic_scan.json", "cubic_ratio",
         lambda r: comb(r["n"]+len(r["mu"])-1, len(r["mu"])),
         lambda r: len(r["mu"])*(comb(r["n"]+len(r["mu"])-1, len(r["mu"]))-1)),
    ]:
        result[name] = filtered_grid(relative, key, dimension, degree)
    result["seconds"] = perf_counter()-started
    (HERE / "coefficient_cap_scan.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({key: ({k:v for k,v in value.items() if k not in ("rows", "best_by_degree", "unexcluded_parameter_intervals_N_a_smin_smax")}
                            if isinstance(value,dict) else value)
                      for key,value in result.items()}, indent=2))


if __name__ == "__main__":
    run()

# Finite optimization checkpoint — theoretical scale only

2 November 2026. Research stopped at the user's request. The completed
searches below enforce curve degree<2^240, but **do not** meet the newly
clarified practical linear-algebra scale of approximately2^64. Their
ambient matrix dimensions are vastly larger. No new practical adverse
tester at that scale has been established by this branch.

The search optimizes proved upper-response bounds, not the unknown exact
ranks of the testers. The result is a finite exact-arithmetic parameter
search with explicit exclusions of unsearched tails; it is not a claim
that the construction or the underlying mathematical problem is optimal.

## Completed results

| Bound/construction | Best p | Odd degree/factor count | Common auxiliary a | Supremum certified by this bound |
|---|---:|---:|---:|---:|
| Single form, original base-n curve |319|5|38664253055568|5.034038479041896|
| Single form, efficient combinadic curve |325|5|100352881617831|5.047396012509183|
| Five vector factors, uniform finite error |326|5|38497024189745|5.051537547004444|
| Five vector factors, simple weighted error |328|5|38450033479978|5.0549673031633935|

Every listed curve degree is strictly below2^240. The last row uses the
simple weighted formulas

    G=1-delta+R+(Q/a)[(m^2-1)delta/2+(m+1)/2],
    U=theta+(Q/a)[((5m)^2-1)(10-theta)/2+5(5m+1)].

These are valid but slightly weaker than the subsequently derived exact
scalar weighted moment and the exact padding moment. Those later
refinements were not optimized before the pause.

The strongest explicitly saved rational certificate is

    p=328, Q=5, a=38450033479978, c=50549/10000=5.0549,
    upper normalized joint margin = -0.0000008225114714254821... .

Its exact fractions and degree are in
`finite_weighted_best_certificate.json`. This is a theoretical
counterexample to that padding ratio, not a practical-size construction.
For this tensor-vector tester, even the elementary central-binomial bound
shows log2 of its ambient dimension exceeds3.8·10^14, far above64.

For the weighted search, seven factors were close but weaker:
p=133 gave5.054857161994672. Three factors peaked at p=19 with
1.198945026685019. Very large p cannot rescue the three-factor choice:
for p>=81, delta_p<=1/16, already below the actual-curve-rank floor.

## Files and validation

- `finite_optimization.py` and `finite_optimization_240.json`: original
  curve, completed in14.5 seconds.
- `finite_optimization.py --efficient-curve` and
  `finite_optimization_240_combinadic.json`: audited efficient curve,
  completed in15.9 seconds.
- `finite_tensor_optimization.py` and `finite_tensor_optimization_240.json`:
  tensor-vector curve,3073 parameter cases and1539 exact theta evaluations,
  completed in22.2 seconds.
- `finite_weighted_optimization.py` and
  `finite_weighted_optimization_240.json`: simple weighted bound,
  completed in105.9 seconds.
- `finite_tensor_505_certificate.json`: a buffered c=5.05 certificate with
  a239-bit curve degree, derived before the weighted run.
- `quantitative_independent_audit.md`: checks the actual GL6 map, Kostant
  weights, normalization, positive-characteristic rank direction, and all
  earlier finite c=3,4,5 certificates.

Every theta evaluation uses the independently audited exact5x5 moment
formula. Bounds, comparisons, curve-degree tests, and maximum selection
use rational/integer arithmetic. Printed decimal values are summaries;
the saved rational fractions are the certificates. No enormous tester
matrix was constructed, and no sampled rank was used as an upper bound.

## Search limits

For fixed p and odd Q, increasing a improves both finite response bounds,
so the search uses the largest integer a allowed by the degree ceiling.
The following exact exclusions keep the search finite:

1. If delta_p<=2^(-Q-1), the curve-rank floor already makes the gate
   deficit bound nonpositive. Delta_p decreases with p.
2. For the uniform tensor bound, eta_(5m)>=1 implies U>=10 and a certified
   ratio at most1/2. For the weighted bound the sufficient test is
   (Q/a)((5m)^2-1)/2>=1. These quantities increase with p.
3. The condition a>=5m and the degree ceiling imply
   5·51^Q<2^240, excluding every odd Q>=43. Each remaining Q was checked,
   including those whose first p was already excluded.

The single-form searches use the corresponding a>=5mq and degree tests.
These exclusions concern competitive values of the implemented bound;
they say nothing about improvements obtainable from sharper mathematics
or other families.

The efficient-curve proof and the rectangular Schur-sector proposal were
independently checked in outline. **No rectangular-sector optimization was
started.** The characteristic-dependent even-form nilpotence construction
was dropped because it violates the user's degree-much-smaller-than-field
condition; only its scope obstruction is retained in the adjacent directory.

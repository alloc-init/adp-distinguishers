# New-family search after the user redirected priorities

Pass paused at the user's request. The amplified examples are theoretical:
their matrix sizes vastly exceed the practical ceiling of approximately
2^64, even when their curve degrees fit the 256-bit characteristic. Start
with the [construction guide](odd_wedge_amplification/READING_GUIDE.md).

The main result is the [odd-form amplification](odd_wedge_amplification/amplification_derivation.md).
Its necessary padding ratios are formally unbounded, and its
[exact finite certificates](odd_wedge_amplification/finite_amplifier_bounds.md)
defeat ratios 3, 4, and 5 with curve degrees below 2^240. In particular the
c=5 certificate has degree below 2^234, meeting the user's characteristic
constraint. The two independent amplification audits are alongside the
proof. See [../SUMMARY.md](../SUMMARY.md) for scope and current status.

The simpler [odd exterior-form family](odd_exterior_forms/theorem.md) first
raised the necessary formal ratio to 16/7. Its multilinear product-rank
lemma and free-exterior-module argument also support the amplified family.
The coefficient representation is Λ^q V, whose decomposable orbit has
smaller rank than a generic coefficient; the earlier standard-vector
constant-rank Pieri exclusions do not apply.

Other constructions and restrictions:

- `osculating_odd_forms/`: low-degree SL2 Cartan restriction. Small q=3
  full-nc witnesses are encouraging, but q>=5 has a common-kernel
  obstruction; no unrestricted full-nc theorem is asserted.
- `symmetric_hankel/`: symmetric Hankel restrictions and SL2 module
  projections. Some genuine actual gate deficits, but tested padding
  responses are too large to improve the ratio.
- `bigraded_sylvester/`: two-factor mixed multiplication with a proof of
  full nc rank and exact scalar/gate formulas. Modular padding probes are
  lower certificates, not exact generic-rank claims.
- `../second_pass/correlated_families/`: coefficient gluing in exterior
  stacks; a generic five-mask image argument explains the tested obstruction.
- `../second_pass/quadratic_stacks/`: quadratic row/hook constructions,
  including an exact polynomial-kernel calculation for the small row case.
- `even_forms_positive_characteristic/`: scope obstruction. The proposed
  nilpotence mechanism requires degrees incompatible with the user's
  degree-much-smaller-than-characteristic assumption.

All experiments are calibrated before large matrix computations. Exact
rank bounds, representation upper bounds, and modular lower witnesses are
kept distinct.

Later extensions and the paused state are indexed in
[finite_optimization_summary.md](odd_wedge_amplification/finite_optimization_summary.md).
The strongest saved degree-admissible certificate defeats c=5.0549, but its
matrix dimension is vastly above 2^64. The rectangular Schur-sector draft
awaits final independent review and has no optimized finite certificate.

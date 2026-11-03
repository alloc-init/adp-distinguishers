# New classical-group and Jordan families

This branch searched outside the earlier GL single-cell, odd exterior,
multigraded and rectangular constructions. It produced one new family
with a proved finite actual gate deficit, and practical-size exclusions
for two other low-rank-curve mechanisms. It establishes no stronger
padding ratio than 1.24437.

- [`primitive_gate_deficit.md`](primitive_gate_deficit.md): new primitive
  symplectic row stack, matrix dimensions 67298 by 66792, full nc rank
  66792, actual curve rank 950, gamma<=66752. Its polynomial curve has
  degree 4474997. The retained padding certificate forces only the weak
  ratio 80/131219, so this is a new gate-deficit example, not an improved
  ADP threshold.
- [`primitive_symplectic_draft.md`](primitive_symplectic_draft.md): the
  general primitive quotient family, exact marked-rank formula, actual
  spanning curve, and a further unresolved stacked candidate. Despite
  the historical filename, the marked-rank and curve statements are now
  independently audited.
- [`clifford_forms.md`](clifford_forms.md): higher Clifford forms have
  isotropic marks of rank about 2^(-q) times the half-spin dimension and
  an explicit low-degree spanning curve, but every canonical product
  family within 2^64 is excluded below the known ratio.
- [`five_direction_exclusion.md`](five_direction_exclusion.md): the
  underlying theorem. Five anticommuting invertible directions, or a
  six-direction maximal Boolean profile, give a sufficient ratio
  5456/4651≈1.173081. This also excludes every full symmetric factor
  Sym_L with L>=3, using fixed bounded-minor certificates.
- [`jordan_exclusion.md`](jordan_exclusion.md): Jordan multiplication
  A:X↦AX+XA on Sym_n is a different full-scalar factor with actual
  relative marked rank 2/(n+1). A block argument and small retained
  integer minors exclude the entire product-curve family within 2^64
  at 29185/23508≈1.2414923. For n>=5 the exclusion applies to every
  actual spanning curve. The characteristic proof covers all primes
  greater than 2^210.
- [`primitive_vector_result.md`](primitive_vector_result.md): the linear
  coefficient subfamily admits a rigorous padding bound from the
  ordinary exterior ranks before and after a degree-two shift. A finite
  screen under the size cap gives a best retained ratio about
  0.885108, with exact actual gate and padding responses at that point
  and throughout a proved spectator-Lefschetz region. Its needed exact canonical ranks are proved by the actual
  cross-Casimir calculation in [`row_casimir_exact.md`](row_casimir_exact.md),
  including transfer to every prime greater than 3s+12.

`jordan_bounds.py` rechecks the retained minors and exact sufficient-ratio
calculations using the existing `research_log/pass_001/audit_extensions/.venv`
NumPy environment. `six_direction_witness.py` reconstructs the full
symmetric-factor witnesses. The scripts labeled `probe` are exploratory
lower-rank calculations; none is used as a sampled generic upper bound.

Downloaded references are Peter Woit's *The Spinor Representation*
(`literature/woit_spinor_representation_2012.pdf`) and Tseng–Yau's
*Cohomology and Hodge Theory on Symplectic Manifolds: II*
(`literature/tseng_yau_primitive_cohomologies_2012.pdf`, arXiv:1011.1250).
The new algebraic rank bounds are proved in the notes; the references
supply standard representation and Lefschetz background.

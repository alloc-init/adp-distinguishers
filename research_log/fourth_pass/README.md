# Fourth pass: matrix size at most 2^64

Resumed from commit 183756c after revalidating the active goal and the
repository's new location `/home/user/Programming/adp-distinguishers`.
The user's clarified practical size ceiling is now explicit in every
finite search. The earlier theoretical amplification result remains;
field-degree admissibility alone is not practical matrix-size feasibility.

Current results:

- [Amplification proof barrier](amplification_size_barrier/README.md): a
  nonzero top exterior product already forces size beyond 2^64 for the
  core amplified multigraded family with p>=2 and total auxiliary degree
  at least three. Exact smaller central-pair computations are included.
  This is a barrier for the free-module proof, not an actual-rank exclusion.
- [Finite odd-form witnesses](finite_odd_forms/README.md): stronger explicit
  symplectic/disjoint-block lower witnesses feed rigorous scalar and
  padding upper bounds. Exact scans enforce the matrix-size ceiling.
- [Rectangular Schur sectors](rectangular_sectors/independent_audit.md):
  the earlier draft passed complete independent review. New diagonal
  product witnesses and a 96-case finite scan are in the same directory.
  The strongest resulting bound is about 0.47458, below 1.24437.
- [Exact asymptotic limits](rectangular_sectors/exact_limit.md): the same
  free-module embeddings give matching lower and upper rank limits. The
  actual gate is also determined asymptotically for the unamplified odd,
  multigraded, and rectangular families; their formal threshold c_Q is exact.
- [Full-scalar factors](small_size_families/full_scalar_factor.md): sufficient
  ratios for every actual curve in K_(p;2p+1) tensor R with full-scalar R.
  [Product marks](small_size_families/product_mark_full_scalar.md) improve
  the bound and exclude factors with at most four coefficient directions
  at c=8/7. A [commutative-quotient bound](small_size_families/commutative_quotient.md)
  handles a separate shared-interface class.

All finite formulas use exact integer or rational arithmetic. Small
modular checks validate explicit witnesses; they are never used as
upper bounds for generic ranks. No enormous tester matrix is constructed.

The pass ends at the [documented mathematical frontier](RESEARCH_FRONTIER.md).
No stronger practical-size counterexample has been established, and no
universal sufficiency claim is inferred from the finite scans.

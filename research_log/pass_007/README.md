# New family sources under both practical limits

2 November 2026. This pass searches beyond the families settled in the
sixth pass. Admissible original curves have at most 30,000 consecutive
coefficient slots, and matrix size is bounded independently by 2^64.
The intended characteristic is greater than 2^250. No stronger necessary
ratio than the supplied approximately 1.24437 has yet been proved.

The main new unresolved sources are products of primitive quotient maps
and short cubic curves with certified nc-full support. A viable construction means that
its curve, nc rank, and budgets are justified. It does not mean its
padding response is adverse enough to exceed the barrier.

The [remaining mathematical questions](RESEARCH_FRONTIER.md) quantify the
gap in the surviving certificates and identify what a further advance
would need to establish.

## New families with proved gate deficits

[Balanced quotient products](quotient_exterior_families/README.md) take
an odd tensor product of vector maps in exterior algebras modulo separate
quadratic alternating relations. The factors include maximal-rank
relations in odd ambient dimension. There are 24 individually balanced
products satisfying both caps, and ten have a proved actual-curve gate
deficit. Their full nc ranks and minimal-degree spanning curves are proved.
Two of the 24 products are subsequently excluded by the exact smallest-pair
calculation; the other 22, including all ten proved deficit cases, remain
unresolved.

| Example | Matrix size | Curve degree | Proved gate upper bound / nc rank |
| --- | ---: | ---: | ---: |
| Three ambient-13 quotient factors | 1,003,003,001 | 2,196 | 0.974540 |
| Three ambient-22 quotient factors | 34,926,020,493,949,376 | 10,647 | 0.863115 |

The best necessary-ratio certificate is only 0.138663. A new flat
relation degeneration supplies stronger preceding-rank and kernel-image
witnesses. There is also a precise limit to the existing cubic-only
method: even its strongest possible image estimate cannot certify a
ratio above 1.122443 on these 24 products. Additional relations or a
different rank argument are needed; this does not exclude their actual
responses. Read the [independent audit](quotient_exterior_families/independent_audit.md).

A subsequent [primitive-pair calculation](quotient_exterior_families/even_pair_obstruction.md)
proves that two same-parity primitive factors cannot be treated as a
scalar-invertible factor. The smallest pair has exact generic scalar
rank 169 in size 196. Larger identical pairs have explicit branching
upper bounds; their multiplicity-space ranks remain unresolved. This
identifies a concrete obstacle to transferring the easier mixed-family
exclusions to these products.

[Short cyclic cubic curves](restricted_curve_families/README.md) interpolate
decomposable forms whose monomial support has a verified perfect matching.
This proves full nc rank without assuming it survives an arbitrary
coefficient restriction. At ambient dimension 23, the unamplified tester
has size 1,144,066, degree at most 204, and gate at most 1,094,684.
Its current necessary-ratio certificate is approximately 0.0431744.

The same construction admits a central Koszul amplification of size
18,446,693,477,654,742,300, just below 2^64, with degree at most 9,634.
Its generic responses remain open. This is a concrete family that fits
the actual degree budget even though the earlier full coefficient
amplifiers did not.

For the original cubic osculating restriction at ambient dimension 23,
a monomial degeneration proves nc rank at least 1,123,722. Its degree is
only 60 and its gate is at most 1,094,684, establishing a deficit of at
least 29,038 without assuming full nc rank. The current necessary-ratio
certificate is approximately 0.0247280. The restriction can have larger nc rank than its
degeneration; no equality is presumed.

## New sources that can already be excluded

The [Lie-orbit branch](lie_orbit_families/README.md) proves that every central
Koszul amplification of a nontrivial irreducible sl2 representation under
the matrix-size limit satisfies the local inequality at sufficient ratio
0.428850224. Its exact pure-mark gate reduces to a four-direction local
calculation. Highest-weight degeneration extends the lower bound to every
spanning curve. The [independent audit](lie_orbit_families/independent_audit.md)
checks the proof and finite coverage.

The [rank-two overlap-skew curves](overlap_skew_curves/README.md) have odd
factor size N, exactly N coefficients, and degree N-1. Both counts are
minimal for a rank-two curve with full nc rank N. An explicit size-two
blowup proves nc fullness. Small exact scalar profiles, a Hankel block
decomposition, and the alternating-core padding certificate exclude all
25,159 admissible amplified cases at sufficient ratio 1.220950859.
This bound applies to every spanning curve of each full coefficient space.
See the [proof](overlap_skew_curves/exclusion.md) and
[independent audit](overlap_skew_curves/independent_audit.md).

The [full two-form wedge family](even_wedge_amplification/README.md)
is also excluded after central Koszul amplification. Decomposing exterior
powers into symplectic-pair occupancy blocks lets the earlier Catalan
padding proof apply. All 527 pairs satisfying the coefficient-dimension
and matrix-size caps pass at sufficient ratio 1.050459936. This covers
every spanning curve, including possible curves shorter than the explicit
interpolation construction.

Small original osculating cubic cases at ambient dimensions
5,7,9,11,13 are also excluded uniformly over curves using rational
weight-block certificates. These finite exclusions are not extrapolated
to the larger viable osculating cases above.

The [mixed primitive–Koszul construction](primitive_paired/README.md)
replaces the outer ordinary Koszul factor by a balanced primitive quotient
map. Its minimum-degree curve gives 1,278 proved gate deficits among
1,337 admissible parameters. Nevertheless, all 1,337 are excluded for
every spanning curve at sufficient ratio 1.209474188. Exact primitive
padding reduces to active spaces of dimensions five and six. A further
seven-direction witness, extended through Boolean spectator blocks,
closes the last 22 cases. There is a proved dimension obstruction to
obtaining that improvement with only six primitive directions.

The [full matrix-factor endpoint](primitive_paired/matrix_endpoint.md)
is separately excluded across all 231 parameters at 1.147678887. A
two-by-two scalar blowup and a marked matrix corner suffice. Together,
these results evaluate the complete balanced-primitive outer factor with
a complementary ordinary Koszul pair, including its endpoint. Read the
[independent audit](primitive_paired/independent_audit.md).

## The adjoint source is now excluded

[The full sl_n adjoint construction](lie_orbit_families/adjoint_sl_n.md)
uses an explicit rank-one square-zero matrix curve spanning sl_n in the
minimal possible degree n^2-2. Applying the adjoint representation gives
actual mark rank 2n-2. The unamplified family is excluded at 2/(n+1).
Central amplification has exactly `(2p+1)(n^2-1)` slots. A new
[block decomposition](lie_orbit_families/adjoint_blocks/README.md) retaining
the minimal-nilpotent mark, together with certified five-color padding,
excludes all 960 admissible pairs with p>=2 at sufficient ratio
0.722330224. The p=1 family is scalar-full. Degenerating arbitrary nonzero
marks to the minimal orbit extends the exclusion to every spanning curve.

The proof uses two- and three-dimensional fundamental blocks. Restricting
only to a principal sl2 would not retain the marked curve; the explicit
block calculation resolves that issue. Universal Jacobi and padding-kernel
identities remain in the construction note as structural results.

## Reproducibility and scope

The new full-space finite exclusions can be read together as follows.
All constants are sufficient ratios, rounded upward here, and are below
the supplied barrier. None is claimed optimal.

| Amplified family | Finite cases | Sufficient ratio |
| --- | ---: | ---: |
| Full adjoint sl_n, p>=2 | 960 | 0.722330224 |
| Full two-form wedge maps | 527 | 1.050459936 |
| Primitive quotient with Mat_n | 231 | 1.147678887 |
| Primitive quotient with nontrivial Koszul pair | 1,337 | 1.209474188 |
| Minimal-degree rank-two skew curves | 25,159 | 1.220950859 |

The irreducible sl2 exclusion additionally covers the entire capped
representation family at 0.428850224. Proper coefficient restrictions
remain separate questions; their masks need not retain these witnesses.

All theorem-level upper ranks come from identities or proved kernel maps.
Modular samples are explicitly labeled lower observations. New field-uniform
lower certificates use exact rational pivots or bounded integer minors.
Large tester matrices are not constructed. Every substantial computation
was calibrated; portable matching certificates and their independent
verification accompany the largest support graphs.

The branch notes give commands and saved exact output. The new arithmetic
uses standard-library Python; the exploratory overlap-skew probes reuse
the existing NumPy environment. No new package was installed. Retrieved
primary papers are saved and indexed in [literature](../../literature/README.md).

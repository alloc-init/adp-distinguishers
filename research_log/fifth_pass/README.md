# New families under the practical matrix-size ceiling

**Subsequent result:** the [sixth pass](../sixth_pass/README.md) excludes all
1,185 paired-family cases described below, including explicit Hankel
restrictions with fewer than 30,000 coefficients. The frontier in this note
records the state at the end of the fifth pass.

2 November 2026. This pass searches for a stronger necessary padding ratio
within matrix size 2^64 and curve degree much smaller than the approximately
256-bit characteristic. **No stronger practical-size obstruction is proved.**
It does produce new valid families, a finite actual-gate deficit, an explicit
surviving parameter range, and methods that go beyond the previous free-module
barrier. The earlier formal unbounded-ratio theorem remains separate.

## The principal surviving family

The [noncentral paired Koszul family](new_graded_families/noncentral_paired_family.md)
is

    K_(p;2p+1) tensor K_(a;n) tensor K_(n-a-1;n),
    N=binom(2p+1,p) binom(n,a) binom(n,a+1).

Its matrix size grows polynomially in n for fixed a, while its pure-curve
rank ratio tends to zero. A degree-(2p+1)n^2-1 curve spans every coefficient
direction. The paired factor contains an invertible scalar matrix, but its
commuting graded action prevents the five/six-direction exclusion from
applying. Pure marks minimize the generic triangular gate over every
nonzero coefficient, so they are the appropriate marks to investigate.

An exact diagonal-complex calculation gives both scalar bounds and a stronger
actual-gate lower bound. The initial screen left 34,485 triples in degrees
a=1,2,3. A subsequent [padding specialization](new_quiver_families/paired_rank5_exclusion.md)
excludes all 33,300 surviving a=1 cases. The final frontier is **1,185 triples
in 20 contiguous windows**: a=2 with p=13,...,24, and a=3 with p=13,...,20.
The screen uses the conservative rounded-down target 1.24437.

These are candidates, not certified breaches. The smallest remaining tester
has size 12,829,700,276,316,000 at p=15,a=2,n=56. The current lower-response
bounds permit a threshold as high as about 1.362636 at p=19,a=2,n=80;
this is an upper limit on what is still possible from those bounds,
**not a necessary-ratio certificate**. The
[final parameter data](new_graded_families/noncentral_remaining_frontier.json)
retain every window and its endpoint bounds.

The exact windows, upper and lower responses, curve bounds, and small signed
matrix checks are retained in that directory. The missing quantity is the
generic padding rank in these low exterior degrees. The known cubic kernel
map vanishes at a=2 and is weak at a=3.

## Other new families and outcomes

| Family | Result of this pass |
| --- | --- |
| Primitive symplectic multiplication and row stacks | Full nc rank, audited actual marked-rank formula and spanning curves. A 67,298-sized example has nc rank 66,792 and gate at most 66,752. |
| Primitive vector stacks | Exact gate and a proved exact-padding region. Best checked exact threshold 0.885107857777. |
| Nonrectangular isotypic exterior sectors | 250 finite cases; best new nonrectangular necessary-ratio certificate about 0.481243. No exclusion of actual ranks. |
| Higher odd-form row stacks | Full nc rank, spanning curves, square compression, and new nonfree syzygy bounds. Best retained two-row certificate about 0.336264. |
| Higher Clifford forms | Canonical practical-size product families excluded; the main sufficient ratio is 1.173081. |
| Jordan multiplication on symmetric matrices | Canonical practical-size product families excluded at 1.241492258. For factor parameter n>=5 the bound covers every actual spanning curve. |
| Derivative-Hankel factors | All even factor sizes excluded at 1.173081, all odd sizes at least 85 at 1.242522. Small odd sizes remain partly open. |
| Independent cyclic/block additions | A diagonal-specialization lower bound explains why these do not improve bases already controlled by the curve-free inequality. |

Read the [group-family index](new_group_families/README.md),
[primitive finite example](new_group_families/primitive_gate_deficit.md),
[primitive vector result](new_group_families/primitive_vector_result.md),
[isotypic-sector proof](new_graded_families/README.md),
[odd-form stacks](new_quiver_families/stacked_odd_forms.md), and
[derivative-Hankel proof](new_quiver_families/README.md).

## The previous nonfree-kernel obstacle is partly resolved

The [cubic-syzygy theorem](nonfree_syzygies/README.md) constructs a universal
polynomial map whose image is always in the padding kernel. Its specialized
rank therefore gives a valid lower bound on the generic kernel. This detects
modules with three or four active generators even though their five-generator
socle product is zero. Exact rational elimination and an independent pivot
audit prove the small projection ranks in every odd characteristic.

For two-row odd-form stacks, the
[linear and cubic relations](new_quiver_families/stacked_universal_relations.md)
generate the entire canonical kernel. Weight-block calculations certify
this over the intended field using bounded integer minors. These relations
can be evaluated on nonfree modules; no full ten-generator product is needed.
The finite improvements remain below the supplied ratio.

An additional [cross-Casimir theorem](new_group_families/row_casimir_exact.md)
computes the actual canonical row-stack padding rank for every row count s,
in characteristic zero and every prime characteristic greater than 3s+12.
The proof identifies the actual operator DD^transpose, its integral
eigenvalues, and the exact characteristic transfer. It enables the primitive
quotient calculation; absent representation summands alone would not suffice.

## The remaining mathematical questions

1. Determine or usefully bound padding on the surviving noncentral paired
   family. The small exterior degrees are an advantage for representation
   calculations, but the existing universal cubic source is absent or small.
2. Determine higher-degree syzygy images for primitive symplectic stacks.
   The nc-rank and actual-curve questions are settled for this family; the
   finite gate-deficit example establishes that it is a real candidate class.
3. Outside the spectator-Lefschetz region, determine multiplication by the
   symplectic form on the ordinary row-padding cokernel. Inside that region
   both responses are now exact, so improving the old bound there requires
   a different tester rather than a better proof of the same ranks.
4. For odd-form and isotypic modules, improve the generic image estimates for
   the now-explicit universal relations. The remaining problem is their
   quantitative rank, not the existence of nonfree kernel contributions.

All rank samples are lower certificates. Generic upper bounds come from
identities, kernel maps, representation calculations, or proved quotients.
The large testers were never assembled. Calibrated computations use small
weight blocks and exact combinatorial formulas. Reproduction commands and
independent audits accompany each construction. References retrieved during
the pass are saved and indexed in [literature](../../literature/README.md).

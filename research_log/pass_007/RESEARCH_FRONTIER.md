# Remaining questions after the new-family search

2 November 2026. No practical-size family in this pass is proved to
require a ratio above the supplied approximately 1.244374632. There are
new valid low-degree families with proved gate deficits, as well as
complete exclusions of several other new sources. The
[pass index](README.md) separates those outcomes and links the proofs.

The actual curve-degree cap and the matrix-size cap are both enforced.
Full-space exclusions do not automatically exclude proper coefficient
restrictions. Conversely, the short cubic construction proves its nc
rank after restriction, so its admissibility does not rest on such an
automatic transfer.

## The unresolved sources with concrete witnesses

**Several primitive quotient factors.** Odd products of individually
balanced vector maps modulo separate symplectic quadratic relations
give 24 capped new products. Two are excluded by the final pair
calculation, leaving 22 unresolved; ten have proved actual gate deficits.
For three ambient-22 factors, the square size is
34,926,020,493,949,376 and the curve degree is 10,647. Full nc rank
is proved, while the current gate upper bound is about 0.863115 of
that rank. The necessary-ratio certificate is only 0.138663.

The flat-relation degeneration strengthens both the preceding scalar
differential and the universal cubic kernel map. Its essential limit
is quantitative: the cubic source has insufficient dimension to certify
a ratio above 1.122443 anywhere in these 24 products, even if its image
were estimated perfectly and the gate upper bound were zero. This is
a proved limitation of that certificate, not an exclusion of the actual
family. Resolving it needs other padding-kernel contributions, a new
generic-rank argument, or a sufficiently strong independent lower bound
to exclude the family. See the [construction and method ceiling](quotient_exterior_families/README.md).

A final structural check rules out one simple way to transfer the mixed
family exclusion: two primitive factors of the same ambient parity
never supply an invertible scalar factor. A generic symplectic-pencil
normal form leaves a product of SL2 groups, and the target contains
irreducible summands missing from the source. The smallest pair has
exact generic scalar rank 169 in size 196. The full branching upper
bound for two ambient-22 factors is 101,099,264,002 in size
106,847,919,376. For that larger pair, attaining the allowed ranks on
the multiplicity spaces is not proved. This is a specific remaining
generic-rank question, rather than an assumption of maximal rank.
See the [primitive-pair obstruction](quotient_exterior_families/even_pair_obstruction.md).

**Short decomposable cubic curves.** Interpolation through cyclic local
monomial supports gives a single decomposable curve of degree at most
204 at ambient dimension 23. A retained perfect matching proves full
nc rank 1,144,066. The gate upper bound 1,094,684 is a genuine deficit.
The same source admits a central Koszul amplification of size
18,446,693,477,654,742,300 and degree at most 9,634. Its generic scalar,
gate, and padding responses have not been determined well enough to
settle the barrier.

The original cubic osculating curve is shorter still: degree 60.
A verified monomial degeneration has nc rank 1,123,722, which suffices
to prove its gate deficit without asserting full nc rank for the
original restriction. The degeneration is not assumed to retain all
of its original nc rank. Both unamplified cubic certificates remain
weak. See the [restricted-curve note](restricted_curve_families/README.md)
and its portable matching/Hall witnesses.

## How large the remaining upper-bound gap is

The following comparison uses c=1.24438, slightly above the supplied
barrier. Holding the current gate certificate fixed, a sufficient route
to a stronger necessary ratio would be a strict padding upper bound
below the last column. Each quantity is normalized by the proved nc
rank, or by its certified lower bound in the osculating case.

| Witness | Gate upper / b | Current padding upper / b | Padding upper needed / b |
| --- | ---: | ---: | ---: |
| Three ambient-22 quotient factors | 0.863115 | 9.948733 | <6.440012 |
| Unamplified cyclic cubic, ambient 23 | 0.956837 | 9.998995 | <6.138747 |
| Osculating cubic, ambient 23, nc lower bound | 0.974160 | 10.180018 | <6.083064 |

The threshold is `6+4(1-G/b)/c`. These comparisons do not claim that
the required padding upper bounds are true or attainable. They quantify
why another parameter sweep of the existing certificate would not by
itself resolve these examples. Improving the gate certificate is a
separate possible route.

For amplified short cubic restrictions, the immediate missing step is
already an informative finite generic response bound. The unrestricted
odd-form asymptotic theorem does not establish its finite responses.
Proving perfect matchings for cyclic supports in all larger odd ambient
dimensions is an additional combinatorial question; the saved finite
matchings through 23 are not extrapolated.

## What the completed exclusions add

The new sufficient bounds exclude full amplified irreducible sl2,
full amplified adjoint sl_n, minimal-degree rank-two skew curves,
full two-form wedge amplification, and the balanced primitive factor
with a complementary ordinary Koszul pair or a full matrix factor.
Their finite screens cover 28,214 parameter pairs, in addition to the
general irreducible sl2 argument. All have independent mathematical
audits and reproducible local certificates.

The primitive paired source illustrates why a gate deficit alone is
insufficient: 1,278 actual-curve deficits coexist with a proof that every
member satisfies the joint inequality below the existing barrier. Its
last 22 cases required a new seven-direction padding witness; six
directions provably could not provide that gain. The Boolean spectator
argument then transfers the local gain to all paired occupancy blocks.

The resulting unresolved questions concern specific generic ranks and
kernel images. None of the exclusions is a universal theorem for all
30,000-coefficient testers, and no claim about the full ADP construction
follows merely from the number of families checked.

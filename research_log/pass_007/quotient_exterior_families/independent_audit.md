# Independent audit of the balanced quotient products

2 November 2026. The root review checked the family and its finite rank
certificates independently of the construction branch. The complete exact
screen was rerun successfully. No new matrix sampling was needed.

This audits the original baseline calculation, whose JSON is retained
unchanged. The later [pair-rank consequence](even_pair_consequences.md)
excludes `(2,2,2)` and `(2,2,3)` for every full spanning curve. Thus the
current scope is 24 constructed families, two excluded and 22 unresolved;
all ten proved gate-deficit cases remain unresolved. The separate
[pair audit](even_pair_independent_audit.md) checks the exact rank-169
witness, generic symmetry obstruction, complete identical-factor
branching bounds, and the additional gate/padding inequalities.

The adjacent-dimension equation gives precisely
`N=d^2+2d-2` and `a=(d^2+d-2)/2`. The even-dimensional factor has
irreducible source and target. In odd dimension, the two source summands
have distinct symplectic/torus types. Their image neighborhoods have the
claimed dimensions; the two-node Hall check proves full nc rank for
both the central square map and the preceding full-column map. Tensoring
invertible blowups legitimately proves full nc rank of their products.

The displayed curve has a constant nonzero radical coordinate in every
odd-dimensional factor. The transformation fixing the symplectic support
and sending z to z+w preserves the relation, so these marks have the
stated rank. The mixed-radix exponents prove exact coefficient span and
actual degree m-1. No shortening of a different original curve is assumed.

The flatness conditions were checked separately. At relation rank M,
exterior multiplication by the relation is injective on degree k-2 when
k-2<M/2. Consequently the f=d degeneration preserves both degrees of
the central map, while f=d+2 preserves only degrees through the central
source. The stronger degeneration is valid for the preceding scalar
map and the cubic kernel-image map; it would not be a valid fixed-target
degeneration of the central padding map. The implementation and proof
retain this distinction.

The active-site decomposition is a direct sum: partial site occupancies
are fixed, while empty/full sites form an exterior module because the
number of factors is odd. The scalar ranks, padding lower ranks, and
cubic-image ranks are taken from the corresponding exact small operators.
The predecessor and cubic-image witnesses have the correct inequality
directions for upper bounds on central scalar and padding ranks. Rank
semicontinuity is applied to maps of the flat source/target bundles,
then transferred from generic maximal-rank relations to the fixed one
by the general linear group orbit.

The cubic-only ceiling is a bound on the *certificate method*, not on
the actual rank: the image of the one universal cubic map cannot exceed
its source dimension. Even allowing a zero gate upper bound gives a
necessary-ratio certificate at most 78608/70033 on the 24 products.
Additional kernel generators are not ruled out.

The field is the intended prime above 2^250 throughout. This comfortably
covers the elementary Lefschetz coefficients, the small active-rank
certificates, and the symplectic representation arguments. The review
does not infer a sharper modular representation threshold merely from
the Lefschetz condition char>N.

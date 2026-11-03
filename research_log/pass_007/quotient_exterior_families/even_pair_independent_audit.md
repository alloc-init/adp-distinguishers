# Independent audit of the primitive-pair obstruction

2 November 2026. The generic symplectic normal form, odd-dimensional
Schur-complement reduction, missing-module obstruction, full branching
upper bounds, and exact smallest-pair rank all pass this audit. The
separate noninvertible-factor product-gate consequence also passes.
Numerical lower certificates and structural generic upper bounds have
been kept distinct.

## Generic normal form and odd radicals

For an invertible even-dimensional cross coefficient C, put
`sigma=C J^(-1) C^T` and `S=sigma J^(-1)`. Direct transposition gives
`S^T J^(-1)=J^(-1)S`, so S is symplectically self-adjoint. Its distinct
eigenspaces are symplectically orthogonal. On the generic locus the
Pfaffian polynomial has distinct roots; each eigenspace has dimension
two and nondegenerate restricted form. This locus is nonempty: weighted
two-dimensional blocks with distinct nonzero squared weights supply
examples. Over the algebraic closure, symplectic bases put C into weighted
pair blocks. Thus the residual product of SL2 groups acts on both
primitive factors, contragrediently across the coefficient pairing.

For unequal even dimensions, the generic rectangular coefficient has
full rank and symplectic paired image. The same reduction on that image
leaves the stated symplectic complement. Generic ranks are unchanged by
passing to the algebraic closure. A rank upper bound on this dense open
locus forces the corresponding minors to vanish identically, so no
special coefficient can acquire larger rank.

For odd factors write the cross coefficient as

    C = [[D,p],[q^T,r]],       r!=0.

The relation-preserving shears `z1 -> z1-p/r` and `z2 -> z2-q/r` eliminate
the mixed blocks. Their combined effect is the Schur complement
`D-p q^T/r` on the even spaces, together with `r z1 tensor z2`.
The complement stays generic, including for rectangular D. The residual
SL2 and symplectic-complement groups fix both radical coordinates. This
justifies the odd-odd argument; it does not silently cover mixed parity.

## Missing target representations

Under the residual product of SL2 groups, each exterior degree-j
primitive factor is a sum of modules with at most j singly occupied
standard two-dimensional sites. At target degree a+1, the module U_Q
for any subset Q of a+1 sites survives the quadratic quotient: multiplying
by the relation adds a double occupancy and cannot produce this
all-single-occupancy component.

The target of an identical pair therefore contains
`tensor_(i in Q) Sym² U_i`. A highest weight two at every such site
requires both source factors to contain all a+1 standard sites, which is
impossible in degree a. Distinct Q give nonisomorphic missing modules,
so the cokernel has dimension at least
`binom(floor(N/2),a+1)3^(a+1)`. Radical summands have still smaller exterior
degree and cannot supply the missing source types.

For unequal same-parity factors, the larger target contains
`U_Q tensor P_(b-a)(complement)`. Its complementary primitive module is
nonzero because `2(t-s)=2(b-a)+(d2-d1)` with d2>d1. Both factors of this
primitive-product component are killed by the respective symplectic
contractions; their tensor product is primitive for the sum contraction
and lies below the total middle degree. Hence it embeds in the total
primitive quotient. Tensoring with the smaller target produces the same
missing Sym² weight, with the claimed extra multiplicity. The unequal
same-parity extension is valid.

These decompositions are obtained from exterior occupancies and Boolean
Lefschetz strings. The local tensor decomposition
`U tensor U=1+Sym² U` needs characteristic different from two; all other
splittings here divide only by small exterior-degree integers. The
assumed characteristic above 2^250 is sufficient.

## Independent numerical and branching checks

[even_pair_independent_checks.py](even_pair_independent_checks.py) builds
the quotient maps with bit-mask monomials, reverses the elimination order,
and uses its own exact rational column elimination. It independently
reproduces ranks 112 for the identity pairing and 169 for
`diag(1,1,2,2,3,3)`. The independent weighted witness has largest pivot
numerator 95 and denominator seven, which also gives a field-uniform
certificate in the stated range. The original basis gives the stronger
small-characteristic bound recorded in the main note.

An independent tensor-character expansion gives source and target
dimension 196 and common-isotypic dimension 169. Combined with the
weighted witness, this proves the generic rank is exactly 169; neither
the identity rank nor the dense probe is used as a generic upper bound.

For all six balanced parameters, a separate site-by-site polynomial
DP evaluates

    (xy)^k (x+y)^l (1+xy)^(r-k-l),

then pairs its coefficients with the two primitive multiplicity tables.
This independently reproduces the companion branching formula and every
reported source, target, and upper-rank value. In particular:

| d | Pair size | Generic scalar upper | Cokernel lower |
|---:|---:|---:|---:|
| 2 | 196 | 169 | 27 |
| 3 | 1,002,001 | 918,787 | 83,214 |
| 4 | 106,847,919,376 | 101,099,264,002 | 5,748,655,374 |
| 5 | 215,288,464,705,934,400 | 207,620,139,988,969,488 | 7,668,324,716,964,912 |

The d=6,7 structural bounds are also reproduced but their pair sizes
exceed 2^64. Only d=2 has a matching lower certificate; maximal rank on
all multiplicity spaces is not assumed for larger d. The full audit
runs in less than a second, after a small identity-pair calibration.
Results are in [even_pair_independent_checks.json](even_pair_independent_checks.json).

## Evaluated consequence and remaining scope

The [separate consequence](even_pair_consequences.md) correctly replaces
the former scalar-invertible-factor requirement by a scalar rank s:
the two active gate blocks have ranks `r_R+rank([A;B])` and
`r_R+rank([A B])`, both at least r_R+s. The primitive spectator
multiplicities sum to r_d. Padding specializes to a tensor product of
rank q_d and rank s. This proves the two additional exclusions with
constants `988/2415` and `8184/8869`.

There remain 24 constructed odd-product families, of which two are now
excluded and 22 are unresolved by these bounds. All ten previously
proved actual-gate-deficit cases remain unresolved. The pair symmetry
obstruction does not turn those upper-rank gaps into barrier breaches,
and the mixed-parity pair normal form is not covered.

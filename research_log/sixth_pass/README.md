# The 30,000-coefficient cap and the remaining families

2 November 2026. The coefficient constraint leads to a new exclusion:
**the full paired Koszul family, its explicit Hankel restrictions, and
the derivative-Hankel family cannot breach the supplied ratio near 1.24437
under matrix size 2^64.** Both new family exclusions hold without a
coefficient cap.
No stronger practical-size necessary ratio is established.

## What the cap changes

The source model writes the original polynomial with consecutive coefficient
slots. A limit of 30,000 such slots bounds its actual degree by 29,999 and
its coefficient dimension by 30,000. A dimension bound alone does not imply
the same original degree bound. The [model audit](model_audit/README.md)
records the source passages and keeps these statements separate.

For the full paired family, exact coefficient dimension is `(2p+1)n^2`.
The cap reduces the fifth-pass frontier from 1,185 triples to 20. However,
a [Hankel restriction](model_audit/hankel_pieri_compression.md) lowers that
dimension to `(2p+1)(2n-1)` and supplies a spanning pure curve of degree one
less. All 1,185 compressed cases use at most 21,897 slots. They retain full
nc rank and the earlier diagonal rank witnesses. Therefore the cap by
itself would not eliminate this concrete family of restrictions.

## The new exclusion

The [Catalan spectator argument](boolean_padding/README.md) embeds the
previous certified three-site padding operator into larger Boolean
occupancy blocks. Middle primitive spectator vectors give extra copies
of that operator; an invariant complement retains the old Lefschetz
lower bound. Adding these direct contributions supplies the missing rank.

| Part of the old paired frontier | Cases | Largest sufficient ratio after the new proof |
| --- | ---: | ---: |
| Exterior degree two | 1,084 | 1.047098690370 |
| Exterior degree three | 101 | 1.098072537717 |
| Full coefficient spaces with at most 30,000 coefficients | 20 | 0.920325805976 |

The ratios are upper bounds on what these testers could require. All are
below 1.24437. The old bounds cover every other paired parameter under
2^64, giving the full-family exclusion. The gate lower bound applies to
every actual spanning curve in both the full and Hankel-restricted spaces.
Arbitrary restrictions that lose the diagonal witnesses are not covered.

The argument is valid in every prime characteristic above 2^250. It reuses
the earlier exact integer-minor certificate and proves simultaneous
attainment over the actual field; it does not treat small-prime samples
as generic upper bounds. Read the [exact screen and data](coefficient_cap_screen/README.md)
and the [independent local-proof audit](model_audit/primitive_padding_audit.md).

## The derivative-Hankel gap is also closed

A [second local padding certificate](derivative_hankel/README.md) settles
the entire derivative-Hankel family, including all small odd factor sizes
left by the fifth pass. The uniform sufficient ratio is

    492890248/409261419 = 1.2043408567666625... .

The proof certifies the three-dimensional alternating core, then uses the
existing convex block degeneration and six-direction scalar bound.
It applies to every actual spanning curve and needs no coefficient cap.
New local matrices were certified using bounded integer minors and one
rational elimination whose largest pivot numerator was only 27. The
[exact endpoint scan](derivative_hankel/closure_scan.json) checks all outer
parameters and 1,198 pairs in the old small-odd-size range; a monotonicity
argument handles larger sizes.

## Other families

The [other-family audit](small_coefficient_families/README.md) exhausts
992,064 primitive symplectic vector-stack parameters with full coefficient
space and the stated rectangular or zero-padded matrix presentation.
It excludes **986,661**, including every admissible source degree `a>=3`
and every case with ambient dimension `N>=5s`. New quotient-cokernel
bounds and [restrictions to fewer padding colors](small_coefficient_families/restricted_color_padding.md)
handle cases outside the old exact-padding region. These
exclusions hold for every spanning curve throughout `1.244<=c<=1.245`.

The remaining 5,403 tuples have `a=1,2` and `N<5s`; the exact set is
saved in 194 intervals. There are 5,300 source-degree-one cases and 103
source-degree-two cases, all with an actual pure-mark gate deficit. The unresolved rank concerns a generic linear
quotient of the canonical padding module. The best exact admissible
pure-curve threshold remains below the barrier, at 0.880983054969.
The [independent audit](model_audit/primitive_vector_padding_audit.md)
checks the lower-bound direction, dimension factors, and curve scope.
The [restricted-color audit](model_audit/restricted_color_padding_audit.md)
independently checks the extended Casimir calculation and the two-color
primitive correction.

Cubic isotypic examples survive both caps: the nonrectangular example
has 2,925 coefficients and a degree-8,772 curve. Higher primitive and
odd-form certificates weaken under the full-space coefficient cap.
An available long spanning curve does not prove that a shorter one is
impossible, so these are carefully separated from degree exclusions.

The formal third-pass amplified examples have curves of degree vastly
above 29,999 as well as matrices larger than 2^64. They remain results
in the unrestricted model; they are not admissible examples for the
original construction under the newly supplied bound. A possible smaller
restriction would require its own rank and curve analysis.

## The remaining mathematical gap

The coefficient cap turns several screens into finite exhaustive checks,
but it is not a universal rank theorem. In the remaining primitive tuples,
the five masks have dependent coefficient vectors (`N<5s`). Their actual
padding cokernel is a generic linear quotient of the canonical module,
followed by the symplectic quotient. The proved color restrictions give
lower ranks, but do not determine that generic quotient. Repeating the
same arithmetic cannot settle the retained 5,403 tuples.

For example, `(N,a,s)=(14,1,6)` has only 84 coefficients and a degree-83
spanning curve, with `b=84`, exact pure-mark gate 76, and certified padding
at least 522. That lower bound is insufficient at the old barrier; it is
not a certificate that the actual padding is small enough to breach it.
The exact remaining intervals make the next rank question concrete.

Other unresolved directions include the generic responses of admissible
isotypic sectors and coefficient restrictions that remove the witnesses
used in the present exclusions. The results above do not claim that every
matrix space with 30,000 coefficients satisfies the local inequality.

## Reproduction

    python3 research_log/sixth_pass/coefficient_cap_screen/screen.py
    python3 research_log/sixth_pass/model_audit/audit.py
    python3 research_log/sixth_pass/small_coefficient_families/coefficient_cap_scan.py
    python3 research_log/sixth_pass/derivative_hankel/closure_scan.py

These use standard-library Python. The paired/model checks finish in under
a second and the exhaustive primitive scan in about four seconds. They construct no large tester matrices. The underlying paired three-site
certificate is retained in the fifth pass with its full regeneration code.
The derivative-Hankel directory includes its new certificate regeneration
commands; the complete new local calculation takes about half a minute.

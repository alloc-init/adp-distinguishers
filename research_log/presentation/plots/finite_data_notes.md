# Finite graph data: provenance and interpretation

Prepared 3 November 2026. Rebuild `finite_data.json` with
`python3 research_log/presentation/plots/extract_finite_data.py` from the
repository root. This reads retained exact certificates and evaluates seven
additional instances of an already-proved formula; it performs no rank experiment
or large parameter scan.

Each record refers to **one specified coefficient space and one actual spanning
curve**. Its lower and upper threshold bounds use those same parameters.
The horizontal matrix dimension is the larger source/target side of the tester,
**before** multiplying by the 10-by-10 padding. The curve coordinate is an exact
degree or an explicitly labeled available upper bound; it is never inferred
from coefficient dimension alone.

The vertical quantity is the least nonnegative `c=g/k` satisfying
`4 gamma+c tau >= (4+6c)b`. An upper threshold is a sufficient ratio, obtained
from lower response bounds; a lower threshold uses upper response bounds.
Missing bounds are null, not zero. Equality of bounds is recorded as `c_exact`
and is **proved**, not conjectural. None of these eleven family samples has a
conjectural third marker. All claims hold in prime characteristic greater than
`2^250` for the displayed degree-admissible curves.

## Included samples

| Family key | Samples and meaning | Source |
| --- | --- | --- |
| `sl2` | Fixed standard two-dimensional representation, nine amplifier parameters. Exact pure-curve gate gives lower bounds using `tau<=10b`; existing padding certificates give upper bounds. The first point is exactly zero. | [Finite screen](../../pass_007/lie_orbit_families/finite_screen.json), [proof](../../pass_007/lie_orbit_families/README.md). |
| `adjoint` | Fixed `sl7` adjoint, nine amplifier parameters, including the stored worst sufficient ratio. Only upper threshold bounds are shown. | [Block screen](../../pass_007/lie_orbit_families/adjoint_blocks/block_screen.json). |
| `two_form` | One largest sufficient certificate per occupied eight-bit size bin, restricted to explicitly available curves of degree bound at most 29,999. Their interpolation degrees are **upper bounds**. | [Screen](../../pass_007/even_wedge_amplification/screen.json), [curve and proof](../../pass_007/even_wedge_amplification/README.md). |
| `overlap_skew` | Ten selected outer parameters; each row is the exact parameter maximizing the stored sufficient certificate at that outer parameter. Degree is exactly `(2p+1)(2n+1)-1`. | [Complete screen](../../pass_007/overlap_skew_curves/exclusion_scan.json), [proof](../../pass_007/overlap_skew_curves/exclusion.md). |
| `jordan` | Fixed `Sym7`, nine outer parameters, including its stored worst certificate. Rank-one interpolation gives the upper degree bound `3((2p+1)28-1)`. | [Bounds](../../pass_005/new_group_families/jordan_bounds.json), [proof and curve](../../pass_005/new_group_families/jordan_exclusion.md). |
| `primitive_pair` | One largest sufficient certificate per occupied eight-bit size bin. Universal differential bounds and the Catalan improvement give a genuine lower/upper interval at each displayed pure product curve. | [Screen](../../pass_007/primitive_paired/scan.json). |
| `primitive_matrix` | One largest sufficient certificate per occupied eight-bit size bin; upper threshold only. | [Endpoint screen](../../pass_007/primitive_paired/matrix_endpoint.json). |
| `ordinary_pair` | Six spaced/extremal entries from the twenty full-space capped frontier members. Lower and upper bounds are for the full coefficient-space pure curve, whose degree is exactly `(2p+1)n^2-1`. | [Screen](../../pass_006/coefficient_cap_screen/screen.json), [Catalan proof](../../pass_006/boolean_padding/README.md). |
| `derivative_hankel` | Fixed odd factor size `N=5`, six amplifier parameters. The exact curve degree is `(2p+1)(2N-3)-1`; upper thresholds use equation (7) of the closure proof at this same `N`. | [Closure data](../../pass_006/derivative_hankel/closure_scan.json), [proof](../../pass_006/derivative_hankel/README.md), [explicit curve](../../pass_005/new_quiver_families/README.md). |
| `clifford` | Middle forms with `n=q=3`, six amplifier parameters. The coefficient image identifies with `Sym4`; the explicit base-field rank-one curve below has exact amplified degree `13(2p+1)-1`. | [Clifford identification](../../pass_005/new_group_families/clifford_forms.md), [symmetric-factor exclusion](../../pass_005/new_group_families/five_direction_exclusion.md). |
| `primitive_rows` | Source degree `a=8`, row count `s=2,4,8,16,32,48,56`, ambient dimension `N=9s+8`. Both gate and padding are exact because `2a<=N-5s`; each threshold has equal lower and upper bounds. Horizontal dimension is `max(sP(N,a),P(N,a+1))`, not nc rank. | [Formula](../../pass_005/new_group_families/primitive_vector_scan.py), [large-characteristic audit](../../pass_006/model_audit/primitive_vector_padding_audit.md). |

These samples describe points, **not optimized frontiers or proved interpolation
curves**. The size-bin samples and the overlap-skew samples vary more than one
parameter. They should be plotted as discrete marks or intervals, without a
smooth fitted line. Exact rational threshold values and response ingredients are
retained alongside plot floats in the JSON.

## Scope cautions

- The full two-form family's largest sufficient certificate, `1.050459935...`,
  occurs at an explicit degree upper bound of 39,234. It is correctly excluded
  from these degree-admissible samples. It remains a valid uniform exclusion
  constant for the larger family in the comparison table.
- The ordinary paired-family value `1.0980725...` is a maximum on the old 1,185-case
  frontier. It is not assigned to the size/degree of a different full-space
  member. The six plotted intervals all come from the twenty full-space members
  passing both caps. A Hankel-compressed size/degree must not be combined with
  an unproved transfer of a full-space upper response bound.
- For the primitive row example with the largest exact threshold, the larger
  matrix side is `6,206,756,426,847,115,776`, while nc rank is the smaller side
  `6,206,360,764,424,291,328`. Its degree is 28,671 and exact threshold is
  `2400836029233484/2725178442073711 = 0.8809830549688995...`.
- The derivative-Hankel sample uses factor size five. The factor-size-three
  endpoint is equivalent to the Lie `Alt3` representation and already admits
  a stronger marked-gate bound, so its older weaker certificate is not used
  to make an apparently different family point.

## Explicit base-field degree for the plotted Clifford edge

At `n=q=3`, the Clifford-family proof identifies the nonzero middle-form image
with the full symmetric `4 x 4` coefficient space after target duality. Its
isotropic orbit has operator rank one. The following elementary curve makes
the degree coordinate explicit without a choice in an extension field:

```
u(t) = (1, t, t^4, t^6)^T,
A(t) = u(t)u(t)^T.
```

The ten unordered pair sums of `0,1,4,6` are
`0,1,2,4,5,6,7,8,10,12`, all distinct. Hence the coefficient matrices of
`A(t)` are exactly a basis of `Sym4`, with generic rank one and exact degree12.
For `m=2p+1`, tensoring with the central Koszul vector curve having exponents
`0,13,...,13(m-1)` gives disjoint exponent blocks, full tensor coefficient
span, and exact degree `13m-1`. Its tester side dimension is
`4 binom(2p+1,p)` and its actual curve rank is `binom(2p,p)`.

The six-direction symmetric-factor theorem gives the plotted upper threshold
at each `p`; it holds for every spanning curve, including this one. Its
bounded-minor field certificate applies above `2^185`, hence certainly in the
stated `>2^250` range. This is a degree calculation for an already-studied
family, not an experimental generic-rank claim.

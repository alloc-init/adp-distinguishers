# ADP distinguisher research

Updated 2 November 2026. The renewed family search produced an odd-form
amplification that defeats the local joint inequality at **g/k=5**, with an
explicit finite certificate whose curve degree is **below 2^234**. This
meets the user's requirement that degree be much smaller than the roughly
256-bit characteristic. In the unrestricted parameter limit, the required
ratio grows without bound. These two statements have different scopes;
arbitrarily large parameters at one fixed finite field are not asserted.

## Main result and its precise scope

Write `c=g/k`, `b=ψ(T)`, and `τ=ρ(K_{2;5}⊗T)`. The local inequality under
investigation is

    4γ+cτ >= (4+6c)b,

where γ retains the actual marked polynomial curve. The new family is

    T_(p,a,q) = K_(p;2p+1) tensor [φ ↦ (φ wedge −)],
    φ in Λ^q V, dim V=2a+q, q odd.

Its source and target both have dimension

    N=binom(2p+1,p) binom(2a+q,a),

and `ψ(T)=N` in every characteristic. An explicit coefficient-spanning
curve uses a vector tensored with a decomposable q-form. Its degree is at
most `(2p+1)(2a+q)^q−1`, and its actual rank is
`binom(2p,p)binom(2a,a)`.

The proved bounds, with p,q fixed and a increasing, are

    γ/N <= 1−δ_p + [(p+1)/(2p+1)]2^(−q)+o(1),
    τ/N <= θ_p+o(1),
    δ_p=binom(2p+2,p+1)/4^(p+1) ~ 1/sqrt(πp),
    θ_p=6+4/p+O(p^(−2)).

Taking q large enough makes the necessary ratio approach
`4δ_p/(θ_p−6) ~ sqrt(p/π)`. Thus **no fixed c works for every member of
the formal family**. This is not a single tester with `τ<6ψ`; it is a
family for which the gate deficit decreases more slowly than the padding
surplus.

At the user's fixed characteristic scale, exact finite bounds give:

| Ratio c defeated | p | q | a | Upper normalized joint margin | Curve-degree bits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 50 | 5 | 13,629,685,424 | −0.001103578694 | 180 |
| 4 | 200 | 5 | 217,183,805,215 | −0.001474685112 | 202 |
| 5 | 300 | 5 | 16,005,899,303,121 | −0.000056261828 | 234 |

The margin is `[4γ+cτ−(4+6c)N]/N`; every displayed value is rounded
outward from an exact rational upper bound. The last example forces a
necessary ratio greater than **5.004176019964**. The enormous tester
matrices are not constructed: the certificates use a fixed 5×5 determinant
and short rational products, taking less than one second.

The characteristic-zero calculation concerns an auxiliary integer matrix.
Reducing it modulo a prime can only decrease its rank, so it gives the
required upper bound in every characteristic. The nc-rank and exterior
module arguments are characteristic independent. Curve degree below the
field size also makes coefficient span equal to the span of rational curve
values. Generic rank attainment over the finite base field is unnecessary
for these upper bounds.

This disproves the stated **local joint budget** at the certified ratios.
It does not by itself compute the rank of an entire assembled ADP tensor;
the distinction from the full construction in the supplied context remains.
The extra finite determinant coordinate cannot repair a negative leading
local margin.

Read:

- [Amplification proof](third_pass/odd_wedge_amplification/amplification_derivation.md).
- [Exact finite bounds and reproduction](third_pass/odd_wedge_amplification/finite_amplifier_bounds.md),
  [certificate data](third_pass/odd_wedge_amplification/finite_amplifier_bounds.json).
- [Independent map/cohomology audit](third_pass/odd_wedge_amplification/independent_audit.md)
  and [independent quantitative audit](third_pass/odd_wedge_amplification/quantitative_independent_audit.md).
- [Original odd-form theorem](third_pass/odd_exterior_forms/theorem.md),
  [multilinear product-rank audit](third_pass/odd_exterior_forms/product_rank_audit.md),
  and [curve/field audit](third_pass/odd_form_curve_and_field_audit.md).

## How the new mechanism works

Independent generic odd q-forms act as generators of an exterior algebra.
A multilinear product-rank lemma supplies many independent free modules
inside ΛV. Their kernels turn a fixed exterior-algebra calculation into an
upper bound for the actual scalar and padding responses. For the amplified
family, particle-hole duality identifies the padding differential with an
actual GL6 parabolic cohomology complex. Kostant's theorem computes its
homology; an exact hook-content identity reduces the correction to the
previously derived five-particle moment determinant. No conjecture about
generic higher-form ideals or unchecked multiplicity maps is used.

Before amplification, the same mechanism gave a necessary ratio of at
least `16/7` in the formal limit, already above the supplied approximately
`1.24437` family. It also gave small-form-degree finite examples defeating
`c=5/4` and `c=2`. These remain useful simpler examples, but are superseded
as the strongest obstruction.

## Other established results

The [second-pass index](second_pass/README.md) links complete proofs and
separates them from exploratory computations. The most reusable results are:

- A spanning curve with m coefficient directions and actual rank r has
  `ψ <= r floor((m+1)/2)` in characteristic zero or characteristic greater
  than its original degree. The bound is sharp.
- Every nonzero curve of degree at most four has `γ>=ψ+1` in every
  characteristic. The coefficient-dimension version holds for m<=5 under
  the preceding characteristic condition. Every space with m<=4 also has
  `ρ(K_{2;5}⊗T)>=6ψ`, settling its leading joint inequality with margin at
  least four. The unrestricted five-direction padding bound remains open.
- All GL5 single-cell Pieri maps have the proved padding lower bound;
  72 exact polynomial certificates cover the inner-cell chambers.
  Higher odd-dimensional plateau families have quadratic surplus constants
  tending to `4π`, improving the central GL3 constant 16. These are separate
  padding results and do not exclude the new odd-form coefficient spaces.
- Rank-one actual flank curves force proportional shared interfaces,
  including the case of only one rank-one flank. Bounded higher-rank
  versions are in
  [bounded_curve_rank_interface.md](second_pass/shared_interface/bounded_curve_rank_interface.md).

## Continuing work and unsuccessful candidates

Current work optimizes finite degree-admissible parameters and investigates
shorter spanning curves. The osculating SL2 Cartan restriction is a genuine
new candidate, but full nc rank is not automatic: common kernels already
obstruct q>=5. Finite-characteristic nilpotence constructions requiring
curve degree comparable to or larger than the characteristic are excluded
by the user's clarified model.

The [third-pass index](third_pass/README.md) records symmetric Hankel,
bigraded Sylvester, correlated stacks, and quadratic stacks. These produced
some genuine gate deficits, but no stronger certified necessary ratio.
Sampled modular ranks are labeled as lower certificates, never generic
upper bounds.

The earlier detailed summary is preserved in
[the pre-amplification checkpoint](checkpoints/2026-11-02_before_odd_form_amplification.md).
The original supplied archive is unchanged. Downloaded primary references
and their sources are indexed in [literature/README.md](../literature/README.md).
No literature priority claim is made for the new deductions.

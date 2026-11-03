# ADP distinguisher research

[Pass index and naming convention](README.md): `pass_001` through `pass_007`;
the next investigation will use `pass_008`.

**Presentation:** [26-slide PDF](presentation/adp_families.pdf) — family constructions,
practical and asymptotic comparisons, proof methods, and remaining gaps.
Theoretical profiles now lead: five main graph slides and an appendix
conjecture plot compare uncapped parameter paths against degree and
log-dimension. Three further graphs retain the practical comparison;
[plot data and conventions](presentation/plots/README.md).
[LaTeX source, build instructions, and source map](presentation/README.md).

**Large-scale presentation update (3 November):** with characteristic zero
or fields growing with scale, the retained estimates yield an explicit
amplified path with actual threshold
[$c_*\sim\sqrt{p/\pi}$](presentation/plots/large_scale_limits.md).
A new gate lemma also proves that fixed odd products $T_d^{\otimes q}$ of
identical balanced primitive factors, as even $d\to\infty$, have exact
profile $(1/2,1/2+2^{-q},55/8)$ and threshold $16/7-2^{5-q}/7$;
see the [proof and primitive-family pass map](presentation/plots/primitive_large_scale.md).
Both deductions received independent checks. The finite frontier below is
unchanged; the presentation update does not start a new numbered pass.

**Seventh-pass update:** the [new-family search](pass_007/README.md)
constructs 24 balanced products of quotient exterior maps, ten with proved
actual-curve gate deficits; 22 remain unresolved after two exclusions.
It also constructs short cubic restrictions with certified
nc rank. An ambient-23 cubic construction fits a Koszul amplification
just below 2^64 with degree at most 9,634. None currently certifies a
ratio above 1.24437. Four further full amplified families are excluded
for every spanning curve: irreducible sl2 at 0.428851, adjoint sl_n at
0.722331, two-form wedge maps at 1.050460, and the degree-minimal rank-two
skew family at 1.220951. A mixed primitive–Koszul source supplies 1,278
additional explicit gate deficits, but all its 1,337 parameters are
excluded at 1.209475; its 231 full-matrix endpoints are excluded at
1.147679. Together the five new finite exclusion screens cover 28,214
parameter pairs. These are sufficient bounds, not optimal thresholds.
The prior exclusions below remain in force.

**The sixth pass closes the paired-family frontier.** The user's bound of
about 30,000 original coefficient slots prompted a stronger padding proof:
all **1,185** cases left by the fifth pass are now excluded below the supplied
1.24437 ratio, even without that coefficient cap. Start with the
[sixth-pass index](pass_006/README.md) and the
[Catalan spectator proof](pass_006/boolean_padding/README.md).

The cap alone leaves only 20 full paired spaces. An explicit Hankel
restriction puts all 1,185 cases back under 21,897 coefficient slots while
preserving full nc rank and the pure-mark rank. The new proof also controls
these restrictions, for **every actual spanning curve**. The worst sufficient
ratio on the old frontier is 1.098072537717; on its 20 full-space cases below
the coefficient cap it is 0.920325805976. These constants describe those
frontier subsets, not the uniform bound for all parameters removed earlier.

The [coefficient-model audit](pass_006/model_audit/README.md) distinguishes
original degree, dense coefficient slots, coefficient dimension, and proper
subspace restrictions. The source uses consecutive slots, so 30,000 slots
means actual degree at most 29,999. Dimension alone does not imply this
degree bound. Arbitrary coefficient restrictions remain separate problems.

The [derivative-Hankel family](pass_006/derivative_hankel/README.md) is
also fully excluded under the matrix-size cap, for every spanning curve,
at sufficient ratio 1.204340856767. A certified alternating-core padding
profile closes all odd sizes left by the fifth pass.

No stronger practical-size necessary ratio is proved. The other fifth-pass
families are audited in the [coefficient-bounded scan](pass_006/small_coefficient_families/README.md).
For primitive vector stacks it excludes 986,661 of 992,064 admissible
parameters, including every source degree at least three, uniformly over
spanning curves. The remaining 5,403 cases have source degree one or two
and fewer than five ambient directions per row. Cubic isotypic
examples also remain admissible. The [fifth-pass index](pass_005/README.md)
retains their constructions and the nonfree-kernel methods.

The strongest established obstruction is still
theoretical: odd-form amplification forces unbounded necessary padding
ratios when tester size may grow. Exact finite examples respect the field's
characteristic, but their matrix dimensions are vastly larger than the
user's practical ceiling of approximately `2^(λ/2)=2^64` for `λ≈128`.
**No new counterexample at that practical size scale is established here.**

Start with the [short construction guide](pass_003/odd_wedge_amplification/READING_GUIDE.md),
then the [main proof](pass_003/odd_wedge_amplification/amplification_derivation.md).
The original single-form example defeats c=5 with curve degree below 2^234;
the subsequent tensor-product variant certifies c=5.05 below 2^239.
The new original-curve bound of 29,999 also excludes these displayed
amplifiers as instances of the original construction. Their theorem remains
valid in the unrestricted coefficient model; no claim that a smaller
restriction retains its adverse ranks is made. Degree admissibility and
matrix-size feasibility are separate constraints.

## Resumed fourth pass: practical matrix-size constraint

The goal resumed after the checkpoint. This pass enforced `N<=2^64`
independently of the field-degree condition. Its [index](pass_004/README.md)
records the finite investigations, and the [research frontier](pass_004/RESEARCH_FRONTIER.md)
states the proved method barrier and the unresolved nonfree-kernel step.

A proved size barrier explains why the core amplification proof cannot
reach this scale: a nonzero top product for the free-module padding argument
requires
`N>=10 binom(25,12)^3=1,406,323,374,040,270,000,000>2^64`
for p>=2 and odd total auxiliary degree at least three. This limits the
proof method, not the actual family. See the
[proof and exact central-pair check](pass_004/amplification_size_barrier/README.md).
The rectangular Schur-sector draft has now passed full independent review;
new finite witnesses for it still fall below the supplied obstruction.

The [exact-limit theorem](pass_004/rectangular_sectors/exact_limit.md)
now proves that the unamplified odd-form, multigraded, and rectangular
families have exact asymptotic responses `rho/B→1/2`,
`gamma/B→1/2+2^(−Q)`, and `tau/B→55/8` in the stated characteristic range.
Their normalized asymptotic threshold `16/7−2^(5−Q)/7` is therefore exact.
For the amplified family the scalar and padding limits are also exact
when evaluated in the same characteristic; its actual gate remains bounded.

A separate [full-scalar-factor exclusion](pass_004/small_size_families/full_scalar_factor.md)
settles K_(p;2p+1) tensor R for every actual curve at explicit sufficient
ratios. For p<=7 these are below the supplied 1.24437 obstruction.
With [product marks and at most four factor coefficient directions](pass_004/small_size_families/product_mark_full_scalar.md),
c=8/7 suffices for every p. No practical higher-ratio counterexample was
found by the finite witness scans.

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

- [Amplification proof](pass_003/odd_wedge_amplification/amplification_derivation.md).
- [Exact finite bounds and reproduction](pass_003/odd_wedge_amplification/finite_amplifier_bounds.md),
  [certificate data](pass_003/odd_wedge_amplification/finite_amplifier_bounds.json).
- [Independent map/cohomology audit](pass_003/odd_wedge_amplification/independent_audit.md)
  and [independent quantitative audit](pass_003/odd_wedge_amplification/quantitative_independent_audit.md).
- [Original odd-form theorem](pass_003/odd_exterior_forms/theorem.md),
  [multilinear product-rank audit](pass_003/odd_exterior_forms/product_rank_audit.md),
  and [curve/field audit](pass_003/odd_form_curve_and_field_audit.md).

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

The [second-pass index](pass_002/README.md) links complete proofs and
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
  [bounded_curve_rank_interface.md](pass_002/shared_interface/bounded_curve_rank_interface.md).

## End-of-pass checkpoint and unsuccessful candidates

The following extensions were saved at the third-pass pause checkpoint:

- [Efficient decomposable curve](pass_003/odd_wedge_amplification/efficient_curve.md):
  degree asymptotic to the coefficient-space dimension, improving the old
  single-form curve by a factor q!.
- [Multigraded tensor-product family](pass_003/odd_wedge_amplification/multigraded_family.md):
  the tester is a product of ordinary central Koszul testers. Its spanning
  curve has the minimum possible degree for its coefficient space. The
  retained finite c=5.05 certificate is in
  [finite_tensor_505_certificate.json](pass_003/odd_wedge_amplification/finite_tensor_505_certificate.json).
- [Sharper finite error](pass_003/odd_wedge_amplification/weighted_finite_error.md):
  weights the kernels by exterior degree instead of applying one uniform
  error. The final saved certificate defeats c=5.0549 with degree below
  2^240; [the optimization checkpoint](pass_003/odd_wedge_amplification/finite_optimization_summary.md)
  records its scope. This optimizes the proved bound, not exact tester ranks.
- [Exact weighted kernel moment](pass_003/odd_wedge_amplification/exact_weighted_kernel.md):
  a further proved refinement, not reoptimized before the pause.
- [Rectangular Schur-sector checkpoint](pass_003/odd_wedge_amplification/rectangular_schur_family.md):
  a related construction whose complete derivation has now passed independent
  review in the fourth pass. The finite diagonal-witness scan is linked above.

These improvements address degree and theoretical parameters. They do not
make the matrices practical. For example, the original c=5 certificate has
`a=16,005,899,303,121` and `N>=binom(2a,a)>=2^a`, already enormously beyond
`2^64`. Even the simpler certified q=3,a=1600 example has `N>=2^1600`.
A useful next pass would impose the matrix-size ceiling from the outset,
rather than merely a curve-degree ceiling.

 The osculating SL2 Cartan restriction remains a candidate, but full nc rank is not automatic: common kernels already
obstruct q>=5. Finite-characteristic nilpotence constructions requiring
curve degree comparable to or larger than the characteristic are excluded
by the user's clarified model.

The [third-pass index](pass_003/README.md) records symmetric Hankel,
bigraded Sylvester, correlated stacks, and quadratic stacks. These produced
some genuine gate deficits, but no stronger certified necessary ratio.
Sampled modular ranks are labeled as lower certificates, never generic
upper bounds.

The earlier detailed summary is preserved in
[the pre-amplification checkpoint](checkpoints/2026-11-02_before_odd_form_amplification.md).
The original supplied archive is unchanged. Downloaded primary references
and their sources are indexed in [literature/README.md](../literature/README.md).
No literature priority claim is made for the new deductions.

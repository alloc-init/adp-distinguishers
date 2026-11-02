# Practical families: presentation content and scope audit

Prepared for the short presentation, 2 November 2026. This brief summarizes
the latest results, including corrections to older pass frontiers. All
paths below are relative to `research_log/`.

## Reading the numbers

Write `c=g/k`, `b=ψ(T)`, `γ` for the actual triangular curve-gate response,
and `τ=ρ(K_(2;5)⊗T)`. The local target is

`4γ+cτ ≥ (4+6c)b`.

* **Necessary-ratio certificates** use proved **upper** bounds on `γ,τ`.
  A certificate below 1.244374632 does not exclude a family.
* **Sufficient ratios** use proved **lower** bounds on `γ,τ`. Showing a
  sufficient ratio below the benchmark excludes a stronger obstruction,
  within the stated family and budget. These constants need not be optimal.
* The practical limits are presentation size at most `2^64` and original
  curve degree at most `29999` (30,000 consecutive coefficient slots).
  A small coefficient-space dimension alone does not certify a short curve.
* All new retained certificates work in the intended characteristic
  greater than `2^250`. Formal unbounded asymptotics generally mean
  characteristic zero or correspondingly growing characteristic.
* Call 1.244374632 the **concatenated-Koszul benchmark**, not a universal
  barrier. No universal no-go theorem was proved.
* Full-space all-curve exclusions do not automatically cover proper
  coefficient restrictions. Several new restrictions were analyzed separately.

## Common amplification notation and method

Let `K_p=K_(p;2p+1)`, `m=2p+1`, and `d_p=C(2p+1,p)`. For a square nc-full
factor `R` of size `L`, the amplified tester has size `B=d_p L`.
An explicit product curve of rank `r_R` has marked rank
`C(2p,p)r_R`; the central factor contributes the ratio
`α_p=(p+1)/(2p+1)`.

For a scalar-invertible factor, the exact ordinary two-Koszul padding
rank is `t_1=24` and, for `p≥2`,

`t_p/d_p=5(p+1)(11p²−20p+6)/[(2p+1)(2p−1)(2p−3)] →55/8`.

This is proved on actual five-site Boolean occupancy maps; the central
Petersen-adjacency block has determinant 48. The baseline gives
`τ≥t_p L`; a product-mark estimate gives
`γ≥C(2p,p)(L+r_R)`. Small active blocks plus spectator Lefschetz strings
or Catalan multiplicities are the recurring way to strengthen these bounds.
See `fourth_pass/small_size_families/full_scalar_factor.md` and
`product_mark_full_scalar.md`.

## Settled practical sources: compact table

The displayed constants are **sufficient**, not exact necessary thresholds.
“All curves” refers to spanning curves of the indicated coefficient space.

| Factor / construction | Small explicit mark | Practical result | Main proof ingredient |
|---|---|---|---|
| Complementary ordinary Koszul pair `K_(a;n)⊗K_(n−a−1;n)` after `K_p` | Pair mark fraction `(a+1)(n−a)/n²`, tends to zero for fixed `a` | Entire matrix-capped family excluded, including explicit Hankel compression; last 1,185 cases have maximum sufficient ratio **1.098073** | Three active sites, diagonal Lefschetz blocks, Catalan spectator gain |
| Derivative-Hankel `v v'^t−v'v^t`, `dim R=2N−3` | Rank 2 in nc rank `N` | All matrix-capped amplifications, all curves: **1.204341**; coefficient cap not needed | Convex diagonal degeneration, small Hankel/alternating blocks, exact padding profiles |
| Overlap-skew `u v^t−v u^t`, odd `N`, `dim R=N` | Rank 2; minimal degree `N−1` | All **25,159** doubly capped pairs, all curves: **1.220951** | Symmetric-Hankel partition, `Alt_3` core, size-two blowup |
| Irreducible `sl_2` on `Sym^ℓ`, size `L=ℓ+1` | Nilpotent orbit curve `E+tH−t²F`, rank `L−1` | Entire capped family, all curves: **0.428851** | Exact cross-Casimir and marked four-direction profiles; highest-weight degeneration |
| Adjoint `sl_n`, size `L=n²−1` | Minimal-nilpotent curve, rank `2n−2` | All **960** capped `p≥2` pairs, all curves: **0.722331**; `p=1` scalar-full | Two-/three-dimensional fundamental blocks retain mark; five-color padding |
| Full two-form wedge `Λ^a F^(2a+2)→Λ^(a+2)` | Factor mark fraction `(a+2)/[2(2a+1)]→1/4` | All **527** dimension-/size-capped pairs, all curves: **1.050460** | Symplectic Lefschetz, pure-form degeneration, Catalan occupancy gain |
| Clifford `Λ^q F^(2n)→Hom(S^+,S^±)` | Isotropic blade fraction `2^(−q)` for `q<n` | Canonical product curves under size cap: **1.173082**; principal cases all curves | Five anticommuting invertible directions; six-direction edge profile |
| Jordan `A↦(X↦AX+XA)` on `Sym_n` | Rank-one `A` gives operator rank `n`, fraction `2/(n+1)` | Canonical product curves under size cap: **1.241493**; all curves for `n≥5` | Fundamental `3×3` blocks plus off-diagonal rectangular blocks |
| Balanced primitive map × complementary Koszul pair | Product rank `r_0 C(n−1,a)²` | All **1,337** capped cases, all curves: **1.209475**, despite **1,278** proved gate deficits | Exact primitive padding, seven-direction witness, Boolean spectator gain |
| Balanced primitive map × `Mat_n` endpoint | Marked corner | All **231** capped cases, all curves: **1.147679** | Two-by-two scalar blowup and marked corner |

### Important scope qualifications for this table

1. **1.098073 is a maximum only on the final paired-Koszul frontier**, not
   a claimed uniform sufficient constant across the entire family. Earlier
   theorems exclude the other parameters. The 1,185 frontier cases split
   as 1,084 with `a=2` (max 1.047099) and 101 with `a=3` (max 1.098073).
   All have Hankel-compressed curves with at most 21,897 slots. Full-space
   coefficients are `m n²`; Hankel coefficients are `m(2n−1)`.
2. The 527 two-form cases use a necessary coefficient-dimension test.
   Only 466 have the currently displayed interpolation degree below 30,000.
   Excluding the larger set is valid and covers any subsequently found
   shorter curve; do not claim all 527 explicit curves meet the degree cap.
3. Clifford small `n≤2` edges use a product-mark argument. Jordan `n≤4`
   edges also have canonical-product scope. Their displayed general curve
   constructions may exceed the degree cap, but the exclusions encompass
   the larger size-capped family and therefore every admissible member.
4. The seventh-pass five finite screens total **28,214** parameter pairs,
   plus the irreducible `sl_2` family. This count does not include all
   exclusions from previous passes.
5. Except for the separately listed exact local formulas, the generic
   joint asymptotic responses of these families were not determined.
   A vanishing mark fraction is not an asymptotic obstruction theorem.

### References for table rows

* Paired Koszul: `fifth_pass/new_graded_families/noncentral_paired_family.md`;
  `sixth_pass/boolean_padding/README.md`;
  `sixth_pass/model_audit/hankel_pieri_compression.md`.
* Derivative-Hankel: `sixth_pass/derivative_hankel/README.md`.
* Overlap-skew: `seventh_pass/overlap_skew_curves/README.md`, `exclusion.md`.
* Lie: `seventh_pass/lie_orbit_families/README.md`, `adjoint_sl_n.md`,
  `adjoint_blocks/README.md`.
* Two-forms: `seventh_pass/even_wedge_amplification/README.md`.
* Clifford/Jordan: `fifth_pass/new_group_families/clifford_forms.md`,
  `five_direction_exclusion.md`, `jordan_exclusion.md`.
* Primitive mixed cases: `seventh_pass/primitive_paired/README.md`,
  `three_site_gain.md`, `matrix_endpoint.md`.

## Exact Lie profiles worth retaining in an appendix

For irreducible `sl_2`, the scalar local profile is `[L,3L,L,0]` and the
pure-gate profile is `[2L−1,6L−1,6L−1,2L−1,0]`. For `p≥2`,

`γ_pure/B=1+1/(2p+1)−(p²−1)/[L(4p²−1)]`.

This is exact for the displayed nilpotent curve and a lower bound for
arbitrary spanning curves. At fixed `L`, it tends to `1−1/(4L)`;
the corresponding scalar response tends to `5/8`. The eigenvalues of
the middle cross-Casimir block are `ℓ,−2,−ℓ−2`.

For the unamplified adjoint family, `ρ=n²−n` and `ψ=n²−1` exactly;
`τ≥8ψ` excludes it at sufficient ratio `2/(n+1)`. The degree-minimal
rank-one square-zero matrix curve spanning `sl_n` has degree `n²−2`.
After amplification its degree is `m(n²−1)−1`. A principal `sl_2`
restriction alone does not preserve the needed marked orbit; this was
why the subsequent fundamental-block calculation was necessary.

## Surviving sources within the practical budgets

| Source | Admissible concrete scale | Proved performance | What remains open |
|---|---|---|---|
| Primitive vector row stacks `(ΛV/(ω))_a^s→(ΛV/(ω))_(a+1)` | 992,064 screened parameters; **5,403** remain (5,300 with `a=1`, 103 with `a=2`) | Exact scalar rank and pure gate; **986,661** excluded throughout `[1.244,1.245]` | Generic padding rank in low spectator range `N<5s` |
| Nonrectangular cubic isotypic sectors | `q=3,a=11,μ=(2,1,0),n=25`; size `3,837,663,784,553,040,000`; degree **8,772**; 2,925 coefficients | Necessary certificate **0.481243459** | Actual generic responses; weak upper certificates do not exclude |
| Odd products of balanced primitive quotient maps | 24 doubly capped new products; **22** unresolved, including all **10** proved-deficit cases | Three ambient-22 factors: size `34,926,020,493,949,376`, degree **10,647**, `γ/b≤0.863115`, necessary certificate **0.138663** | Larger quotient-kernel images and generic pair multiplicity-space ranks |
| Short cyclic cubic restriction | Ambient 23: size **1,144,066**, degree at most **204**, nc-full | `γ≤1,094,684`, `τ≤11,439,510`, necessary certificate **0.0431744** | Generic rank and padding response; all-dimension matching theorem |
| Central amplification of that short cubic | Ambient 23, `p=23`: size **18,446,693,477,654,742,300**, degree at most **9,634** | Nc-full and within both caps | Even informative generic joint bounds remain open |
| Original cubic osculating restriction | Ambient 23: degree **60**, 61 coefficients, square size **1,144,066** | `ψ≥1,123,722`, `γ≤1,094,684`: genuine deficit; necessary certificate **0.0247280** | Exact nc rank and generic responses |

### Primitive row stacks are a distinct remaining family

Let `P(N,j)=C(N,j)−C(N,j−2)`, and take
`T:(ΛV/(ω))_a^s→(ΛV/(ω))_(a+1)`, with `N` even, `s≥2`, `a<N/2`.
There are `sN` coefficients and a pure product curve of degree `sN−1`.
Its nc rank is the minimum of the two side dimensions. The exact scalar
rank is `P(N,a+1)−max(0,P(N−s,a+1))`; the exact pure gate is
`γ=ρ+P(N−1,a)`. Every nonzero mark degenerates to a pure mark.

Primitive padding is computed from the ordinary row-stack cokernel after
quotienting by the symplectic relation. In the range `2a≤N−5s`, spectator
Lefschetz proves injectivity and gives an exact coefficient formula.
Restricted two-/three-/four-color padding excludes many cases beyond it.
The remaining 5,403 cases are not resolved by the later balanced single-
primitive-factor × Koszul-pair exclusions.

Small concrete unresolved example: `N=14,a=1,s=6`, 84 coefficients,
degree 83, `b=84`, exact pure `γ=76`, and `τ≥522`.
The largest capped exact-region necessary threshold is **0.880983055**
at `N=512,a=8,s=56`, degree 28,671. The old 0.885108 example misses
the coefficient cap. References:
`sixth_pass/small_coefficient_families/README.md` and
`sixth_pass/model_audit/primitive_vector_padding_audit.md`.

### Several primitive relations: what the method ceiling means

The quotient-product construction takes an odd tensor product of balanced
vector maps modulo separate alternating quadratic relations. Full nc rank
and minimal-degree spanning curves are proved. For three ambient-22 factors,
the current padding upper bound is `τ/b≤9.948733`, far from what is needed
to beat 1.244374632 with the current gate bound.

The universal cubic-kernel source is too small: even a perfect image
estimate and a zero gate upper bound could certify at most **1.122443**
among the 24 products. **This is a method limitation, not an exclusion.**
Two same-parity primitive factors do not form a scalar-invertible factor:
residual `SL_2` branching exhibits missing target types. The smallest
pair has exact scalar rank **169 in size 196**; that calculation excludes
two of the 24 products. Larger branching upper bounds need not be attained.
Reference: `seventh_pass/quotient_exterior_families/README.md`,
`even_pair_obstruction.md`, `even_pair_consequences.md`.

### Restricted cubic methods and finite scope

Short cyclic cubic curves interpolate decomposable forms through local
monomial supports. Perfect matchings certify full nc rank for all odd
ambient dimensions 5 through 23 that were checked; no all-dimension claim
is made. The curve's coefficient span may exceed the monomial support but
contains it, preserving nc fullness. The osculating curve
`v∧v^[1]∧v^[2]` instead uses a convex-weight monomial degeneration and a
matching/Hall lower certificate; full nc rank is not asserted there.
Small original osculating cases 5,7,9,11,13 are excluded for all spanning
curves using exact rational homogeneous masks. Full-space upper-response
identities transfer to restrictions, while full-space lower witnesses
generally do not. Reference:
`seventh_pass/restricted_curve_families/README.md`.

## Additional grouped sources to acknowledge

* Cubic isotypic rectangles also remain open: at `n=25`, size
  `738,012,266,260,200,000`, degree 8,772, certificate **0.483510021**.
  Their nonrectangular variants add determinant-twisted Schur sectors.
  Methods are skew Howe duality, diagonal empty/full-row blocks, and
  universal cubic kernels. See
  `fifth_pass/new_graded_families/README.md` and
  `sixth_pass/small_coefficient_families/README.md`.
* Full odd-form spaces and odd-form row stacks can pass the coefficient-
  dimension cap while their currently supplied curves exceed degree 29,999.
  In particular, the cubic full-space certificate 0.326338 at ambient 57
  uses 29,260 coefficients but the known degree bound is 185,192.
  Do not list that example as degree-admissible. The ordinary odd-form
  asymptotic theorem is covered by the asymptotic brief.
* Quadratic stacks/hooks, bigraded Sylvester maps, multi-Segre products,
  symmetric Hankel/shared-interface families can be grouped in a brief
  appendix rather than treated as an additional unresolved result here.
* The earlier positive-characteristic nilpotence proposal is outside the
  user's degree-much-smaller-than-characteristic model. It is distinct
  from the characteristic-independent full two-form exclusion above.

## Presentation conclusion supported by the results

Many factors admit very small marked rank, and some have proved actual
gate deficits. The padding response nevertheless excludes numerous full
families below the concatenated-Koszul benchmark. The new practical
frontier consists of specific quotient and restricted-support generic-rank
questions. Exact unrestricted asymptotics do not settle those finite
responses, and the survey is not a universal theorem about all testers.

# Primitive families: source map and large-scale profiles

3 November 2026. This note removes the finite presentation/degree caps for
plotting, in characteristic zero or a sufficiently large characteristic
adapted to each scale. It distinguishes retained results from a new elementary
corollary of the retained flat-degeneration calculations. No rank experiments
or large parameter scans are run.

## What “primitive” means, and where to read

All these labels refer to vector multiplication in an exterior algebra modulo
an alternating quadratic relation:

`A = Λ(V)/(ω)`, with `ω` of maximal alternating rank,

`P(N,j) = max(0, C(N,j) − C(N,j−2))`.

“Primitive” is the symplectic/Lefschetz terminology for these graded quotient
representations. It does not mean that the tester is indivisible or extremal.

| Plot label | Construction | Main pass and source |
| --- | --- | --- |
| Primitive row stacks | `(A_a)^s → A_(a+1)`, `(w_i) ↦ Σv_i∧w_i` | **005**, [primitive vector result](../../pass_005/new_group_families/primitive_vector_result.md); **006**, [padding/curve audit](../../pass_006/model_audit/primitive_vector_padding_audit.md), and [remaining small-coefficient cases](../../pass_006/small_coefficient_families/README.md). |
| Primitive × Koszul pair | Balanced `T_d(v):A_a→A_(a+1)` tensor `K_(a;n)⊗K_(n−a−1;n)` | **007**, [mixed primitive family](../../pass_007/primitive_paired/README.md). |
| Primitive × Mat_n | The full-matrix endpoint of the preceding construction | **007**, [matrix endpoint](../../pass_007/primitive_paired/matrix_endpoint.md). |
| Odd primitive products | An odd external tensor product of balanced `T_d` factors | **007**, [quotient exterior families](../../pass_007/quotient_exterior_families/README.md). |

For a balanced factor,

`N_d=d²+2d−2`, `a_d=(d²+d−2)/2`,

`B_d=P(N_d,a_d)=P(N_d,a_d+1)`, `r_d=P(N_d−1,a_d)`.

These formulas hold for every integer `d≥2`; the old `d≤7` range came only
from the matrix-size cap. The factor has full nc rank `B_d`. For the cleanest
large-scale curves below, `d` is even, so the ambient alternating form is
nondegenerate and all nonzero vector marks are in one symplectic orbit.

## 1. Exact primitive row-stack ray: a retained theorem

Fix `a=8`, take even `s`, and put `N=9s+8`. The source and target dimensions
are `sP(N,8)` and `P(N,9)`. Nc rank is their minimum; the plotted matrix
coordinate is their **maximum**. The pure spanning curve has exact degree
`D=sN−1`.

The exact scalar and gate ranks are

`ρ=P(N,9)−P(N−s,9)`, `γ=ρ+P(N−1,8)`.

Writing `κ_s` for the retained row-Casimir cokernel polynomial,

`τ=10P(N,9)−[z^9]κ_s(z)(1−z²)(1+z)^(N−5s)`.

These are equalities because `2a≤N−5s` throughout this ray. The exact local
threshold tends to

`c_* → 0.9243230570518555…`.

The extractor obtains this limit by taking the leading polynomial coefficient
in `s` in the exact formulas; it is stored as an exact rational. The primitive
correction `C(N,j−2)` is lower order at fixed `j`, so this ray has the same
limit as its ordinary exterior analogue. This is a fixed-`a` limit, not the
subsequent `a→∞` limit that recovers the concatenated-Koszul benchmark.

Its scales are `log₂(matrix side)=9 log₂s+O(1)` and `D~9s²`.

## 2. Mixed factors: rigorous bound curves, not exact profiles

The [active-block primitive padding theorem](../../pass_007/primitive_paired/README.md)
gives an exact `q_d=τ(T_d)` in every dimension. As even `d→∞`, elementary
fixed-shift binomial ratios give

`r_d/B_d→1/2`, `q_d/B_d→55/8`.

The [matrix endpoint proof](../../pass_007/primitive_paired/matrix_endpoint.md)
also gives

`R_2(d)=Σ_(k=0)^3 (2,8,8,2)_k P(N_d−4,a_d−k)`,

hence `R_2(d)/B_d→20/16=5/4`. For `T_d⊗Mat_n`, its retained scalar/marked
corner witnesses yield

`G=max(floor(n/2)R_2+(n mod2)r_d,
       2r_d+floor((n−1)/2)R_2+((n−1) mod2)r_d)`,

`τ≥n q_d`, size `n B_d`, and exact degree `N_d n²−1`.

The resulting sufficient thresholds satisfy

- fixed `n=2`: `c_suff→8/7`;
- fixed `n=4`: `c_suff→10/7`.

These are limits of **upper-bound certificates**, not claimed limits of the
actual required ratio. In particular the second bound exceeding `c₀` does
not prove a breach. Improving the actual scalar blowup or the generic padding
can lower the threshold.

For the ray `T_d⊗K_(1;d+1)⊗K_(d−1;d+1)`, write `n=d+1`,
`L=C(n,1)C(n,2)`, and `B=B_dL`. The previous source has full column nc rank

`H=P(N_d,a_d−1) C(n,0) C(n,n−3)`.

The simple retained bounds are

`γ≤B−(floor(H/2)+1)+r_d(n−1)²`, `τ≤10B`,

`γ≥max(B/2, r_d[L+(n−1)²])`, `τ≥q_dL`.

They give the asymptotic certificate bracket

`1/6 ≤ liminf c_* ≤ limsup c_* ≤16/7`.

This is deliberately the elementary product/differential bracket; it is not
claimed to be the best available bound. The gap identifies the actual
mixed generic padding and marked-gate ranks as the next quantities to compute.
The universal cubic source vanishes at ordinary source degree `a=1`, so
improving that particular cubic map cannot close this gap.

## 3. New corollary: exact large-d profile of odd primitive products

Fix an odd integer `q≥3`, and take `q` identical balanced factors with even
`d→∞`. Put `B=B_d^q`. The retained full-nc-rank and curve arguments give

`ψ=B`, `r=r_d^q`, and exact degree `D=N_d^q−1`.

Then the actual normalized scalar, gate and padding ranks satisfy

**`(ρ/B,γ/B,τ/B) → (1/2, 1/2+2^(−q),55/8)`**,

and therefore the actual local threshold has the limit

**`c_q =16/7−2^(5−q)/7`**.

In particular the triple products have limit `12/7`, and fixed odd `q`
followed by `q→∞` approaches `16/7`. This is an uncapped theorem; the retained
24 capped products and their unresolved statuses are unaffected.

This corollary adds a gate lower bound to the already retained scalar,
padding and cubic-kernel witnesses. The proof is below. Its free-site count
`f` is only a proof parameter: the actual tester is indexed by `d,q`.
One first obtains bounds for every fixed `f`, lets `d→∞`, and then lets `f`
grow to squeeze the **single actual limit in d at fixed q**. No unproved
exchange of two tester-family limits is used.

### Flat quotient blocks and their asymptotic weights

Fix an even `f`, and later take even `d≥f`. Degenerate each alternating
relation to a symplectic support of dimension `N_d−f`, leaving `f` common
free coordinates. As proved in the [original product note](../../pass_007/quotient_exterior_families/README.md),
this preserves the source and target Hilbert dimensions through degree
`a_d+1` because `f≤d`. Rank witnesses at the degenerate relations therefore
lower-bound the generic original ranks.

A site is all empty, all full, or one of `2^q−2` partial occupancy patterns.
The empty/full sites carry ordinary odd exterior generators. With `k`
active sites, scalar multiplication is exterior multiplication by a vector
on `Λ^j F^k`. The five-direction padding and universal cubic-image profiles
are exactly the recorded `PAD` and `KER` profiles.

For every fixed `f` and `0≤ell≤f`,

`P(N_d−f,a_d−ell)/B_d → 2^(−f)`.

To see this, divide the binomial terms by `C(N_d,a_d)`. A fixed number of
removed coordinates/shifts gives the ratio `2^(−f)`, because `a_d/N_d→1/2`.
The primitive correction is

`1−a_d(a_d−1)/[(N_d−a_d+1)(N_d−a_d+2)] ~4/d`.

The corresponding correction after the fixed shift is also `~4/d`, so it
cancels in the ratio. Thus each product spectator weight, divided by `B`,
tends to `2^(−qf)`.

Let `p_q=2^(1−q)` and `K~Binomial(f,p_q)`. The limiting scalar diagonal
witness is

`S_f=1/2[1−(1−p_q)^f]`.

The limiting padding and cubic-image witnesses are

`Z_f=E[z(K)]`, `J_f=E[j(K)]`,

where

| k | 0 | 1 | 2 | 3 | 4 | k≥5 |
| --- | --- | --- | --- | --- | --- | --- |
| z(k) | 0 | 3 | 9/2 | 11/2 | 25/4 | 55/8 |
| j(k) | 0 | 0 | 0 | 5/4 | 5/2 | 25/8 |

These entries are sums of the retained grade profiles divided by `2^k`.
Since fixed `q` gives `p_q>0`, `K→∞` in probability as `f→∞`; hence

`S_f→1/2`, `Z_f→55/8`, `J_f→25/8`.

### The first-site marked-gate lemma

Choose the first free site as the pure mark. On a block where that site is
partial, the mark is zero and the triangular gate has rank equal to the
scalar diagonal witness on that block.

On a block where the first site is active, the mark is wedge multiplication
by its first exterior generator. Its kernel equals its image from the
preceding degree. Any other vector wedge map sends that kernel into the
mark's image, so the residual map from its kernel to its cokernel is zero.
Thus the triangular gate rank is twice the mark rank. A generic diagonal
vector has the same scalar rank as the mark on this active block, and the
rank is therefore `scalar diagonal rank + mark rank`.

Summing all blocks proves, on the specialized quotient,

`γ ≥ R_diag + r`.

The mark rank stays exactly `r` under this specialization. Indeed, splitting
off the first free coordinate gives rank equal to the degree-`a_d` Hilbert
function of the remaining quotient, namely `P(N_d−1,a_d)`. To check the deletion step explicitly, the relation has support dimension
`M=N_d−f` and the remaining free exterior factor has dimension `f−1`.
On each free degree `j≥0`, multiplication by the relation has support-source
degree `a_d−2−j < M/2`, because `M/2=a_d+(d−f)/2` and `f≤d`.
Lefschetz injectivity therefore gives relation rank `C(N_d−1,a_d−2)` and
quotient dimension exactly `P(N_d−1,a_d)`, as asserted.
All `q` factors multiply these ranks. Flatness of source and target and
lower semicontinuity of the marked matrix rank lift the witness to the
original maximal-rank relations. With even `d`, symplectic transitivity
identifies the first-site pure mark with the generic point of the specified
pure spanning curve. Finitely many rank-open conditions on the diagonal
mask coefficients can be imposed simultaneously.

This is the same contractible-block mechanism proved for the mixed family
in [pass 007](../../pass_007/primitive_paired/README.md); here it applies to
all `q` primitive factors.

### Squeezing the three actual ranks

The previous map has full column nc rank `H=P(N_d,a_d−1)^q`, with `H/B→1`.
The general scalar/nc factor-two inequality and the odd differential identity
give `ρ≤B−H/2`; the scalar/nc factor-two comparison also gives `ρ≥B/2`. Therefore `ρ/B→1/2`.

The general actual-gate upper bound gives `γ≤ρ+r`, while the new lemma
and the fixed-`f` degeneration give

`liminf_(d→∞)γ/B ≥ S_f+2^(−q)`.

Letting `f→∞` proves `γ/B→1/2+2^(−q)`.

Likewise the retained padding witness and universal cubic-kernel identity give

`liminf_(d→∞)τ/B ≥ Z_f`,

`limsup_(d→∞)τ/B ≤10−J_f`.

Sending `f→∞` squeezes both sides to `55/8`. Since its surplus above six
is positive, the threshold formula is continuous at this joint profile,
proving the stated `c_q`.

### Matrix/degree cost of this theoretical limit

Stirling's formula and the primitive correction give

`log₂ B =q d²+O_q(d)`,

`D=N_d^q−1 ~d^(2q) ~[log₂ B/q]^q`.

Thus the theorem can be described on the requested dimension/degree axes;
it is not just an abstract constant at an unspecified cost. It does not
optimize convergence rates or the choice of a short curve.

## 4. Explicit finite realization of the triple-product limit

The extractor uses `q=3`, `f=64`, and even `d` from 64 through 10,000.
No large occupancy dynamic program is needed. Put

`L=min_(0≤ell≤f) P(N_d−f,a_d−ell)/B_d`.

For any retained nonzero local rank contribution, each spectator shift
lies between zero and `f`; every product weight is at least `L^q`. Multiply
this lower bound by the exact integer sums

`Σ_k C(f,k)(2^q−2)^(f−k) Σ_j profile(k,j)`

for scalar, padding and cubic-image profiles. They give finite `R_diag/B`,
`τ_lower/B` and `J_lower/B`. Use the new gate lower `R_diag/B+r/B`, the
strictly valid fallback `γ/B≥1/2`, and

`γ/B≤1−[P(N_d,a_d−1)/B_d]^q/2 +[r_d/B_d]^q`,

`τ/B≤10−J_lower/B`.

All ratios are computed by short exact rational products; the enormous
binomial dimensions need never be constructed. Exported lower thresholds
are rounded downward and upper thresholds upward to 12 decimal places.
For example:

| d | log₂ matrix dimension (approximately) | Proved lower c | Proved upper c |
| ---: | ---: | ---: | ---: |
| 512 | 789,446.84 | 1.474807681173 | 2.826470283505 |
| 1,024 | 3,151,808.85 | 1.645998001154 | 1.915164042841 |
| 2,048 | 12,595,130.85 | 1.696302479208 | 1.761834526132 |
| 10,000 | 300,059,917.13 | 1.713354033221 | 1.716400710895 |

The d=512 certificate already exceeds the historical comparison value.
This is a new **theoretical-scale** consequence; none of these points meets
the practical matrix cap. The fixed-f method is intentionally conservative.
The exact limiting theorem uses arbitrary fixed f and the squeeze above.

The logarithmic matrix coordinates use Stirling with its first correction
and an explicit remainder bound. Error metadata applies to the high-precision
decimal string before the plotting float is rounded.

## Reproduce and interpret

Run `python3 research_log/presentation/plots/primitive_large_scale.py`.
It writes [primitive_large_scale.json](primitive_large_scale.json), including
73 parameter-matched records, exact limiting constants where proved, and
fixed-f limiting bounds. Runtime is well below a second on this machine.
The new odd-product corollary should be attributed to this note; the other
rows merely extend retained formulas beyond the old finite screen.

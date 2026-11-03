# Presentation content brief: asymptotic families

All paths below are relative to the repository root. This is source material
for the slides, not a new mathematical claim.

## Notation and claims that must stay distinct

Use `b=psi(T)`, `rho` generic scalar rank, `r` actual curve rank,
`gamma=rank[[P(t),Y],[0,P(t)]]`, and `tau=rho(K_(2;5) tensor T)`.
The leading local budget is `4gamma+c tau >= (4+6c)b`, `c=g/k`.
For a full-nc square tester of size N, b=N; for rectangular families they
need not coincide. Use `x=rho/b, y=gamma/b, z=tau/b` in a profile table.

When y<1 and z>6, the exact response threshold is
`c_*=4(1-y)/(z-6)`. **Upper response bounds** certify a necessary lower bound
on c; **lower response bounds** certify a sufficient upper bound on c.
Do not put those two kinds of numbers in one unlabeled column.

The original hybrid writeup sometimes calls `rho/psi` gamma. In the new
notes gamma means the actual triangular-gate rank. For the constant-rank
Pieri families, `rho/b -> 1` but **`gamma/b -> 2`**, not one.

The `1.244374632` value is an older *benchmark*, not a universal barrier.
The user has now confirmed they misremembered the concatenation constant.
Formal asymptotics let size and, when needed, field size grow. They do not
assert an infinite limiting sequence at a fixed 256-bit prime.

## 1. Concatenated / stacked vector Koszul family

Construction:
`T_(s,p):(Lambda^p V)^s -> Lambda^(p+1)V`,
`(u_i) -> sum_i x_i wedge u_i`, `n=dim V=s(p+1)+p`.
Square size / nc rank `b=binom(n,p+1)`.
Collinear-vector spanning curve has
`r=binom(n-1,p)` and exact `gamma=rho+r`.
Generic scalar rank is exactly `rho=b-binom(n-s,p+1)`.

For fixed s, p -> infinity:
`rho/b -> 1-(1+1/s)^(-s)` and `r/b -> 1/(s+1)`.
Then s -> infinity:

    rho/b, gamma/b -> 1-1/e,
    tau/b -> 10-8149/(144e^3),
    c_* -> (4/e)/(4-8149/(144e^3)) = 1.244374632461704... .

Status: supplied exact family / asymptotic benchmark. Do not represent this
formal limiting number as a certified finite maximum under both caps; the
presentation should say that the capped optimal threshold was not optimized
in this project.
Methods: generic image is the exterior ideal of an s-plane; actual gate by
kernel-to-cokernel calculation; canonical five-color exterior/Pieri image.
Source: `adp_curve_rank_progress_2026-10-31/source_context/prior_adp_conversation.txt`
lines 883–910 and 1455 onward. The exact canonical row-stack image is also
proved independently in `research_log/pass_005/new_group_families/row_casimir_exact.md`.

## 2. Symmetric stacks and mixed tensor gradings

Symmetric construction:
`(Sym^d V)^s -> Sym^(d+1)V`, `dim V=(s-1)d+s`.
`b=s binom(n+d-1,d)`, `r=b/s`,
`rho=b-binom(n-s+d,d+1)`, and exact `gamma=rho+r`.
For fixed s, d -> infinity:
`gamma/b -> 1+1/s-(1-1/s)^s`.
Then s -> infinity gives the same `1-1/e` gate limit and the same
**certified necessary** limiting constant 1.244374632.
The original symmetric-padding derivation is an **upper rank bound**;
do not present its generic equality as proved merely from characters.
Methods: polynomial ideal quotient; Cauchy / Pieri missing target modules;
Jacobi–Trudi generating function.
Source: `research_log/pass_001/koszul_families/symmetric_family.md`.

Mixed tensor-grading construction: target `Z=tensor_i V_i`, source
`direct_sum_i S_i tensor (tensor_(j!=i)V_j)`, with
`sum_i s_i/n_i=1`. Write lambda_i=s_i/n_i.
`rho/b=1-product_i(1-lambda_i)` exactly; scaling every n_i,s_i makes
the actual curve rank negligible. In the regular regime lambda_i<=1/5,
the actual padding is exact, and splitting shares shows its limiting
threshold is strictly below 1.244374632, approaching it as all shares
become small. No theorem for lambda_i>1/5 is asserted there.
Method: actual antisymmetrizer / symmetric-group Casimir kernel,
Schur–Weyl decomposition; this is stronger than a character-only guess.
Source: `research_log/pass_002/correlated_families/multisegre_theorem.md`.

## 3. Constant-rank single-cell Young / Pieri plateaux

Construction in dimension 2k+1:
`S_((2p+1)^k,p,0^k) -> S_((2p+1)^k,p+1,0^k)` with vector coefficients.
Source and target have equal dimension b and full nc rank. All nonzero
coefficient matrices have the same scalar rank, so every actual spanning
curve has `r=rho` and **`gamma=2rho` exactly**.
Put epsilon=1-rho/b.

* Entire GL3 one-cell family: `tau/b-6 >= 16epsilon^2/(1-epsilon^2)`;
  equality on the central square family. This is a sharp family envelope.
* GL5 plateau: `epsilon=3q/(4q^2-1)`,
  `tau/b-6=8(q^2+2)/(q^2(q^2-1))`, q=p+2; exact formulas.
  Hence quadratic coefficient 128/9.
* Fixed k, p -> infinity: `epsilon ~ c_k/p`,
  `tau/b-6=4k/p^2+O_k(p^-3)`,
  `c_k=k binom(2k,k)/4^k`.
  The ratio `(tau/b-6)/epsilon^2 -> 4*16^k/[k binom(2k,k)^2]`.
  Sending k -> infinity afterwards gives 4pi. Both iterated orders were
  studied, but no assertion uniform over arbitrary joint growth.

Interpretation: genuine progress on the **padding-only quadratic surplus**;
these are not adverse actual-gate families because gamma/b approaches two.
No K_(2;5) deficit is proved here.
Methods: exact Pieri images + branching + Weyl dimensions; for higher k,
five-section Koszul complex on a flag/Grassmann bundle, Borel–Weil–Bott,
cohomology growth estimates.
Scope: general higher-plateau asymptotics are proved in characteristic zero.
GL5 formulas have the explicit valid range characteristic ell>5p+5 for p>=2.
Do not silently transfer all higher-plateau asymptotics to the fixed prime.
Sources: `research_log/pass_001/koszul_families/gl3_pieri_theorem.md`;
`research_log/pass_002/young_and_stacked/{gl5_plateau_family.md,
gl5_plateau_positive_characteristic.md,higher_plateau_asymptotic.md,
plateau_joint_regimes.md}`.
Primary reference: Derek Wu, arXiv:2405.05895, Theorem 1 / Section 2.2;
Sam–Weyman arXiv:0907.4505; Küronya arXiv:math/0501491.

## 4. Odd exterior forms, multigraded versions and rectangular sectors

Base construction: `W_(a,q)(phi):Lambda^a V -> Lambda^(a+q)V`,
`dim V=2a+q`, q odd; full coefficient space Lambda^q V.
`b=binom(2a+q,a)` and decomposable-mark rank `r=binom(2a,a)`.
For fixed q and a -> infinity, the **exact** normalized limits are

    (rho/b, gamma/b, tau/b) -> (1/2, 1/2+2^(-q), 55/8).

The exact normalized asymptotic threshold is
`c_q=16/7-2^(5-q)/7`: q=3 gives12/7; q=5 gives15/7; q -> infinity
through odd integers gives16/7. At c=c_q finite corrections remain relevant.
This strengthens the older 1.244 benchmark only in the formal regime;
retained finite examples defeating c=2 exceed the practical size cap.

Multigraded construction: replace Lambda^q V by
`tensor_i Lambda^(q_i) V_i`, with odd total Q=sum q_i; act on
`tensor_i Lambda^(a_i)V_i -> tensor_i Lambda^(a_i+q_i)V_i`.
Fix q_i and let every a_i -> infinity: same exact triple, with q replaced by Q.
All-vector case is a tensor product of central Koszul testers and has an
explicit minimum-degree mixed-radix spanning curve.

Rectangular-sector construction: odd Q,
`Sym^Q V : S_(Q^a)V -> S_(Q^(a+1))V`, `dim V=2a+1`.
Realize this as an SL_Q-invariant sector of Lambda(V tensor F^Q).
Pure-power mark has
`r/b=product_(h=1)^Q (a+h)/(2a+h) -> 2^(-Q)`.
The same exact unamplified profile and threshold hold in the audited range
ell>nQ, additionally ell>curve degree for the explicit finite-field curve.

Methods: odd coefficients anticommute; noncommutative product-rank bound
extracts many free exterior-algebra modules via the socle. The same modules
give matching lower and upper rank limits. Canonical five-generator ranks
are `[10,50,100,50,10,0]`, whose sum/32 is55/8. Actual gate lower bound comes
from occupancy-triangular kernel-to-cokernel blocks. Rectangular sectors use
exterior Cauchy / skew Howe duality and determinant-isotypic components.
No conjectural generic exterior-ideal Hilbert series is assumed.

Sources: `research_log/pass_003/odd_exterior_forms/theorem.md`;
`research_log/pass_004/rectangular_sectors/exact_limit.md` (supersedes
older limsup-only claims); `research_log/pass_003/odd_wedge_amplification/
{multigraded_family.md,rectangular_schur_family.md}`.
Primary background: Lundqvist–Nicklasson arXiv:1803.03563 (not assumed);
Doty arXiv:math/0610591; Nazarov–Postnova–Scrimshaw, *Skew Howe duality and
limit shapes of Young diagrams*, Section2.2.

Practical comparisons need the later coefficient-model audit. E.g. the old
174-case size-only odd-form scan is superseded by nonfree syzygy improvements
and the dense-slot restriction. `research_log/pass_006/small_coefficient_families/README.md`
Section 3 retains 29 full-space odd-form cases by **coefficient dimension**,
best certificate0.326337983134, but the available degree bound for that best
case exceeds29999. Thus that row is not a proved original-degree-admissible
construction. Cubic rectangular/isotypic examples do have short curves:
best rectangle certificate0.483510020811; best nonrectangle0.481243458972,
the latter with degree8772. These are lower bounds on necessary c, not
exclusions of actual responses.

### Odd primitive products: 3 November follow-up

The balanced quotient maps from pass 007 also have this exact limiting
profile: for fixed odd `q>=3`, take `T_d` on `Lambda(V)/(omega)`, with
`dim V=d²+2d−2`, and let even `d` grow in `T_d^{tensor q}`. Then
`(rho,gamma,tau)/b -> (1/2,1/2+2^(-q),55/8)` and `c_* -> c_q`.
Flat relation degeneration leaves free exterior sites. The first-site
marked-gate lemma gives `gamma>=R_diag+r`, with marked rank preserved;
binomial occupancy weights then squeeze all three actual limits.
The [proof and source map](plots/primitive_large_scale.md) distinguish this
uncapped corollary from the 22 still-open capped products. No generic
maximal-rank assumption on multiplicity spaces is made.

## 5. Central Koszul amplification of odd forms

Construction: `K_(p;2p+1) tensor W_(a,q)` (or the preceding multigraded /
rectangular coefficient algebra). Write
`d=binom(2p+1,p)`, `b=d binom(2a+q,a)`,
`delta_p=d/2^(2p+1) ~ 1/sqrt(pi p)`, alpha_p=(p+1)/(2p+1).
For fixed p,q and a -> infinity:

    rho/b -> 1-delta_p,
    tau/b -> theta_p = 6+4/p+O(p^-2),
    gamma/b <= 1-delta_p+alpha_p 2^(-q)+o(1).

Scalar and padding limits are exact in the characteristic range preserving
the canonical ranks. **The amplified gate equality at fixed `(p,q)` is not proved.**
The characteristic-zero canonical ranks always give valid upper bounds
after reduction of the integer matrix, so the adverse-family theorem
does not need an unrestricted modular Kostant theorem.

Choose p for the desired c, then odd q making alpha_p2^-q small relative to
delta_p, then sufficiently large a. This yields necessary ratios with
lower bound asymptotic to `sqrt(p/pi)`, hence no fixed finite c works for
the unrestricted family. This does **not** give one tester with tau<6b.

**3 November refinement:** the finite sandwiches plus `gamma>=rho` prove
the actual threshold's growth, not only a lower certificate, on the explicit
path `m=2p+1`, `q=least odd integer >=log2 p`, `a=10^4 m^4 q²`:
`c_*~sqrt(p/pi)`. The field grows with the scale. See the
[finite bounds, proof and construction costs](plots/large_scale_limits.md).
No fixed-`(p,q)` gate equality is used.

Methods: free-module reduction + particle-hole duality identifies the
actual padding differential with a GL6 parabolic cohomology complex;
Kostant's theorem computes it. Hook-content identities reduce the finite
correction to a 5-by-5 moment determinant. Actual multiplicity maps are
checked; common representation types alone do not establish rank.
Primary reference: Kostant, *Lie Algebra Cohomology and the Generalized
Borel–Weil Theorem*, Annals74 (1961), Theorem5.14 (local PDF in literature).

Practical status: displayed finite examples defeat c=3,4,5; the later
weighted product certificate defeats5.0549. They have curve degree below
2^240 but far above29999 and astronomical matrix size. The original c=5
example has a=16005899303121 and size at least2^a. A proved free-module
method obstruction already requires
`N >= 10 binom(25,12)^3 > 2^64` for p>=2 and odd auxiliary degree>=3.
This is a limitation of that proof mechanism, not exclusion of every
proper restricted amplifier.
Sources: `research_log/pass_003/odd_wedge_amplification/
{amplification_derivation.md,finite_amplifier_bounds.md,
finite_optimization_summary.md,weighted_finite_error.md}`;
`research_log/pass_004/amplification_size_barrier/README.md`.

## Suggested compact slide grouping

1. One table row each for stacked Koszul, constant-rank Pieri, odd forms /
   multigraded / rectangular sectors, and amplified odd forms.
2. A dedicated theoretical slide for the asymptotic profile mismatch:
   scalar deficit delta_p~p^-1/2 versus padding surplus~4/p; actual curve
   term is made small by q. State why this defeats every fixed ratio and
   why it does not fit the practical caps.
3. Keep practical finite certificates in a second table, with explicit
   column headings `necessary c lower bound` versus `sufficient c upper bound`.
4. Mark unknown multiplicity-space ranks and restricted-family asymptotics
   as OPEN; there is no need to invent a conjecture where the notes only
   record an unresolved calculation.

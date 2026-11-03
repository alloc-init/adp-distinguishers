# ADP distinguisher research

## New counterexample-family result: necessary ratio at least 16/7

**The renewed family search has produced a stronger obstruction.** Odd-degree
exterior multiplication

    T_(a,q): Λ^q V -> Hom(Λ^a V, Λ^(a+q)V),   dim V=2a+q, q odd,

has full nc rank `B=binom(2a+q,a)` and an explicit spanning curve of
decomposable q-forms. For fixed q and a tending to infinity,

    gamma/B <= 1/2+2^(-q)+o(1),
    tau/B   <= 55/8+o(1).

Thus a uniform padding ratio must satisfy

    c >= 16/7 - 2^(5-q)/7.

The q=3 family already forces at least **12/7**; allowing fixed odd q to
grow forces at least **16/7 ≈ 2.285714**, improving the supplied
approximately **1.24437** obstruction. This is a necessary bound, not a
sufficiency claim. A uniformly negative family for every c has not yet
been established.

[Full proof](../pass_003/odd_exterior_forms/theorem.md) ·
[product-rank audit](../pass_003/odd_exterior_forms/product_rank_audit.md) ·
[curve and field audit](../pass_003/odd_form_curve_and_field_audit.md) ·
[exact finite certificates](../pass_003/odd_exterior_forms/finite_bounds.json).

The proof holds in every characteristic for algebraic generic ranks. It
retains the actual low-rank curve, rather than replacing its mark by a
generic q-form. The key is a five-factor product-rank lower bound and
simultaneously embedded free exterior-algebra modules, which force a large
actual padding kernel. No large tester matrices were constructed.

Concrete finite bounds certify failure at **c=5/4** for q=3,a=1600 and at
**c=2** for q=5,a=30000. The curve-degree bounds for these examples are
well below a 256-bit prime. These are large mathematical testers; the
certificates evaluate binomial formulas, not their ambient matrices.

The material below records earlier results and the broader research path.

## 2 November 2026 session

The starting checkpoint is `../adp_curve_rank_progress_2026-10-31/research/README.md`.
Its inputs are the two supplied files under that archive's `source_context/`.
The original archive is retained unchanged.

The main open objective is a dimension-independent curve-aware inequality

\[
4\gamma+c\tau\ge (4+6c)\psi(\mathcal T),
\qquad \tau=\rho(K_{2;5}\otimes\mathcal T),
\]

or a family that disproves it for every fixed padding ratio `c`.
Here `gamma` is the actual marked triangular response; it is not a generic
unmarked response. A leading inequality alone does not pay the extra
determinant coordinate in the finite construction.

This session obtained new bounds relative to the supplied checkpoint. The
continued investigation **improves the Young-family quadratic surplus
coefficient from 16 to values approaching 4π**, and the third-pass odd-form family above subsequently raised the necessary
padding ratio to at least 16/7. Arbitrary shared coefficients remain unresolved.
No claim of priority over the literature is made.

## Continued investigation: strongest new conclusions

The [second-pass index](../pass_002/README.md) distinguishes final proofs,
superseded intermediate bounds, exact certificates, and unsuccessful probes.

1. **Coefficient dimension controls actual curve rank.** In characteristic
   zero or characteristic greater than the original polynomial degree, a
   spanning polynomial curve of rank `r` with `m` coefficient directions has
   `psi <= r floor((m+1)/2)`. This is sharp. The proof preserves coefficient
   dimension in an affine fixed-point replacement; the replacement has degree
   at most `m-1`. [Proof and field scope](../pass_002/curve_geometry/coefficient_dimension_bound.md).
2. **All nonzero curves of degree at most four satisfy `gamma>=psi+1`, in every
   characteristic.** Retaining the gate upper bound in the replacement proves
   the same for every curve with at most five coefficient directions, under
   the preceding characteristic hypothesis. Together with the four-direction
   Koszul theorem, this settles the entire leading joint inequality for
   `m<=4` and every `c>=0`, with additive margin at least `4` when
   `psi>0`. The five-direction padding bound remains open.
   [Degree-four proof](../pass_002/small_coefficients/degree_four_gate_theorem.md);
   [strict passive rank and gate margin](../pass_002/small_coefficients/strict_passive_rank_and_gate.md);
   [general degree-sensitive gate bound](../pass_002/small_coefficients/general_degree_gate_bound.md).
3. **A GL_5 single-cell family improves the quadratic comparison.** For
   `S_(2p+1,2p+1,p,0,0) -> S_(2p+1,2p+1,p+1,0,0)`, write
   `epsilon=1-rho/psi`. Then `(tau/psi-6)/epsilon^2 -> 128/9`.
   It lies below the whole GL_3 envelope for `p>=2`. Its actual gate remains
   favorable; this is not a larger necessary padding ratio. Characteristic
   zero; exceptional primes are not bounded uniformly.
   [Exact formula and proof](../pass_002/young_and_stacked/gl5_plateau_family.md).
4. **Rank-one actual curves force large shared interfaces.** If both flank
   curves have rank one and middle dimension `Delta`, then
   `s>=2 floor(Delta/2)` and `kappa>=4 floor(Delta/2)`. If only one curve has
   rank one, `s>=floor(Delta/2)` still holds. These statements allow shared
   coefficients and hold in every characteristic. The square rank-one case
   has sharp commutator bound `omega>=2 floor(N/2)`. A common triangular
   filtration with rank-one diagonal curves gives `N<=r+omega`, without an
   algebra-closure assumption.
   [Sharp direct argument](../pass_002/shared_interface/rank_one_direct_bound.txt);
   [one-sided argument](../pass_002/shared_interface/one_sided_rank_one_interface.txt).
5. **An exact infinite stacked Schur family is ruled out as an improvement.**
   The square stack `(S_(3,2) C^(6s-1))^s -> S_(3,3) C^(6s-1)` has exact
   gate and padding formulas. Its optimal uniform leading ratio is
   `31250/39197`, approximately `0.797255`. The all-size conclusion is
   certified by the actual maps on all 223 common representation types,
   not by extrapolating a finite size scan.
   [Proof and reproducible certificate](../pass_002/young_and_stacked/area6_exact_family.md).

An important obstruction to a simpler proof is now explicit: even with
three coefficient directions, no positive universal constant can bound the
Koszul surplus below by that constant times scalar corank. The central GL_3
family has surplus linear in its parameter and corank quadratic. Thus the
actual curve information cannot be discarded in a joint-budget argument.
[Exact counterexamples to proposed kernel bounds](../pass_002/small_coefficients/kernel_bound_obstructions.md).

## Further results after the second checkpoint

- **The Young quadratic constant approaches `4π`.** For fixed `k`, the
  single-cell pair `((2p+1)^k,p,0^k) -> ((2p+1)^k,p+1,0^k)` has
  `(tau/psi-6)/epsilon^2 -> 4*16^k/(k*binom(2k,k)^2)` as `p` tends to
  infinity. These constants tend to `4π` as `k` grows. The proof computes
  the actual five-direction response using a geometric Koszul complex;
  it does not substitute a larger exterior tester. Independent review
  checked the cohomology and map identification. The limits are iterated,
  and the characteristic-zero scope remains essential.
  [Proof, including an exact GL_7 correction](../pass_002/young_and_stacked/higher_plateau_asymptotic.md).
- **Every GL_5 single-cell Pieri space has `tau>=6psi`.** For the three
  inner rows, the stronger `tau>=6psi+5` follows from 72 exact positive
  polynomial certificates covering all legal partitions. The entire
  certificate reconstructs in approximately 1.2 seconds. This replaces
  the earlier finite scan with a universal result for this class.
  [Proof and certificate](../pass_002/young_and_stacked/gl5_all_pieri_theorem.md).
- **The low-degree gate bound is strict:** `gamma>=psi+1` for a nonzero
  curve of degree at most four, or at most five coefficient directions
  under the affine-replacement field condition. The new general input is
  `psi(T)<2r+psi(D_t)` for the actual passive mask at a generic curve mark.
  For coefficient dimension at most four, the joint margin is therefore
  at least **4 for every `c>=0`**, leaving **`4k-psi`** after the extra
  finite determinant coordinate.
  [Strict passive inequality and equality exclusion](../pass_002/small_coefficients/strict_passive_rank_and_gate.md).

The shape comparison has also advanced. The equal-gap plateau minimizes the
leading quadratic coefficient among the analyzed fixed regular self-dual
profiles in every odd dimension. In GL_5, an exact formula proves the
uniform bound `(tau/psi-6) > (128/9) epsilon^2` for the entire self-dual
middle-cell family, including unequal gaps and boundary scalings.
[General shape proof](../pass_002/young_and_stacked/selfdual_shape_optimality.md);
[exact GL_5 envelope](../pass_002/shared_interface/gl5_slope_optimization/theorem.md).

A new [bounded-curve-rank interface theorem](../pass_002/shared_interface/bounded_curve_rank_interface.md)
gives `Delta <= r(r+1)(2s+1)/2` when one full-nc flank curve has actual
rank `r`. In particular, **if either actual flank rank is at most two**,
`kappa >= (Delta-u-v)/3`. This handles a further shared-coefficient class
without an algebra-closure or independence assumption. The constants in the
general-rank statement grow quadratically with `r`, so it does not settle
the unrestricted dimension-independent target.

## Results and where to read them

### 1. No K_{2;5} deficit with at most four coefficient directions

[Proof](../pass_001/audit_extensions/four_coefficient_koszul.md).
For **every** rectangular matrix space of coefficient dimension at most four,
over every characteristic,

\[
\rho(K_{2;5}\otimes\mathcal T)\ge6\psi(\mathcal T).
\]

No equivariance, algebra closure, or curve-rank restriction is needed.
The key lemma says that the correlated first Koszul map of any spanning
list of `m` matrices has rank at least `(m-1) psi(T)`. After square
compression, its kernel embeds into a `psi(T)`-dimensional space over the
free skew field. Exterior duality and splitting `F^5=F^4+F` then give the
displayed result.

If `rho(T)<psi(T)`, the stronger bound is **`tau>=6 psi(T)+2`**.
Equality in the kernel estimate would produce two full-nc square pencils
with an exactly zero antisymmetric interface; the commuting-family descent
then forces full scalar rank. This initially excluded a fixed tester that fails for every padding ratio.
The later coefficient-dimension and gate bounds above now exclude growing
adverse families in this class as well, under the stated characteristic
condition.

More generally, if `dim(T)<=4` and `n>=dim(T)`, all `K_{p;n}` satisfy the
corresponding bound `rho(K_{p;n} tensor T)>=binom(n-1,p) psi(T)`.
This eliminates a coefficient-dimension class from the search for a
`K_{2;5}` deficit. The actual gate is handled by the separate later theorem.
Choosing four matrices from a larger tester does not preserve its nc rank
automatically.

### 2. Improved independent-chain estimates

[Proof and field audit](../pass_001/audit_extensions/chain_improvement.md).
For an independent chain of `m>=2` square bases of common scalar corank
`Delta`, with invertible passive bridges, the new odd-characteristic bound is

\[
\tau\ge6b+\frac{33m-40}{36}\Delta,\qquad b=\psi(\mathcal T).
\]

The key specialization uses one exterior direction for a fixed flank
matrix and three for the other flank. The surviving map is a
`K_{1;3}` response of a quotient space of known noncommutative rank.
It replaces the old per-interface `Delta/2` bound by `11 Delta/12`.

The convenient uniform ratio **`c=6`** gives leading margin at least
`Delta/3`; the archive used `c=14`. The sufficient two-base threshold
improves from `144/11` to `72/13`.

If every off-diagonal Flanders block has full scalar rank `Delta`, then

\[
\tau\ge6b+2(m-1)\Delta
\]

in **every characteristic**. The sufficient two-base leading threshold
improves from `8/3` to `2`; any `c>2` gives positive margin uniformly in
`m`, and `c=5/2` supplies at least `Delta`. Independence of the base
coefficient groups remains an essential hypothesis.

The same note gives an algebraic torus-and-support proof that all square
coupled-wedge spaces `T_{s,p}` have full noncommutative rank in every
characteristic. It checks the full scalar flank hypothesis explicitly for
`p=1`. These claims apply directly to the intended odd prime field, with
generic ranks interpreted algebraically.

### 3. A sharp envelope for the GL_3 middle-row Pieri family

[Exact formulas and proof](../pass_001/koszul_families/gl3_pieri_theorem.md).
For all middle-row single-cell maps, after a determinant twist,

\[
V\longrightarrow\operatorname{Hom}
(S_{(a+b+1,a)}V,S_{(a+b+1,a+1)}V),\qquad \dim V=3,
\]

put `epsilon=1-rho/psi` and `S=tau/psi-6`. Over characteristic zero,

\[
S\ge\frac{16\varepsilon^2}{1-\varepsilon^2}.
\]

Equality holds exactly at `a=b` for an individual member. The inequality
also holds for finite direct sums, shared coefficients, twists, transposes,
and repetitions. Thus the central square family is already optimal within
this class; moving off the center cannot improve its quadratic behavior.
This uses Wu's exact Koszul-image formula, followed by a new algebraic
optimization of the two-parameter response.

The user's tentative pair `S_(2p+1,p,1) -> S_(2p+1,p+1,1)` corresponds to
`a=p-1,b=p`; its asymptotic coefficient is `28`, versus the central `16`.
This interprets the tentative pair without imposing a definition on the
README's earlier notation. The actual gate rank in these constant-rank
spaces is `2 rho`; it is distinct from the normalized scalar-rank ratio.
No uniform positive-characteristic claim is made for unbounded partitions.

### 4. The reduced square problem for algebra-closed classes

[Proofs and conditional interface consequences](../pass_001/quantitative_interface/algebra_and_lie_bounds.txt).
For an `N` by `N` coefficient space with full nc rank, an irreducible
spanning curve of generic rank `r`, and maximum commutator rank `omega`,

\[
N\le r+\omega \quad\text{if the space is an associative algebra},
\]
\[
N\le r+2\omega \quad\text{if it is a complex Lie algebra}.
\]

The associative statement is algebraic in every characteristic; the Lie
statement is proved in characteristic zero. Both allow nonsplit extensions
and correlated composition factors. The proof separates one-dimensional
composition factors, which contribute to curve rank, from larger factors,
which contribute to a generic commutator.

These bounds are stronger than the proposed square inequality in these
classes. They **do not** apply automatically to the archive's spaces `P,Q`
or their rank-defect regularizations. Closing an arbitrary coefficient space
under multiplication or brackets can destroy both the curve-spanning and
small-commutator hypotheses. The note states the extra hypotheses and the
resulting interface constants explicitly.

### 5. The scalar-full gate margin in all characteristics

[Short proof](../pass_001/curve_degree/scalar_full_gate_any_characteristic.md).
If `rho(T)=psi(T)=b>0`, then every spanning polynomial curve gives
`gamma>=b+1` in every characteristic. The proof uses invariance of the
determinant under translations if the triangular residual vanished.
It replaces the previous trace proof, which required the characteristic
not to divide `b`.

## Verification and environment

- Exact rational checks cover **1,600** Pieri parameter pairs and verify the
  positive polynomial identity proving the sharp envelope. Run
  `python research_log/pass_001/koszul_families/gl3_pieri_check.py` from the repo root.
- **18** modular chain checks use primes `2,101,65521`, two seeds per
  case, and matrices of size at most `300`. They check the explicit
  two-direction transfer and full pairing lower bounds. The initial
  calibration and retained checks each took less than a second.
  See [results](../pass_001/audit_extensions/verification_results.json) and
  [setup/reproduction](../pass_001/audit_extensions/setup.txt).
- NumPy was installed only into the ignored local environment
  `research_log/pass_001/audit_extensions/.venv`; no global packages were changed.
  The Pieri algebra checks use the Python standard library.
- The main conclusions are proofs. Sampled ranks are lower certificates;
  repeated samples are not promoted to generic upper-bound proofs.

Retrieved PDFs are in [the literature catalog](../../literature/README.md).
Searchable source extractions accompany the relevant notes. The supplied
archive is unchanged.

## Remaining research target

The main unsolved problem is still quantitative compensation for arbitrary
shared coefficients. The chain specializations need independent parameter
groups; the algebra/Lie estimates need closure; neither hypothesis follows
from the general tester model. Exact zero-interface rigidity alone does not
bound small, nonzero residuals proportionally to `Delta`.

An earlier lead was a [stacked symmetric-power family](../pass_001/koszul_families/symmetric_family.md).
A proved one-sided response bound recovers the known stacked-Koszul
limiting necessary ratio, approximately `1.24437`, rather than improving it.
The exact response in general remains open. Finite canonical graded maps
have matching representation-theoretic upper bounds and modular lower
certificates; their exactness is not extrapolated to all sizes.

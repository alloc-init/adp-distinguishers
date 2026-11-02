# ADP distinguisher research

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

This session obtained new bounds relative to the supplied checkpoint, but
**did not find a stronger adverse family or resolve the unrestricted
shared-coefficient case**. No claim of priority over the literature is made.

## Results and where to read them

### 1. No K_{2;5} deficit with at most four coefficient directions

[Proof](audit_extensions/four_coefficient_koszul.md).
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
then forces full scalar rank. This also shows that no *fixed* tester in
this coefficient-dimension class fails the leading joint budget for every
padding ratio. The sufficient ratio can depend on the tester; a growing
family with unbounded required ratios is not excluded.

More generally, if `dim(T)<=4` and `n>=dim(T)`, all `K_{p;n}` satisfy the
corresponding bound `rho(K_{p;n} tensor T)>=binom(n-1,p) psi(T)`.
This eliminates a coefficient-dimension class from the search for a
`K_{2;5}` deficit. It does not bound the actual gate deficit or prove the
whole joint inequality. Choosing four matrices from a larger tester does
not preserve its nc rank automatically.

### 2. Improved independent-chain estimates

[Proof and field audit](audit_extensions/chain_improvement.md).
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

[Exact formulas and proof](koszul_families/gl3_pieri_theorem.md).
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

[Proofs and conditional interface consequences](quantitative_interface/algebra_and_lie_bounds.txt).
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

[Short proof](curve_degree/scalar_full_gate_any_characteristic.md).
If `rho(T)=psi(T)=b>0`, then every spanning polynomial curve gives
`gamma>=b+1` in every characteristic. The proof uses invariance of the
determinant under translations if the triangular residual vanished.
It replaces the previous trace proof, which required the characteristic
not to divide `b`.

## Verification and environment

- Exact rational checks cover **1,600** Pieri parameter pairs and verify the
  positive polynomial identity proving the sharp envelope. Run
  `python research_log/koszul_families/gl3_pieri_check.py` from the repo root.
- **18** modular chain checks use primes `2,101,65521`, two seeds per
  case, and matrices of size at most `300`. They check the explicit
  two-direction transfer and full pairing lower bounds. The initial
  calibration and retained checks each took less than a second.
  See [results](audit_extensions/verification_results.json) and
  [setup/reproduction](audit_extensions/setup.txt).
- NumPy was installed only into the ignored local environment
  `research_log/audit_extensions/.venv`; no global packages were changed.
  The Pieri algebra checks use the Python standard library.
- The main conclusions are proofs. Sampled ranks are lower certificates;
  repeated samples are not promoted to generic upper-bound proofs.

Retrieved PDFs are in [the literature catalog](../literature/README.md).
Searchable source extractions accompany the relevant notes. The supplied
archive is unchanged.

## Remaining research target

The main unsolved problem is still quantitative compensation for arbitrary
shared coefficients. The chain specializations need independent parameter
groups; the algebra/Lie estimates need closure; neither hypothesis follows
from the general tester model. Exact zero-interface rigidity alone does not
bound small, nonzero residuals proportionally to `Delta`.

A further lead is a [stacked symmetric-power family](koszul_families/symmetric_family.md).
A proved one-sided response bound recovers the known stacked-Koszul
limiting necessary ratio, approximately `1.24437`, rather than improving it.
The exact response in general remains open. Finite canonical graded maps
have matching representation-theoretic upper bounds and modular lower
certificates; their exactness is not extrapolated to all sizes.

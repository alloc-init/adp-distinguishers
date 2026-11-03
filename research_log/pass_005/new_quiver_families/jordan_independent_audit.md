# Independent audit of the Jordan-family exclusion

2 November 2026. Reviewed
`../new_group_families/jordan_exclusion.md`, `jordan_bounds.py`, the
retained n=2,3,5 certificates, and the Jordan/operator construction.
No mathematical issue was found in the stated exclusion.

* **Block decomposition.** For block diagonal symmetric A, Sym_n splits
  as the diagonal Sym_(n_i) blocks and one Mat_(n_i,n_j) block for each
  i<j. On the latter L_A is X↦A_i X+X A_j. Every cross block in the
  size-three-plus-one-residual decomposition has a size-three side.
  Setting the other side to zero and using the existing six-direction
  Sym_3 fixture gives a maximal exterior-up profile on that block.
* **Simultaneous lower bounds.** The witness for one cross block need
  not also realize the diagonal-block ranks. Each establishes its own
  nonempty rank-open condition in the same affine space of six block
  diagonal coefficient matrices. Their finite intersection is nonempty.
  Thus the use of independent witnesses is valid, including when cross
  blocks share a size-three coefficient block.
* **Characteristic transfer.** Running `jordan_bounds.py` rechecked all
  selected minor ranks and their integer squared Hadamard bounds. The
  maximum bit counts for n=2,3,5 are 84,354,420, respectively, so all
  needed determinants have absolute value below 2^210. The cross-block
  Sym_3 fixture already has the stronger bound 2^185. Trace-pairing
  self-adjointness and exterior duality are valid because characteristic
  is odd; the trace pairing on Sym_n has diagonal entries 1 and 2 in
  the natural symmetric basis.
* **Profiles.** The retained lower profiles have deficits
  (0,1,9,9,1,0), (0,1,6,6,1,0), and (0,1,8,8,1,0) for n=2,3,5.
  Together with the direct scalar n=1 profile, these give exactly the
  displayed y,z losses. The unused-coordinate convolution has U_p and
  V_p in the asserted degree positions.
* **Monotonicity and finite reduction.** For each residue class modulo
  three, the normalized loss is 2(An+B)/(n(n+1)), with A>0 and B≥0.
  Its derivative has numerator −A n^2−B(2n+1), hence is strictly
  negative. Therefore n=6,7,8 control all n≥6 at the uniform outer
  cutoff p≤30. The exact rational maxima and both size cutoffs were
  reproduced: 29185/23508 for the block argument, and
  2155678/1745235 for n=5. The n≤4 product-curve bound is
  26481/23255, also below the claimed uniform constant.
* **Actual curve.** The paired-point interpolation indeed spans every
  exterior coefficient direction tensored with a rank-one spanning set
  of Sym_n. The generic mark rank is binom(2p,p)n, since
  Sym_n→k^n, X↦Xu, is onto and v↦uv^T+vu^T is injective for u≠0 in
  odd characteristic. The curve degree is at most 3(mN−1)<2^66 under
  the tester-size cap; enough interpolation points exist in the intended
  field.

The resulting distinction in scope is correct: all actual spanning
curves are covered for n≥5; the small n≤4 argument uses the stated
product marks. The numerical constant is a sufficient response bound,
not an asserted exact generic threshold.

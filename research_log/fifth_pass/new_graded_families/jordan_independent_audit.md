# Independent audit of the Jordan exclusion

2 November 2026. Reviewed `../new_group_families/jordan_exclusion.md` and
reran its `jordan_bounds.py` with the existing audit environment. No issue
was found in the argument or retained certificates.

The cross-block argument is valid: every rectangular block has one
size-three side. Set the coefficients on the other side to zero and use
the six-direction Sym_3 fixture on that side; the resulting rectangular
action is a direct sum of copies of the fixture. This proves that each
required cross-block rank condition is a nonempty Zariski-open condition.
The diagonal-block conditions are also nonempty opens. Their pullbacks
to the single affine space of six block-diagonal coefficient tuples
intersect because that space is irreducible. The argument only needs
generic rank over the algebraic closure; it does not assume a common
finite-field point without a field-size argument.

The residue-class loss has the form
2(An+B)/(n(n+1)), with A>0 and B>=0. Its derivative has numerator
-2(A n^2+2Bn+B), so it strictly decreases. The n=6,7,8 and p<=30
reduction is therefore sound; the separate n=5 size bound p<=31 is also
correct.

The marked rank n does not require a nonisotropic vector. For every
nonzero u in odd characteristic, v -> uv^transpose+vu^transpose is
injective: choose j with u_j nonzero, use its diagonal entry to get
v_j=0, and then use row j to get every v_i=0. Nondegeneracy of the trace
pairing on symmetric matrices makes the dual map X -> Xu surjective.
Thus L_(uu^transpose) has rank n even when u is isotropic.

The reproducer verified the retained n=2,3,5 minors, with largest squared
Hadamard bit lengths 84,354,420. It reproduced the sufficient ratios
29185/23508 for the block argument, 2155678/1745235 for n=5, and
26481/23255 for the small-n product-curve bound. The claimed
characteristic greater than 2^210 preserves the displayed nonzero
integer minors. These computations support lower-rank certificates;
the exclusion does not misuse sampled ranks as generic upper bounds.

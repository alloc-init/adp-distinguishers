# The scalar-full gate margin does not require a trace assumption

2 November 2026. Status: proved. This replaces the trace step in the
supplied conversation's low-curve-rank argument, not the unresolved
positive scalar/noncommutative-rank gap case.

Work over an algebraically closed field of arbitrary characteristic, or
interpret all generic ranks over the algebraic closure of the base field.
Let a matrix space `T` have

\[
\rho(\mathcal T)=\psi(\mathcal T)=b>0,
\]

and let `P(t)` be a polynomial or rational curve spanning `T`. Define

\[
\gamma=\operatorname{rank}_{\mathrm{gen}}
\begin{pmatrix}P(t)&Y\\0&P(t)\end{pmatrix},\qquad Y\in\mathcal T.
\]

Then **`gamma >= b+1` in every characteristic**.

## Proof

Choose a fixed `b` by `b` submatrix on which one rank-`b` member of `T`
is invertible. Applying the same row and column restrictions to both
copies of the triangular response cannot increase its rank. The projected
curve still spans the projected coefficient space. It therefore suffices
to prove the result for a square space containing an invertible matrix.

Write `X=P(t)` and permute the two column blocks. For invertible `Y`,
Schur elimination gives

\[
\operatorname{rank}\begin{pmatrix}Y&X\\X&0\end{pmatrix}
=b+\operatorname{rank}(XY^{-1}X).
\]

Suppose, to the contrary, that the generic response has rank `b`. Then
`XY^{-1}X=0` for generic curve points `X` and invertible `Y` in `T`.
After clearing `det(Y)`, this is a polynomial identity in the curve
parameter and the coordinates of `Y`. It holds at every regular curve
point and every invertible `Y`.

For such `X,Y`, the matrix `Y^{-1}X` is square-zero. Consequently

\[
\det(Y+sX)=\det(Y)\det(I+sY^{-1}X)=\det(Y)
\]

for every scalar `s`. A square-zero matrix is nilpotent, so the second
determinant is exactly one in every characteristic. Density extends
this identity to all `Y` in `T`.

Choose finitely many regular curve evaluations `X_1,...,X_m` spanning `T`.
Successively translating by the `s_i X_i` shows that the determinant
restricted to `T` is invariant under every translation in `T`.
It must therefore be constant. Its value at zero is zero, contradicting
the existence of an invertible member. This proves the claim.

## Consequence for the local budget

The separable specialization with a rank-`b` coefficient gives
`tau=rho(K_{2;5} tensor T) >= 6b`. Thus for every real `c>=0`,

\[
4\gamma+c\tau-(4+6c)b\ge4.
\]

The result holds for every spanning actual curve in this class, with no
degree bound. For `k` ordinary gates and `g` padding gadgets, the surplus
over the allocation `(4k+6g+1)b` is at least `4k-b`; the extra coordinate
has been retained. This is a sufficient finite-size bound, not a claim
that it is optimal.

## Why replace the trace argument?

The source conversation uses `tr(Y^{-1}Y)=b` to show that a trace
functional is nonzero. That step only proves the assertion when the
characteristic does not divide `b`. The determinant-translation argument
has no such restriction and does not divide by a dimension or a
factorial. It uses no analytic or characteristic-zero representation
theory. This matters when interpreting statements uniformly over prime
fields, even though individual practical dimensions may be far below
the user's intended prime.

All claims here concern generic algebraic ranks. They do not assert that
each finite-field parameter choice attains a generic rank.

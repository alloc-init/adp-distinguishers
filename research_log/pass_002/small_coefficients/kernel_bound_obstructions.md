# Limits of strengthening the first-exterior kernel bound

2 November 2026. This records a failed quantitative route, not a new adverse
family. The earlier proved statement is

\[
\dim\ker D_1\le b,\qquad
D_1=\sum_i(e_i\wedge-)\otimes T_i,\quad b=\psi(\mathcal T),
\]

with strict inequality if (\rho(\mathcal T)<b).

## A three-coefficient counterexample to the proposed proportional bound

The tempting improvement (\dim\ker D_1\le\rho(\mathcal T)) is false
already in characteristic zero for three coefficient directions.
Use the central GL3 Pieri family recorded in
`research_log/pass_001/koszul_families/gl3_pieri_theorem.md`, with parameters
(a=b=q). To avoid collision with the parameter (b), denote the matrix
size and nc rank by (B). Its exact formulas are

\[
B=\frac{(q+1)(q+2)(2q+3)}2,\qquad
\Delta=\frac{(q+1)(q+2)}2,\qquad\rho=B-\Delta,
\]

\[
\operatorname{rank}D_1=2B+(2q+3),\qquad
\dim\ker D_1=B-(2q+3).
\]

At (q=3), these are (B=90,\rho=80,\dim\ker D_1=81).
Thus the proposed improvement fails. More strongly,

\[
\frac{\operatorname{rank}D_1-2B}{\Delta}
=\frac{2(2q+3)}{(q+1)(q+2)}\longrightarrow0.
\]

No positive absolute constant (c) can make
(\operatorname{rank}D_1\ge2B+c\Delta) universal, even for coefficient
dimension three. The same family has

\[
\tau=6B+2(2q+3),\qquad
\frac{\tau-6B}{\Delta}\longrightarrow0,
\]

so replacing the additive (+2) in the four-coefficient theorem by a
fixed positive multiple of the scalar/nc gap is also impossible.
This does not threaten the joint gate budget: the actual curve marks of
this equivariant family are large. The counterexample specifically rules
out a curve-independent proportional improvement.

The formulas and their literature provenance are proved in the linked
Pieri note; no additional numerical inference is used here.

## A separate characteristic-two obstruction with seven directions

There is an elementary exterior-algebra counterexample to the same kernel
conjecture in characteristic two. Let (E=F^7), and set

\[
T_i=e_i\wedge-:\Lambda^3E\to\Lambda^4E,
\qquad X_i=e_i\wedge-:\Lambda^2E\to\Lambda^3E.
\]

The square tester has size and full nc rank (35), by the torus/support
proof in `research_log/pass_001/audit_extensions/chain_improvement.md`, and scalar
rank (\binom63=20). In characteristic two the exterior multiplications
commute, so (T_iX_j=T_jX_i). The stacked (X_i) is injective, since no
nonzero 2-form is annihilated by wedging with every basis vector.
Therefore the map (w\mapsto(X_1w,\ldots,X_7w)) supplies a 21-dimensional
subspace of (\ker D_1), larger than scalar rank 20.

This second example is outside the intended odd-prime instantiation and
outside the four-coefficient class. It is retained to prevent incorrectly
promoting a possible characteristic-zero argument to every field.

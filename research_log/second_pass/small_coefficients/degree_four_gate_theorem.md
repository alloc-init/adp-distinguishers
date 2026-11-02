# Every polynomial curve of degree at most four has a favorable gate

2 November 2026. Status: proved, independently audited by the parent
and the quantitative-interface investigation.
The proof is algebraic and works in every characteristic.

Let $P(t)$ be a polynomial matrix of degree at most four, let
$\mathcal T$ be its coefficient span, and write

\[
b=\psi(\mathcal T),\qquad
\gamma=\operatorname{rank}_{\mathrm{gen}}
\begin{pmatrix}P(t)&Y\\0&P(t)\end{pmatrix},
\quad Y\in\mathcal T.
\]

Then

\[
\boxed{\gamma\ge b+1\quad\text{if }b>0.}
\tag{1}
\]

This holds for arbitrary curve rank and rectangular matrices. The proof
below first gives $\gamma\ge b$; the strictness argument is stated in
Section 5 and proved in strict_passive_rank_and_gate.md. It removes
the entire remaining gate-deficit interval in the earlier mixed-degree
bound. It does not assert $\rho(K_{2;5}\otimes\mathcal T)\ge6b$.

## 1. Two polynomial factorization bounds

For a polynomial matrix $Q(t)$ of degree at most $d$ and generic rank
$v$, take a column-reduced polynomial rank factorization

\[
Q(t)=\sum_{j=1}^v u_j(t)v_j(t),\qquad
\deg u_j+\deg v_j\le d.
\]

Let $a_Q$ be the dimension of the span of the images of all coefficient
matrices of $Q$, and let $c_Q$ be the dimension of their joint row span.
The span of the coefficient columns of the $u_j$ contains those images,
and the span of the coefficient rows of the $v_j$ contains those row
spaces. Hence

\[
\boxed{a_Q+c_Q\le(d+2)v.}
\tag{2}
\]

The same factorization, through rectangular Hankel coefficient spaces,
gives the already established degree bound

\[
\psi(\operatorname{coeffspan}Q)
\le v\left\lfloor\frac{d+2}{2}\right\rfloor.
\tag{3}
\]

Both statements hold in every characteristic. In particular a
degree-two rank-$v$ curve has $a_Q+c_Q\le4v$, and a degree-at-most-three
curve has nc rank at most twice its actual curve rank.

## 2. Normalize an actual generic curve mark

First restrict to a square $b\times b$ coordinate submatrix invertible
over the free field. This cannot increase the gate response or the
polynomial degree. It suffices to prove (1) for this square full-nc-rank
space.

Let $r$ be the generic rank of the restricted curve. Translate the
parameter to make $P(0)$ a generic rank-$r$ point, and make constant
source and target changes so that

\[
P(t)=
\begin{pmatrix}A(t)&B(t)\\C(t)&D(t)\end{pmatrix},
\quad
A(0)=I_r,\quad B(0)=C(0)=D(0)=0.
\]

Put $q=b-r$. Over $F(t)$, $A(t)$ is invertible, and the entire curve has
rank $r$, so

\[
D(t)=C(t)A(t)^{-1}B(t).
\tag{4}
\]

Both $B(t)$ and $C(t)$ are divisible by $t$, hence the first two
coefficients of $D(t)$ vanish. Write

\[
D(t)=t^2\overline D(t),\qquad\deg\overline D\le2.
\]

Let $\mathcal D$ denote the coefficient span of $D$, equivalently of
$\overline D$, and put

\[
v=\operatorname{rank}_{F(t)}D(t),\qquad
a=\dim\sum_{Z\in\mathcal D}\operatorname{im}Z,\qquad
c=q-\dim\bigcap_{Z\in\mathcal D}\ker Z.
\]

By (2),

\[
a+c\le4v.
\tag{5}
\]

The case $D=0$ has $a=c=v=0$ and is included.

## 3. Constant zero columns and rows force full flank nc ranks

Let $K=\bigcap_{Z\in\mathcal D}\ker Z$, of dimension $q-c$, and let
$J=\sum_{Z\in\mathcal D}\operatorname{im}Z$, of dimension $a$.
Define the fixed-restriction flank curves

\[
B_K(t)=B(t)|_K,\qquad
C_J(t)=\pi_{F^q/J}C(t).
\]

The first is an $r\times(q-c)$ matrix; the second is a
$(q-a)\times r$ matrix. Because the original square coefficient space
has full nc rank $b$,

\[
\psi(\operatorname{coeffspan}B_K)=q-c,\qquad
\psi(\operatorname{coeffspan}C_J)=q-a.
\tag{6}
\]

For the first equality, restrict the original coefficient matrices to
their passive columns in $K$. Their lower block is zero identically,
so the restricted space is exactly $B_K$ with zero rows appended.
Deleting the other columns from a full-nc-rank square space leaves full
column nc rank. The second equality is the transpose row-restriction
argument. Thus (6) uses fixed subspaces only.

Divide $B_K(t)$ and $C_J(t)$ by $t$. Their coefficient spans and generic
ranks are unchanged, and their degrees are at most three. Write their
generic ranks as $u$ and $w$. By (3) and (6),

\[
2u\ge q-c,\qquad2w\ge q-a.
\tag{7}
\]

## 4. The middle rank cannot exceed the remaining active dimension

Equation (4) gives

\[
C_J A^{-1}B=0,\qquad CA^{-1}B_K=0.
\]

Therefore $A^{-1}B$ takes values in $\ker C_J$, while $C$ annihilates
the subspace $\operatorname{im}(A^{-1}B_K)$ of that kernel. The map
$D=CA^{-1}B$ consequently factors through

\[
\ker C_J\big/\operatorname{im}(A^{-1}B_K).
\]

This quotient has dimension $r-w-u$. Hence

\[
u+w+v\le r.
\tag{8}
\]

Combining (5), (7), and (8) yields

\[
r\ge q-\frac{a+c}{2}+v
\ge q-v.
\]

Equivalently,

\[
\boxed{b\le2r+v.}
\tag{9}
\]

Finally the exact rank formula at the marked point is

\[
\gamma=2r+\rho(\mathcal D).
\]

Since the actual curve $D(t)$ takes values in $\mathcal D$,
$\rho(\mathcal D)\ge v$. Equation (9) proves (1).

The generic marked point was chosen before normalization. Thus the
displayed gate formula is the actual generic curve-gate response, not
an estimate obtained by replacing the mark by a maximum-rank coefficient.

## 5. Strictness

The separate strict_passive_rank_and_gate.md proves
$b<2r+\psi(\mathcal D_t)$ for every actual spanning curve, by constructing
a spanning curve in a full scalar blowup. Equality $\gamma=b$ in the
preceding proof forces $a+c=4v$ and $\rho(\mathcal D)=v$.
Equality in polynomial conciseness makes $\overline D$ a direct sum of
degree-two rectangular Hankel atoms; its scalar rank excludes the
$2\times2$ atoms. Hence $\psi(\mathcal D)=v=b-2r$, contradicting the
strict passive inequality. Thus $\gamma\ge b+1$ whenever $b>0$.

## 6. Extension to five coefficient directions

The affine replacement theorem in
research_log/second_pass/curve_geometry/coefficient_dimension_bound.md
can retain an upper bound on the actual gate response together with
curve rank and coefficient-span dimension. For a tester of coefficient
dimension at most five it gives a degree-at-most-four replacement with
the same nc rank and no larger gate response, in characteristic zero
or characteristic greater than the original polynomial degree.

Applying the strict theorem to that replacement proves

\[
\boxed{\dim\mathcal T\le5,\quad b>0
\quad\Longrightarrow\quad\gamma\ge\psi(\mathcal T)+1}
\]

under those characteristic/degree hypotheses. For a literal polynomial
curve of degree at most four, the theorem has no characteristic restriction.

The $K_{2;5}$ middle-degree response for five coefficient directions
remains a separate question. In particular this gate theorem alone does
not prove the full leading joint inequality for positive padding ratios.

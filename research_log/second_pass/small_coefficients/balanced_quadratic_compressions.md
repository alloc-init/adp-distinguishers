# A favorable subrange of balanced degree-four compressions

2 November 2026. Proved, with an exact integral 30-by-30 certificate.
This is a restricted five-coefficient result, not a theorem for every
degree-four polynomial matrix.

Suppose a square tester of full nc rank (b) is the coefficient space of

\[
P(t)=A(t)B(t),\quad
A(t)=A_0+tA_1+t^2A_2\in\operatorname{Mat}_{b\times r},\quad
B(t)=B_0+tB_1+t^2B_2\in\operatorname{Mat}_{r\times b}.
\]

Assume (A(t),B(t)) have generic ranks (r), so the actual curve rank is
(r). Let (H_k\in\operatorname{Mat}_3(F)) have entry 1 in positions
(a+b=k), with (0\le a,b\le2), and zero elsewhere. Then

\[
P_k=L(H_k\otimes I_r)R,
\quad L=[A_0\ A_1\ A_2],
\quad R=[B_0;B_1;B_2].
\]

Full nc rank (b) forces (L) to have row rank (b) and (R) to have
column rank (b). In particular (b\le3r). Put (\eta=3r-b).

The matched exterior matrix

\[
Q=\sum_{k=0}^4(e_k\wedge-)\otimes H_k
:\Lambda^2F^5\otimes F^3\to\Lambda^3F^5\otimes F^3
\]

has integer determinant 1. `hankel3_certificate.py` builds this matrix
using the standard ordered exterior bases and checks its determinant
with exact fraction-free elimination. Thus (Q) is invertible over
every field. Its tensor product with (I_r) has rank (30r).

The matched (K_{2;5}\) response of the compressed coefficients is
((I_{10}\otimes L)(Q\otimes I_r)(I_{10}\otimes R)), up to a fixed
permutation of tensor factors. Each side loses at most (10\eta) in
rank. Therefore

\[
\boxed{\tau\ge30r-20\eta=20b-30r.}
\]

Consequently 

\[
b\ge\frac{15}{7}r\quad\Longrightarrow\quad\tau\ge6b,
\]

and the surplus is at least $14b-30r$.

There is a stronger gate bound for this class:

\[
\boxed{\gamma\ge\max\{2r,2b-2r\}=b+|b-2r|.}
\]

Here is the proof, retaining the actual curve mark. Translate the
polynomial parameter so that $P(0)$ has rank $r$. The balanced quadratic
factorization persists. The ambient mark $M_0=H_0\otimes I_r$ has rank
$r$, and $P(0)=LM_0R$ has the same rank. Thus $L$ is injective on
$\operatorname{im}M_0$, and $M_0R$ has image
$\operatorname{im}M_0$. Because $R$ is injective,
$R\ker P(0)$ is a subspace of $\ker M_0$ of dimension $b-r$,
and therefore of codimension $\eta$.

Also $L$ induces a surjection

\[
\overline L:\operatorname{coker}M_0\longrightarrow
\operatorname{coker}P(0)
\]

whose kernel has dimension $\eta$. The ambient masks induced from
$\ker M_0$ to $\operatorname{coker}M_0$ form

\[
\begin{pmatrix}x_2&x_3\\x_3&x_4\end{pmatrix}\otimes I_r,
\]

which has generic rank $2r$. Restriction and quotient each lose at most
$\eta$, so the compressed passive masks have rank at least
$2r-2\eta$. The exact formula
$\gamma=2r+\rho(D_{\mathrm{passive}})$ gives
$\gamma\ge4r-2\eta=2b-2r$. Combining with $\gamma\ge2r$
proves the bound. This loses only $2\eta$, rather than the $4\eta$
obtained by compressing the full gate without retaining its marked pivot.

There is consequently no gate deficit in this balanced class. The
leading joint budget satisfies

\[
4\gamma+c\tau-(4+6c)b
\ge4|b-2r|+c(14b-30r).
\]

For $b\ge15r/7$, both terms are nonnegative for every $c\ge0$,
including the endpoint. For smaller $b$, the padding estimate may be
below $6b$, so the argument does not exclude a $K_{2;5}$ deficit there.
At $b=2r$, the displayed gate margin is zero and the padding estimate
is insufficient, isolating a remaining boundary case.

The balanced factorization is an actual hypothesis. A general polynomial
matrix of degree four may have rank-one factor summands with degree
splits (0+4,1+3,2+2,3+1,4+0). The argument here covers the (2+2)
factorization class and must not be silently applied to every
five-coefficient tester. No claim of literature priority is made.

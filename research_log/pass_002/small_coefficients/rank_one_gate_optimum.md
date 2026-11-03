# Exact gate response and sharp bounds for rank-one curves

2 November 2026. The exact rank-one gate formula is already present in
the supplied context. The optimization by coefficient dimension and
polynomial degree below makes its scope and sharpness explicit.
All statements hold in every characteristic over algebraic generic ranks.

Let $P(t)$ be a nonzero polynomial or rational matrix curve of generic
rank one, spanning a coefficient space $\mathcal T$ of dimension $m$.
Write

\[
P(t)=u(t)v(t)^{\mathsf T},
\]

and let $a,c$ be the dimensions spanned by its column-factor values and
row-factor values, respectively. Remove common zero directions.

Then

\[
\boxed{\rho(\mathcal T)=\psi(\mathcal T)=\min(a,c)=b,\qquad
\gamma=b+1.}
\tag{1}
\]

Indeed, at a generic list of $b$ parameter values, both lists of vectors
$u(t_i)$ and $v(t_i)$ are linearly independent. Their rank-one matrices
have a sum of rank $b$. The fixed effective rectangle gives the matching
upper bound on scalar and nc rank.

At any regular nonzero marked point, the passive mask curve is again
rank one, with effective dimensions $a-1,c-1$: project $u(t)$ modulo the
marked image line and restrict $v(t)$ to the marked kernel. Its scalar
rank is $b-1$ by the same argument. The exact triangular formula gives
$\gamma=2+(b-1)$, including the case $b=1$ when the residual is zero.

## Fixed coefficient dimension

The coefficient dimension $m$ equals the dimension of the scalar
function space spanned by all products $u_i(t)v_j(t)$: this is simply
equality of the row and column ranks of the flattened coefficient table.

At a regular point, choose bases of the $a$- and $c$-dimensional factor
function spaces with distinct orders of vanishing
$\alpha_1<\cdots<\alpha_a$ and $\beta_1<\cdots<\beta_c$.
Each distinct sum $\alpha_i+\beta_j$ is the leading order of a product,
and functions with distinct leading orders are linearly independent.
The sumset has at least $a+c-1$ elements; for example the increasing
chain through

\[
\alpha_1+\beta_1,\ldots,\alpha_a+\beta_1,
\alpha_a+\beta_2,\ldots,\alpha_a+\beta_c
\]

already has that length. Therefore

\[
m\ge a+c-1\ge2b-1.
\]

Equation (1) proves the sharp optimum

\[
\boxed{\min_{\text{rank-one curves, coeffdim }m}
\frac{\gamma}{\psi}
=1+\frac1{\lfloor(m+1)/2\rfloor}.}
\tag{2}
\]

For attainment, take the rectangular Hankel curve

\[
(1,t,\ldots,t^{a-1})^{\mathsf T}
(1,t,\ldots,t^{c-1}),
\quad
a=\lfloor(m+1)/2\rfloor,\quad c=\lceil(m+1)/2\rceil.
\]

Its coefficient space has dimension $a+c-1=m$, and its scalar and nc
ranks are $a$. The argument uses orders of vanishing, not derivatives,
so it has no characteristic restriction.

## Fixed polynomial degree

If the polynomial degree is at most $D$, the degree-controlled rank-one
factorization has $\deg u+\deg v\le D$. Thus $a+c\le D+2$ and

\[
\boxed{\min_{\text{rank-one curves, degree }\le D}
\frac{\gamma}{\psi}
=1+\frac1{\lfloor(D+2)/2\rfloor}.}
\tag{3}
\]

The balanced rectangular Hankel curve with $a+c=D+2$ attains this value.
For degree $D=2d$, the square Hankel example has

\[
b=d+1,\qquad\gamma=d+2,\qquad\gamma/b=(d+2)/(d+1).
\]

Consequently these rank-one Hankel examples do not attain the new
general-degree gate lower bound except in the trivial degree-zero/one
cases. At degree two their best ratio is $3/2$, whereas the general sharp
ratio $4/3$ is attained by the three-dimensional alternating space with
an actual rank-two curve. At higher degrees the rank-one optimum stays
strictly above one, whereas the general bound is at most one.

The spanning-curve hypothesis is essential to the shared generic
evaluation argument. The statements are not conclusions about arbitrary
unrelated marked rank-one matrices in a larger coefficient space.

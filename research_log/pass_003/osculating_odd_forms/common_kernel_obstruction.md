# A common kernel for higher osculating exterior-form restrictions

2 November 2026. Proved; the characteristic-zero argument was independently
audited by the quantitative-interface investigation. The integral
normalization below extends the obstruction to every characteristic
when the curve is defined using Hasse derivatives.

Let $q\ge5$, $a\ge2$, $n=2a+q$, and $V=F^n$. Put

\[
v(t)=\sum_{i=0}^{n-1}t^i e_i,\qquad
v^{[j]}(t)=\sum_{i=j}^{n-1}\binom ij t^{i-j}e_i,
\qquad
\phi(t)=v^{[0]}(t)\wedge\cdots\wedge v^{[q-1]}(t).
\]

Here $v^{[j]}$ is the $j$-th Hasse derivative, so the definition is
integral and works in every characteristic. In characteristic zero,
the coefficient space is the $SL_2$ Cartan component
$\operatorname{Sym}^{q(n-q)}F^2\subset\Lambda^qV$.
The curve degree is $q(n-q)$.

Consider its restricted wedge-multiplication space

\[
\mathcal T_{\rm osc}\subset
\operatorname{Hom}(\Lambda^aV,\Lambda^{a+q}V).
\]

Then

\[
\boxed{\bigcap_{T\in\mathcal T_{\rm osc}}\ker T\ne0.}
\tag{1}
\]

In particular, its nc rank is strictly smaller than the common source
and target dimension $\binom na$. Thus full nc rank cannot be
assumed for this coefficient restriction.

## 1. A symmetric clustering polynomial

Put $N=a+q$ and $g=q-1$. Partition the $N$ variable positions into
$g$ groups, each of size at most $\lfloor a/2\rfloor+1$.
This is possible because

\[
a+q\le(q-1)(\lfloor a/2\rfloor+1)
\qquad(q\ge5,\ a\ge2).
\]

For $a=2h$, the difference between right and left is
$h(q-3)-1\ge0$; for $a=2h+1$, it is
$h(q-3)-2\ge0$.

For a group $G$, write
$\Delta_G=\prod_{i<j,\ i,j\in G}(x_j-x_i)$.
Let

\[
S(x_1,\ldots,x_N)
=\sum_{\sigma\in\mathfrak S_N}
\sigma\!\left(\prod_G\Delta_G^2\right).
\]

This is a nonzero symmetric polynomial over $\mathbb Z$:
at any tuple of pairwise distinct real numbers, every summand is
strictly positive. Its degree in each individual variable is at most
$2\lfloor a/2\rfloor\le a$.

Whenever any $q$ variables coincide, every summand vanishes.
Indeed, $q$ equal variables occupy only $q-1$ groups, so two occur
in the same group and kill a squared Vandermonde factor.

Divide $S$ by the positive greatest common divisor of its coefficients,
obtaining a primitive integer polynomial $S_0$.
It remains symmetric, has the same degree bound, and vanishes
identically on every $q$-fold diagonal.
Its reduction is nonzero over every field: no prime divides all its
coefficients.

## 2. Convert it to a nonzero exterior tensor

Let

\[
\Psi(x_1,\ldots,x_N)=\Delta_N(x_1,\ldots,x_N)\,S_0(x_1,\ldots,x_N).
\]

This is a nonzero alternating polynomial over every field, of degree
at most

\[
(N-1)+a=2a+q-1=n-1
\]

in each variable. Over $\mathbb Z$ it expands uniquely in the
alternant basis

\[
\det(x_i^{d_j})_{1\le i,j\le N},
\qquad0\le d_1<\cdots<d_N\le n-1.
\]

These alternants remain linearly independent in every characteristic,
since their monomial supports are distinct permutation orbits.
The nonzero polynomial therefore defines a nonzero integral exterior
tensor, and after choosing a volume form it corresponds to
$0\ne\eta\in\Lambda^aV$ through

\[
\Psi(x_1,\ldots,x_N)
=\operatorname{vol}\bigl(
\eta\wedge v(x_1)\wedge\cdots\wedge v(x_N)\bigr).
\]

The tensor stays nonzero after reduction: $\Delta_N$ and $S_0$ are
nonzero over every field, and their polynomial ring is an integral
domain.

## 3. The osculating contraction vanishes

Substitute $x_i=t+\epsilon_i$ for $1\le i\le q$, leaving the other
$a$ variables $z_1,\ldots,z_a$ free.
The Vandermonde factor contains $\Delta_q(\epsilon)$, of total
$\epsilon$-degree $q(q-1)/2$. Every term of exactly that total degree
is multiplied by

\[
S_0(t,\ldots,t,z_1,\ldots,z_a)=0.
\]

In particular, the coefficient of
$\epsilon_1^0\epsilon_2^1\cdots\epsilon_q^{q-1}$ vanishes.
By the Hasse expansion of $v(t+\epsilon)$, that coefficient is

\[
\operatorname{vol}\bigl(
\eta\wedge v^{[0]}(t)\wedge\cdots\wedge v^{[q-1]}(t)
\wedge v(z_1)\wedge\cdots\wedge v(z_a)\bigr).
\]

The coefficients of $v(z)$ span $V$, so this polynomial identity in
the independent $z_i$ implies $\phi(t)\wedge\eta=0$ identically.
Taking coefficients in $t$ proves (1).

No factorial division, semisimplicity, or characteristic-zero rank
specialization is used in this integral version.

## Scope of the obstruction

The capacity inequality fails for $q=3$, so this construction does
not obstruct the surviving cubic osculating family.
It also does not estimate the relative size of the common kernel,
or rule out quotienting it and retaining nc rank close to the full
ambient dimension asymptotically. It specifically disproves full
ambient nc rank for every $q\ge5,a\ge2$.

Small modular checks agree: for $q=5$, the central maps at $n=9$
and $n=11$ have common-kernel dimensions $3$ and $15$, respectively,
at prime 65521. At $n=9$ there is also an elementary representation
certificate:
$\Lambda^2\operatorname{Sym}^8=L_{14}\oplus L_{10}\oplus L_6\oplus L_2$,
while the coefficient module is $L_{20}$. The $L_2$ summand cannot
map to any target summand by the Clebsch--Gordan triangle condition.

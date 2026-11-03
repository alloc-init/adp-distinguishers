# Odd exterior-form family: independent curve, gate, and field audit

2 November 2026. Independent audit of the parent's new construction.
The curve and rank arguments below are complete. The padding argument
also passes the structural checks recorded here. All ranks are algebraic
generic ranks; all stated linear-algebra arguments work in every
characteristic.

Let $q$ be a fixed odd positive integer, $a\ge5q$, and $n=2a+q$.
For $V=F^n$, consider

\[
\mathcal T:\Lambda^qV\longrightarrow
\operatorname{Hom}(\Lambda^aV,\Lambda^{a+q}V),
\qquad \phi\longmapsto(\eta\mapsto\phi\wedge\eta).
\]

The source and target have equal dimension
$B=\binom{n}{a}=\binom{n}{a+q}$.

## 1. Full nc rank and an explicit actual spanning curve

Every exterior power of the natural $GL(V)$ module is irreducible in
every characteristic. An elementary proof uses the diagonal torus:
its exterior basis vectors have distinct one-dimensional weight spaces,
and permutation matrices act transitively on those basis vectors.
The matrix space above is nonzero and equivariant. The canonical
largest maximally shrunk subspace would be invariant; irreducibility
of source and target excludes positive deficiency. Hence

\[
\psi(\mathcal T)=B.
\]

For $j=0,\ldots,q-1$, define

\[
w_j(t)=\sum_{i=0}^{n-1}t^{i n^j}e_i,\qquad
\phi(t)=w_0(t)\wedge\cdots\wedge w_{q-1}(t).
\]

The base-$n$ exponent $\sum_j i_jn^j$ identifies the ordered tuple
$(i_0,\ldots,i_{q-1})$ uniquely. For tuples of distinct indices its
coefficient in $\phi(t)$ is a signed exterior basis vector; there is
no cancellation with another ordered tuple at that exponent.
Thus the coefficients span all of $\Lambda^qV$.
The polynomial degree is at most $n^q-1$.

The first $q$ coordinate columns of the $w_j$ form a Vandermonde
matrix in the distinct monomials $t^{n^j}$, so $\phi(t)$ is generically
nonzero and decomposable. Wedge multiplication by a nonzero
decomposable $q$-form has rank

\[
r=\binom{n-q}{a}=\binom{2a}{a}.
\]

In particular,

\[
\frac rB=\prod_{i=1}^q\frac{a+i}{2a+i}\longrightarrow2^{-q}.
\tag{1}
\]

The coefficient argument and the Vandermonde nonvanishing hold as
polynomial identities in every characteristic. Over a finite field
the ranks here refer to generic algebraic parameters, not an assertion
that every rational specialization has the generic rank.

## 2. Scalar rank and the stronger actual-gate bound

For odd $q$, every $\phi\in\Lambda^qV$ satisfies $\phi^2=0$.
In odd characteristic this is graded anticommutativity. In
characteristic two, each exterior monomial has square zero and the
mixed terms cancel in pairs. Therefore

\[
\Lambda^{a-q}V\xrightarrow{\ \phi\wedge\ }\Lambda^aV
\xrightarrow{\ \phi\wedge\ }\Lambda^{a+q}V
\]

is a complex. The first family has full possible nc rank
$A=\binom{n}{a-q}$, by the same irreducibility argument.
The strict scalar/nc inequality gives its generic scalar rank at least
$\lfloor A/2\rfloor+1$. If $\rho$ is the scalar rank of $\mathcal T$,
the complex identity implies

\[
\rho\le B-\lfloor A/2\rfloor-1.
\tag{2}
\]

For any actual rank-$r$ mark $P$ in any linear matrix space,
the triangular gate satisfies the useful bound

\[
\gamma\le\rho+r.
\tag{3}
\]

Indeed, after putting $P$ in rank normal form, let $D_Y$ be the
coefficient mask from its kernel to cokernel. The gate rank is
$2r+\rho(D)$. A minor of $P+\epsilon Y$ using the $r$ pivot positions
and a maximum minor of $D_Y$ has a nonzero leading coefficient.
Thus $\rho\ge r+\rho(D)$, which proves (3) without a characteristic
assumption.

Combining (1)--(3),

\[
B-\gamma\ge\lfloor A/2\rfloor+1-r,\qquad
\liminf_{a\to\infty}\frac{B-\gamma}{B}
\ge\frac12-2^{-q}.
\tag{4}
\]

The bound $\gamma\le\rho+r$ improves the preliminary
$\rho+2r$ estimate by one copy of the actual curve rank.

## 3. Structural audit of the padding bound

Choose five generic independent forms $\phi_1,\ldots,\phi_5$.
Their wedge actions give $\Lambda V$ the structure of a graded module
over the five-generator exterior algebra $E=\Lambda F^5$.
For $j=3,4,5$, let $h_j$ be the rank of multiplication by
$\phi_1\cdots\phi_5$ from exterior degree $a-jq$ to
$a+(5-j)q$.

Choose homogeneous lifts of bases of these three product images.
They generate an injective map from the direct sum of $h_j$ free
$E$ modules shifted to degrees $a-jq$. To see injectivity, its socle
is the span of the top exterior monomials in the free summands.
Those images are independent within each grade by construction and
across grades because the grades differ. Every nonzero submodule of
a finite free exterior-algebra module meets this socle: apply a
maximal nonzero power of the nilpotent radical. Thus a nonzero kernel
would contradict socle injectivity.

At the relevant middle padding map, a free summand starting at
$a-jq$ contributes a map

\[
\Lambda^2F^5\otimes\Lambda^jF^5
\longrightarrow
\Lambda^3F^5\otimes\Lambda^{j+1}F^5.
\]

The dimension differences give kernel dimensions at least
$50,40,10$ for $j=3,4,5$, respectively.
No exact Lefschetz rank theorem or division by a small integer is
needed. Consequently

\[
\tau\le10B-50h_3-40h_4-10h_5.
\tag{5}
\]

For each product, choose finite matrix blowups attaining the full
possible nc rank at its five independent stages, and put the five
substitutions on separate tensor factors. Ordinary Sylvester
inequalities give a product-rank lower bound equal to the sum of
the five stage nc ranks minus the four intermediate dimensions.
Iterating the scalar/nc factor-two inequality over the five
independent variable groups bounds that blowup product rank above
by $32h_j$ times its normalized blowup size. Thus

\[
h_j\ge\frac1{32}
\left(\sum_{\text{five stages}}\psi
-\sum_{\text{four intermediate spaces}}\dim\right).
\tag{6}
\]

For fixed $q$ and $a\to\infty$, each dimension in (6) is
$B+o(B)$, so $h_j\ge B/32+o(B)$.
Equation (5) yields

\[
\tau\le\frac{55}{8}B+o(B).
\tag{7}
\]

Every step uses exterior identities, nc rank, finite blowups, and
ordinary finite-dimensional module algebra. The field audit finds
no characteristic-zero requirement.

## 4. Consequence of the audited bounds

For a fixed padding ratio $c\ge0$, the leading joint response is
$4\gamma+c\tau-(4+6c)B$. Equations (4) and (7) show that it is
strictly negative asymptotically whenever

\[
c<
\frac{4(1/2-2^{-q})}{7/8}
=\frac{16}{7}-\frac{2^{5-q}}7.
\]

Already $q=3$ gives the lower threshold $12/7$, and $q=5$ gives
$15/7$. The thresholds tend to $16/7$ as odd $q$ increases.
This calculation uses an upper bound on the actual padding response,
so it is a certified adverse-response implication rather than a
rank-sampling extrapolation. It does not show $\tau\le6B$ or a
uniformly negative tester for every padding ratio.

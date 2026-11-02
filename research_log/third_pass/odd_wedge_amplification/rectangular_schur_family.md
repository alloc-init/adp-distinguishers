# Rectangular Schur sectors: a smaller coefficient space with the same amplifier bounds

2 November 2026. The complete construction has now passed independent
line-by-line review in the fourth pass, including field scope, stage
ratios, pure-power rank, and the interpolation curve. See
`../../fourth_pass/rectangular_sectors/independent_audit.md`.
Finite diagonal-witness bounds at matrix size at most 2^64 are recorded
there; they do not improve the supplied padding ratio.

Let $Q$ be odd, $a\ge1$, $n=2a+1$, and $\dim V=n$.
The coefficient space is $\operatorname{Sym}^Q V$ and the central
tester is the horizontal-strip Pieri space

\[
\mathcal R:
\operatorname{Sym}^Q V\longrightarrow
\operatorname{Hom}(S_{(Q^a)}V,S_{(Q^{a+1})}V).
\]

Both source and target have dimension
$B=\dim S_{(Q^a)}V$.
The construction below proves full nc rank, computes the actual
rank at pure powers, and realizes the neighboring stages as
multiplication inside one graded exterior algebra.

Work in characteristic zero, or in characteristic $\ell>nQ$.
The explicit finite-field curve below additionally requires
$\ell$ larger than its final polynomial degree.
These are sufficient conditions, not claims of optimal field bounds.

## 1. Realize the family as an invariant sector of an exterior algebra

Take $W=F^Q$ and consider
$\mathcal A=\Lambda(V\otimes W)$.
Exterior Cauchy decomposition gives

\[
\Lambda(V\otimes W)
=\bigoplus_{\lambda\subseteq Q^n}
S_\lambda V\otimes S_{\lambda'}W.
\]

Under $\ell>nQ$, every polynomial representation degree occurring
here is less than $\ell$, so the ordinary semisimple decomposition
is valid. Its $SL(W)$-invariant subalgebra is

\[
\mathcal A^{SL(W)}
=\bigoplus_{k=0}^{n}
S_{(Q^k)}V\otimes(\det W)^k.
\tag{1}
\]

Indeed, an irreducible polynomial $GL(W)$ module is trivial on
$SL(W)$ exactly when it is a determinant power.

The degree-$Q$ piece in (1) is
$\operatorname{Sym}^Q V\otimes\det W$.
For a basis $w_1,\ldots,w_Q$ of $W$, its pure-power element is

\[
\alpha(v)=
(v\otimes w_1)\wedge\cdots\wedge(v\otimes w_Q).
\tag{2}
\]

Multiplication by this coefficient space takes the $k$-th summand
of (1) into the $(k+1)$-st summand. The map is nonzero for
$0\le k<n$: multiply the exterior basis vector filling the first
$k$ complete rows of $V\otimes W$ by $\alpha(v_{k+1})$.
The result fills the first $k+1$ rows and is nonzero.
Thus the coefficient map is the nonzero horizontal-$Q$-strip
Pieri map.

Because $Q$ is odd, these coefficient operators anticommute and
square to zero. Consequently any $s$ generic coefficients act as
the generators of an exterior algebra $\Lambda F^s$ on (1).
This is the algebraic structure needed by the almost-free-module
and canonical-padding arguments; no unrelated dimension count
is substituted for actual multiplication.

## 2. Full nc rank at every neighboring stage

Every source and target $S_{(Q^k)}V$ in the stated field range is
irreducible. The stage coefficient space is nonzero and equivariant.
The invariant maximally shrunk-subspace argument therefore gives

\[
\psi\!\left(
\operatorname{Sym}^Q V:
S_{(Q^k)}V\to S_{(Q^{k+1})}V
\right)
=\min\{\dim S_{(Q^k)}V,\dim S_{(Q^{k+1})}V\}.
\tag{3}
\]

Rectangle complement in $Q^n$ identifies the central pair as
dual representations up to determinant twist, so their dimensions
are equal and $\psi(\mathcal R)=B$.

After amplifying by $K_{p;m}$, where $m=2p+1$ and
$d=\binom mp$, the source and target are irreducible under
$GL(F^m)\times GL(V)$ and have common dimension $N=dB$.
The amplified tester likewise has full nc rank $N$.

## 3. Exact rank at a pure-power mark

Split $V=Fv\oplus V'$.
In the exterior algebra,

\[
\Lambda(V\otimes W)
=\Lambda(Fv\otimes W)\otimes\Lambda(V'\otimes W).
\]

Multiplication by $\alpha(v)$ kills every component having positive
exterior occupancy in $Fv\otimes W$, and is injective on occupancy
zero. Within the $SL(W)$-invariant source in (1), the surviving
space is exactly $S_{(Q^a)}V'$.
Hence the marked rank is

\[
r_0=\dim S_{(Q^a)}F^{n-1},\qquad
\frac{r_0}{B}=
\prod_{j=1}^{Q}\frac{a+j}{2a+j}.
\tag{4}
\]

The ratio follows by telescoping the hook-content factors in each
of the $Q$ columns. It tends to $2^{-Q}$ as $a\to\infty$.

For the amplified tester, a pure coefficient
$f\otimes v^Q$ has rank ratio

\[
R=\frac{p+1}{m}
\prod_{j=1}^{Q}\frac{a+j}{2a+j}.
\tag{5}
\]

## 4. Neighbor dimensions and finite error

Write $D_k=\dim S_{(Q^k)}V$.
Hook-content cancellation gives

\[
\frac{D_{a-j}}{D_a}
=\prod_{h=0}^{Q-1}\prod_{i=0}^{j-1}
\frac{a+h-i}{a+h+i+2}
\ge1-\frac{Qj(j+1)}a.
\tag{6}
\]

The dimensions are symmetric under $k\mapsto n-k$ and have their
aligned maximum at $k=a,a+1$.
For a product of $s$ independent coefficient forms, assume $a\ge s$.
Its exact Sylvester numerator is
$D_{a-j}+D_{a-(s-j-1)}-B$, interpreting $D_{a+1}=B$.
Thus the weighted-error proof applies with

\[
A=Q/a.
\]

In particular, let $\delta_p=\binom mp/2^m$ and let $\theta_p$ be
the characteristic-zero canonical padding ratio established in
amplification_derivation.md. For $s=5m$ and $a\ge5m$,

\[
\frac{\rho}{N}\le
1-\delta_p+\frac Qa\,\delta_p\frac{(m+1)^2}{2},
\]

\[
\frac{\gamma}{N}\le
1-\delta_p+\frac Qa\,\delta_p\frac{(m+1)^2}{2}+R,
\tag{7}
\]

and

\[
\frac{\tau}{N}\le\theta_p+
\frac Qa\left[
\frac{s^2-1}{2}(10-\theta_p)+5(s+1)
\right].
\tag{8}
\]

Canonical free-block matrices are integral, so their ranks cannot
increase after characteristic specialization. Thus the padding upper
bound uses the characteristic-zero canonical calculation without
requiring a modular Kostant theorem.
The field restriction here is needed for the rectangular-sector
representation and full-nc statements, not for that rank
specialization.

## 5. An explicit pure-power spanning curve over a sufficiently large field

Put

\[
M=\dim\operatorname{Sym}^Q V=\binom{n+Q-1}{Q}.
\]

For every weak composition
$\alpha=(\alpha_1,\ldots,\alpha_n)$ of $Q$, set
$v_\alpha=\sum_i\alpha_i e_i$.
The $M$ pure powers $v_\alpha^Q$ form a basis of
$\operatorname{Sym}^Q V$ whenever $\ell>Q$.

To verify this, identify homogeneous degree-$Q$ polynomials on $V$
with polynomials of degree at most $Q$ in the first $n-1$
coordinates by restricting to $\sum_i x_i=Q$.
This is an isomorphism because $Q$ is invertible.
The resulting integer lower-set grid
$\beta\in\mathbb N^{n-1}$, $|\beta|\le Q$, is unisolvent:
the multivariate falling-factorial basis has triangular evaluation
matrix with nonzero diagonal $\prod_i\beta_i!$.
Duality proves the claimed independence of the pure powers.

Enumerate these vectors and assign the distinct interpolation nodes
$t_\alpha=0,\ldots,M-1$. If $\ell>M-1$, coordinatewise Lagrange
interpolation gives a polynomial vector $v(t)$ of degree at most
$M-1$ with $v(t_\alpha)=v_\alpha$.
Then $v(t)^Q$ spans the entire coefficient space and has degree at
most

\[
D_0=Q(M-1).
\tag{9}
\]

It is generically nonzero, so its actual tester rank is exactly
the rank in (4).

For the amplified coefficient space, multiply its $i$-th independent
base-coordinate copy by $t^{i(D_0+1)}$, for $0\le i<m$.
The disjoint exponent intervals preserve full coefficient spanning.
The amplified polynomial curve has degree at most

\[
\boxed{D=m\bigl(Q(M-1)+1\bigr)-1.}
\tag{10}
\]

Its actual rank ratio is (5).
The sufficient finite-field assumptions
$\ell>nQ$ and $\ell>D$ ensure all representation and interpolation
steps above are valid.

For fixed $Q$ and large $a$, (10) is asymptotic to
$m n^Q/(Q-1)!$. It improves the all-vector tensor curve degree by
approximately the factor $(Q-1)!$, while retaining the same leading
finite error $Q/a$ and the same limiting marked-rank fraction.
No claim of optimal curve degree is made.

## Checkpoint scope

This is an independently reviewed construction. The fourth pass tested
finite diagonal-witness bounds under the practical size cap near $2^{64}$;
those bounds remain too weak to improve the supplied padding ratio.
See `../../fourth_pass/rectangular_sectors/diagonal_product_witness.md`.
No exclusion of the actual generic scalar or padding ranks follows.
The previous degree-admissible amplifier certificates have enormous
ambient dimensions; degree feasibility must not be confused with
practical matrix-size feasibility.

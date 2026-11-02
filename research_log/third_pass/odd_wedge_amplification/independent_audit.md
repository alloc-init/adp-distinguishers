# Independent audit of odd-form amplification

2 November 2026. The construction, character identification, limiting
passage, and upper-bound transfer to arbitrary characteristic pass audit.
The statements concern algebraic generic ranks. They distinguish a
family with unbounded required padding ratio from a single tester that
is adverse for every ratio.

Write $m=2p+1$, $d=\binom mp$, let $q$ be odd, and put
$n=2a+q$, $B=\binom na$. The amplified tester is

\[
\mathcal T:
W\otimes\Lambda^qV\longrightarrow
\operatorname{Hom}(\Lambda^pW\otimes\Lambda^aV,
 \Lambda^{p+1}W\otimes\Lambda^{a+q}V),
\]

where $\dim W=m$, $\dim V=n$, and both source and target have
dimension $N=dB$.

## 1. Nc rank and an actual coefficient-spanning curve

Source and target are irreducible under $GL(W)\times GL(V)$ in
every characteristic. This follows directly from their distinct
one-dimensional torus weights and transitive permutation action on
the tensor exterior bases. The invariant maximally shrunk-subspace
argument therefore gives $\psi(\mathcal T)=N$.

Take the explicit decomposable spanning curve $\phi(t)$ from
../odd_form_curve_and_field_audit.md, of degree at most $n^q-1$,
and set

\[
f(t)=(1,t^{n^q},\ldots,t^{(m-1)n^q}),\qquad
P(t)=K_{p;m}(f(t))\otimes(\phi(t)\wedge-).
\]

The coefficient exponent intervals are disjoint, so the curve spans
the full tensor coefficient space. Its degree is at most $mn^q-1$,
and its actual rank is

\[
R=\binom{m-1}{p}\binom{2a}{a},\qquad
\frac RN=\frac{p+1}{m}
\prod_{i=1}^{q}\frac{a+i}{2a+i}
\longrightarrow\frac{p+1}{m}2^{-q}.
\tag{1}
\]

The curve construction works over every characteristic as a formal
polynomial curve. If rational-point spanning over a fixed finite field
is required, the sufficient bound $mn^q-1<|F|$ should be checked
separately; coefficient spanning and algebraic generic rank do not
themselves assert rational-point spanning.

## 2. Almost-free exterior modules, with a finite error bound

Let $s$ independent generic odd forms act on $\Lambda V$, and put
$E_s=\Lambda F^s$. For each $j=0,\ldots,s$, let $h_j$ be the rank
of their ordered product from degree $a-jq$ to $a+(s-j)q$.
Assume $a\ge sq$.

For that product, let

\[
D_{j,i}=\binom n{a+(i-j)q}\quad(0\le i\le s),\qquad
F_j=\sum_{i=0}^{s-1}\min(D_{j,i},D_{j,i+1})
-\sum_{i=1}^{s-1}D_{j,i}.
\]

The independent-variable blowup/Sylvester argument gives
$h_j\ge F_j/2^s$. Define

\[
\epsilon_s=\max\left(0,\max_{0\le j\le s}(1-F_j/B)\right).
\]

For fixed $s,q$, every $D_{j,i}/B\to1$, so
$\epsilon_s\to0$ as $a\to\infty$; expansion of the finite binomial
ratios gives $O_{s,q}(a^{-1})$.
In particular,

\[
h_j\ge(1-\epsilon_s)B/2^s.
\tag{2}
\]

Choose lifts of bases of all product images. Their shifted free
$E_s$ modules inject simultaneously into $\Lambda V$: the socle maps
injectively within each degree by construction, and distinct starting
degrees have distinct socle degrees. Every nonzero submodule of a
finite free exterior module meets its socle. This proves injection
without assuming a splitting or freeness theorem.

Write $w_j=\binom sj$. The injected submodule has dimension
$\sum_jw_jh_j\le B$ in exterior degree $a$.
For any fixed operator on that degree, let $\kappa_j$ denote its
rank on one shifted free summand, and let its domain auxiliary
dimension be $L$, so $0\le\kappa_j\le Lw_j$.
The operator's true rank $T$ satisfies

\[
\sum_jh_j\kappa_j\le T
\le LB-\sum_j(Lw_j-\kappa_j)h_j.
\]

Using (2), and putting $K=\sum_j\kappa_j$, gives

\[
(1-\epsilon_s)\frac{BK}{2^s}
\le T\le\frac{BK}{2^s}+L\epsilon_s B.
\tag{3}
\]

Thus the canonical average is the actual limiting response, with an
explicit finite error. For padding, $s=5m$, $L=10d$, and normalized
error in $\tau/N$ is at most $10\epsilon_{5m}$.

## 3. Scalar-rank and gate upper bounds

Use $s=m$ generic odd forms. On a free summand the scalar tester is

\[
\Lambda^pW\otimes\Lambda^jF^m
\longrightarrow
\Lambda^{p+1}W\otimes\Lambda^{j+1}F^m.
\]

For $j\ge p+1$, its kernel has dimension at least
$d[\binom mj-\binom m{j+1}]$.
Summing these dimension differences gives $d^2$.
No exact Lefschetz theorem is needed for this upper bound.
Hence, with $\delta_p=d/2^m$,

\[
\frac{\rho(\mathcal T)}N
\le1-(1-\epsilon_m)\delta_p.
\]

The general inequality $\gamma\le\rho+R$ yields

\[
1-\frac\gamma N
\ge(1-\epsilon_m)\delta_p-\frac RN.
\tag{4}
\]

Since $\delta_p\sim(\pi p)^{-1/2}$, taking $q$ sufficiently large
relative to $p$ makes the actual curve contribution negligible.

## 4. The GL6 cohomology identification

For padding, label the $5m$ generic odd forms by $(e,i)$.
On the canonical free exterior module the differential is

\[
D=\sum_{e=1}^{5}\sum_{i=1}^{m}
e_e\wedge-\ \otimes f_i\wedge-\ \otimes x_{ei}\wedge-.
\]

Three odd factors make the different summands anticommute, so
$D^2=0$. The relevant complex has terms
$C^j=\Lambda^jF^5\otimes\Lambda^{p+j-2}F^m\otimes E_{5m}$.
Its middle rank is

\[
10d\,2^{5m}
-5\binom m{p-1}2^{5m}
+\binom m{p-2}2^{5m}
-H_0+H_1-H_2.
\tag{5}
\]

The homology correction cannot be discarded merely from $D^2=0$.

Hodge duality in the $F^m$ exterior factor, followed by particle-hole
duality in all six copies of $F^m$, converts the differential to
particle transfer from each of five rows into row zero.
It is the Chevalley--Eilenberg cochain differential for the positive
abelian nilradical $\langle E_{0i}:1\le i\le5\rangle$ of the
$GL_6$ parabolic with block sizes $(1,5)$, acting on
$\Lambda(F^6\otimes F^m)$.
At cochain degree $j$, row-zero occupancy is $p+j-2$; subtracting
the cochain degree leaves fixed $GL_1$ weight $p-2$.

In characteristic zero, skew Howe decomposition gives

\[
\Lambda(F^6\otimes F^m)
=\bigoplus_{\lambda\subseteq m^6}
S_\lambda F^6\otimes S_{\lambda'}F^m.
\]

Kostant's parabolic cohomology formula gives degree-$j$ $GL_1$
weight $\lambda_{j+1}-j$ and $GL_5$ weight

\[
\mu=(\lambda_1+1,\ldots,\lambda_j+1,
\lambda_{j+2},\ldots,\lambda_6).
\]

Therefore

\[
H_j=\sum_{\substack{\lambda\subseteq m^6\\
\lambda_{j+1}=p+j-2}}
\dim S_\mu F^5\,\dim S_{\lambda'}F^m.
\tag{6}
\]

The conditions and dimensions in character_probe.py exactly implement
(6). This is an actual cohomology computation, not a multiplicity-rank
assumption. The primary input is Kostant, *Lie Algebra Cohomology and
the Generalized Borel--Weil Theorem* (1961), Theorem 5.14,
printed page 362, independently inspected in the saved PDF
literature/kostant_1961_lie_algebra_cohomology.pdf
([primary scan](https://people.tamu.edu/~jml/kostant61.pdf)).

## 5. Exact equality with the reverse-plateau correction

This equality has an algebraic proof, beyond the small-parameter
numerical match. Put $z=p+3$, $h=m+1=2p+2$, and
$b_i=\mu_i+5-i$. The six shifted coordinates
$\lambda_i+6-i$ are precisely the five $b_i$ with $z$ inserted.
The dual hook/Weyl dimension formula therefore gives

\[
\frac{\dim S_{\lambda'}F^m}
{\dim S_{\mu'}F^{m+1}}
=\frac{m!}{(p+3)!^2}\prod_{i=1}^{5}|b_i-z|.
\tag{7}
\]

One can see the constant directly: the Vandermonde ratio supplies
the five differences; the factorial products cancel to $m!$;
the inserted center contributes $z!^{-2}$.

Now complement $\mu$ inside the rectangle $h^5$:
$\beta=(h-\mu_5,\ldots,h-\mu_1)$.
This preserves the $GL_5$ dimension and the transposed
$GL_{m+1}$ dimension. It also turns the $j$ positive differences
$\mu_i-(p+i-2)$ into exactly $j$ negative differences for $\beta$.
After normalizing (7) by $d\,2^{5m}$, the constant is precisely
the $C_p$ in the reverse-plateau correction.
Consequently (5)--(7) reproduce its exact finite formula.

The fixed five-particle moment estimate in
../../second_pass/young_and_stacked/plateau_joint_regimes.md gives
correction $O(p^{-5/2})$. The Euler part is

\[
10-\frac{5p}{p+2}+\frac{p(p-1)}{(p+2)(p+3)}
=6+\frac{4(p+6)}{(p+2)(p+3)}.
\]

Thus the canonical normalized padding response is

\[
t_p=6+\frac4p+O(p^{-2}).
\tag{8}
\]

## 6. Upper-bound transfer to every characteristic

Every canonical free-block matrix has integral entries $0,\pm1$.
Its rank in any characteristic is at most its rank over $\mathbb Q$.
Using the characteristic-zero $\kappa_j$ as upper bounds in (3)
therefore gives, over every characteristic,

\[
\frac{\tau}{N}\le t_p+10\epsilon_{5m}.
\tag{9}
\]

This avoids any positive-characteristic Kostant theorem.
Nc rank, the actual curve, free-module injection, and the scalar
dimension bounds were already characteristic free.

For a prescribed padding ratio $c$, first take $p$ large,
then odd $q$ large enough that the curve term in (4) is small,
then $a$ large enough that both $\epsilon$ errors are small.
Equations (4), (8), and (9) make the joint leading response negative.
The required ratios grow at least on the scale

\[
\frac{4\delta_p}{4/p}\sim\sqrt{\frac p\pi}.
\]

This proves the absence of a universal constant padding ratio for
this family. It does not assert that one fixed finite tester has
$\tau\le6\psi$ and $\gamma<\psi$ simultaneously.
For the user's fixed large characteristic and the requirement that
curve degree remain much smaller than that characteristic, each
finite parameter choice must additionally satisfy the degree bound
in Section 1. The formal unbounded family is not an assertion that
arbitrarily large parameters fit below one fixed degree ceiling.

# Noncentral paired Koszul factors: a surviving polynomial-size frontier

2 November 2026. This is a new family in the investigation. It has genuine
actual-gate deficits, polynomial growth in its large parameter, and
structurally evades the five/six-direction exclusion. No member has yet
been proved to exceed the supplied ratio near 1.24437.

The initial finite screen leaves the parameter windows in the table below.
A subsequent [rank-five-site padding certificate](../new_quiver_families/paired_rank5_exclusion.md)
excludes every a=1 entry. The **final** frontier is 1,185 triples in 20
windows, with a=2,3; see `noncentral_remaining_frontier.json`. Their padding
rank is the main unresolved quantity. The available universal cubic-kernel
certificate vanishes identically for a=2.

## 1. Construction and field scope

Let n>=2a+1 and set b=n-a-1. Take two n-dimensional spaces V,W and define

\[
R_{n,a}=K_{a;n}\otimes K_{b;n}:
\Lambda^aV\otimes\Lambda^bW
\longrightarrow\Lambda^{a+1}V\otimes\Lambda^{b+1}W.
\]

Its coefficient space is V tensor W and its square size is

\[
L=\binom na\binom n{a+1}.
\]

Multiplication by Omega=sum_i x_i wedge y_i is an isomorphism from total
exterior degree n-1 to n+1, and preserves the relevant bidegree. Thus R
contains an invertible scalar matrix. Symplectic Lefschetz, or elementary
Boolean incidence decomposition, supplies this assertion in characteristic
zero and characteristic ell>n.

With m=2p+1 and d=binom(m,p), form

\[
T_{p,n,a}=K_{p;m}\otimes R_{n,a},\qquad N=dL.
\tag{1}
\]

It has full nc rank N, since K_(p;m) tensor Omega already does. The a=0
factor is the ordinary full matrix space; exchanging the two factors
allows a<=b, so the displayed parameter range loses no cases.

At a pure coefficient u tensor v tensor w, the actual rank is

\[
r=\binom{2p}{p}\binom{n-1}{a}^2,
\qquad
\frac rN=\frac{p+1}{2p+1}\,eta,
\qquad
\beta=\frac{(n-a)(a+1)}{n^2}.
\tag{2}
\]

For fixed a, beta tends to zero while L grows only as n^(2a+1).
An explicit pure coefficient curve spans all m n^2 directions:
use coordinates t^i, t^(m j), t^(mn k) in its three factors. Every
coefficient exponent is distinct, from zero to mn^2-1. Its degree is
mn^2-1, and its rank is exactly (2), since each factor has first
coordinate one. Require ell>mn^2-1, as well as ell>max(n,3).
For the largest n in the screened size range, the degree is about 2.25e11,
far below the stipulated approximately 256-bit characteristic.

These are instances of generalized Koszul flattenings, not a claim of a
new representation-theoretic construction. Landsberg discusses the
three-exterior-factor maps in Section 8 of his
[representation-theory notes](https://people.tamu.edu/~jml/simonsclass.pdf),
saved in literature/landsberg_representation_theory_complexity_simonsclass.pdf.
The new point here is the strongly noncentral, complementary pair and its
ADP gate/padding analysis.

## 2. Why five/six-direction exclusion is impossible

The R coefficient operators are even wedge forms and therefore commute
on the full bigraded exterior module. For any coefficient matrices
A_1,...,A_s, the operators

\[
D_j=\sum_i e_i\wedge(-)\otimes R(A_i)
\]

form a complex across successive exterior bidegrees. In particular the
map D_1 on E tensor R_source has in its kernel the image of

\[
D_0:\Lambda^{a-1}V\otimes\Lambda^{b-1}W
\longrightarrow E\otimes\Lambda^aV\otimes\Lambda^bW.
\tag{3}
\]

When a,b>=1 and some A_i is nonzero, this preceding map is nonzero.
Indeed the coefficient map V tensor W at that stage is a nonzero map
from an irreducible representation and hence injective. Therefore D_1
can never be injective. The six-direction profile from
`../new_group_families/five_direction_exclusion.md` is impossible for
every member of this family. So is its gauged five-anticommuting-direction
sufficient condition, since that condition would also make D_1 injective.

This explains why the new family survives an exclusion that removes the
full symmetric and several spinor/Jordan factors.

## 3. Exact ranks at a diagonal specialization

Apply particle-hole duality to the W factor. The central R map becomes

\[
\Lambda^aV\otimes\Lambda^{a+1}W^*
\longrightarrow\Lambda^{a+1}V\otimes\Lambda^aW^*,
\]

and a diagonal coefficient acts as a sum of commuting replacements
eta_i=x_i wedge contraction_(y_i). Total particle number is 2a+1.
Each of the n paired sites is empty, doubled, or singly occupied. If ell
sites are doubled, there are k=2a+1-2ell active single sites, with
multiplicity

\[
w_{n,k,\ell}=\binom nk\binom{n-k}{\ell}.
\tag{4}
\]

Choose the diagonal coefficients so their m-dimensional column vectors
are independent on every subset of at most 2a+1 sites. This is possible
when a<=p; a Vandermonde choice over a field larger than n suffices.
On a component with k active sites, change the F_m basis so the scalar
differential is sum_(i=1)^k f_i wedge eta_i.

Each active local factor has four states 1,f,z,fz and one arrow 1->fz.
Its homology consists of f and z. Tensoring these split complexes gives
the following exact rank-generating polynomial:

\[
\mathscr R_{m,k}(x,y)=
\frac{(1+x)^m(1+y)^k-(1+x)^{m-k}(x+y)^k}{1+xy}.
\tag{5}
\]

The coefficient r_(m,k)(u,v) is the rank from F-degree u and replacement
degree v. Equivalently,

\[
r_{m,k}(u,v)=\sum_{j=0}^{\min(u,v)}(-1)^j\binom{k}{v-j}
\left[\binom m{u-j}-\binom{m-k}{u+v-k-2j}\right].
\tag{6}
\]

This calculation is exact over every field once the chosen columns are
independent. It is a decomposition into explicit two-term complexes, not
an appeal to generic maximal rank.

Define

\[
R_0=\sum_{\ell=0}^a w_{n,2a+1-2\ell,\ell}
r_{m,2a+1-2\ell}(p,a-\ell),
\]

\[
R_-=\sum_{\ell=0}^a w_{n,2a+1-2\ell,\ell}
r_{m,2a+1-2\ell}(p-1,a-\ell-1).
\tag{7}
\]

These are, respectively, exact diagonal-specialization ranks at the
central and preceding stages. Consequently

\[
R_0\le\rho(T)\le N-R_-.
\tag{8}
\]

The right inequality uses the universal complex identity: at generic
coefficients, the preceding image lies in the central kernel. A lower
specialization rank is being used to bound that generic kernel from below.

## 4. A stronger actual-gate lower bound

Assume a<p, as holds in every surviving parameter window. Fix the pure
mark P=f_0 eta_1. Choose the diagonal mask Y using only sites 2,...,n and
coefficient vectors in the complementary F_(2p) to f_0. Their Vandermonde
columns are independent on every relevant active subset.

The local f_0/eta_1 factor has one contractible arrow. The remaining
differential Y squares to zero and acts on the other factors. Eliminating
this arrow from P+Y leaves Y on the P-homology: the Schur-complement term
on the contractible pair is Y^2=0. Therefore

\[
\operatorname{rank}(P+Y)=r+\operatorname{rank}(Y|_{H(P)}).
\]

The triangular gate has rank 2r plus the same induced map from ker P to
coker P. Hence

\[
\boxed{\gamma\ge R_0+r.}
\tag{9}
\]

Here P+Y has the rank R_0 in (7): its first column is f_0, while the
remaining columns lie in F_(2p), and all relevant subsets remain
independent. The implementation also computes the gate rank by the four
first-site occupancy cases (empty, double, x, y); this independently
checks the simplification to R_0+r.

For the actual spanning pure coefficient curve,

\[
R_0+r\le\gamma\le N-R_-+r.
\tag{10}
\]

In fact the lower bound covers **every nonzero mark** in T. Any nonzero
coefficient tensor degenerates to a pure tensor under diagonal projections
in GL_m times GL_n times GL_n. The generic-mask gate rank is invariant
under this group and cannot increase under specialization. Thus pure
marks minimize the gate. The spanning pure curve loses no potentially
worse gate behavior within this coefficient space.

The small explicit matrix audit in noncentral_gate_audit.py checks (7)
and (9) at tester sizes 27,90,240,315. Gate ranks are respectively
28,82,214,272, agreeing with the formulas modulo 65521. These samples are
consistency checks; the local-complex argument establishes exactness and
the field scope.

## 5. Padding bounds and the cubic obstruction

Let t_p=rho(K_(2;5) tensor K_(p;2p+1)), whose exact formula is proved in
the fourth-pass full-scalar-factor note. Write x_p=t_p/d. Then

\[
x_p=\frac{5(p+1)(11p^2-20p+6)}{(2p+1)(2p-1)(2p-3)},\qquad p\ge2.
\]

The invertible Omega coefficient gives

\[
\tau\ge t_pL=x_pN.
\tag{11}
\]

A proved upper bound comes from the universal cubic padding syzygies.
Specialize the five masks to phi_i=f_i Omega. Their cubic syzygy image
is the tensor product of the canonical K_(2;5) tensor K_(p;m) kernel
with the image of Omega^3 from the preceding R bidegree. The former
kernel is generated in degree three and has dimension 10d-t_p; the
latter map is injective by symplectic Lefschetz. Therefore

\[
\tau\le10N-(10d-t_p)\binom n{a-3}\binom n{a+4}.
\tag{12}
\]

Its direction is justified by the universal syzygy map: the rank of that
map at a specialization lower-bounds the generic padding kernel. A low
rank of a specialized padding matrix alone would not prove (12).

For a=1,2, its kernel term is zero. For a=3 it is nonzero but weak. The
best sufficient adverse ratio furnished by (10) and (12) in the surviving
a=3 windows is about 0.382725, far below 1.24437. No sampled lower rank
has been substituted for a needed padding upper bound.

## 6. Initial complete practical-size screen

The old full-scalar product-mark bound gives a sufficient exclusion ratio

\[
C_p\left(1-\frac{p+1}{p}\beta\right),\qquad
C_p=\frac{4p(2p-1)(2p-3)}{7p^3+27p^2-58p+12}.
\tag{13}
\]

By the pure-mark degeneration argument, this also excludes all other
actual curves in the same T. The p<=7 cases were already excluded by the
earlier full-scalar theorem. For p>=8, exact binomial size screening with
N<=2^64 first leaves only a<=6. Thus (5) and (9) apply to every remaining
case. A second exact screen uses

\[
G=\max\{R_0+r,\ R_0+1,
\tbinom{2p}{p}L(1+\beta)\},\qquad
C_{\rm exclude}=\frac{4(N-G)}{t_pL-6N}.
\tag{14}
\]

The script checks 326210 triples and retains 34485, using the conservative
rounded-down target 1.24437. The exact retained intervals are:

| p | a=1: n | a=2: n | a=3: n |
|---:|---|---|---|
| 13 | 124–12252 | 188–406 | 93–105 |
| 14 | 50–7806 | 84–310 | 65–87 |
| 15 | 33–4970 | 56–237 | 51–72 |
| 16 | 25–3162 | 43–180 | 43–59 |
| 17 | 21–2011 | 36–138 | 37–49 |
| 18 | 18–1278 | 31–105 | 33–40 |
| 19 | 16–812 | 28–80 | 30–33 |
| 20 | 15–515 | 25–61 | 28 |
| 21 | 13–327 | 23–47 | — |
| 22 | 13–208 | 22–35 | — |
| 23 | 12–132 | 20–27 | — |
| 24 | 11–83 | 19–21 | — |
| 25 | 11–53 | — | — |
| 26 | 10–33 | — | — |
| 27 | 10–21 | — | — |
| 28 | 10–13 | — | — |

Every parameter outside this table is excluded at the rounded-down target
by the stated bounds and size cap. A parameter inside the table is only
**not excluded**; it is not a certified counterexample.

The largest remaining necessary upper ratio is
18700476/12737761 = 1.4681132735965134, at p=24,a=1,n=83, of size
17852274688868307324. This is an upper limit on what that member could
require, not an achieved adverse ratio.

The smallest retained tester is p=14,a=1,n=50, of size 4750474050000.
For its pure curve the proved response intervals are

\[
2961165226600\le\gamma\le3620771278600,
\]

\[
34254376100000\le\tau\le47504740500000.
\]

Its necessary upper ratio 24577/19750 = 1.24440506329 is only narrowly
above the old threshold; its presently certified adverse ratio is only
15517/65250 = 0.2378084291. The gap is explicit and should not be hidden
by calling it a counterexample.

The exact JSON stores each surviving interval, endpoint responses, and
the strongest bounds within it, rather than a large unstructured grid.
The screen takes about eight seconds and constructs no ambient tester.

## Final frontier and next mathematical task

The later padding certificate removes all total-particle-three cases.
The final practical survivors have total particle number five or seven.
The first remaining level has no cubic universal padding syzygy source, so further
progress requires additional padding relations specific to the paired
replacement representation, or an exact generic-rank formula in these
fixed-particle representations. This is a materially smaller unresolved
problem than the old full-exterior free-module amplification: matrix size
grows polynomially in n, actual spanning curves are explicit, full nc rank
is proved, and the five/six-direction exclusion is structurally unavailable.

# A degree-efficient Hankel restriction of the paired exterior family

2 November 2026. Work in characteristic zero or a prime larger than all
displayed degrees, in particular larger than `2n-2`. Write

\[
m=2p+1,\quad d=\binom mp,\quad b=n-a-1,\quad
L=\binom na\binom n{a+1},\quad N=dL.
\]

Assume `1<=a<=b`. On two n-dimensional spaces V,W let

\[
R(A):\Lambda^aV\otimes\Lambda^bW
\longrightarrow\Lambda^{a+1}V\otimes\Lambda^{b+1}W,
\qquad
R(v\otimes w)=(v\wedge-)\otimes(w\wedge-).
\]

The full fifth-pass family uses all `A in V tensor W`. Define instead

\[
v(t)=\sum_{j=0}^{n-1}t^jx_j,\qquad
w(t)=\sum_{j=0}^{n-1}t^jy_j,
\]

\[
H_n=\operatorname{span}\{v(t)\otimes w(t):t\in\overline F\}
 =\operatorname{span}\{C_s:0\le s\le2n-2\},\qquad
C_s=\sum_{i+j=s}x_i\otimes y_j.
\tag{1}
\]

The supports of the C_s are disjoint and nonempty, so `dim H_n=2n-1`.
Our restricted tester is

\[
\widetilde T_{p,n,a}=K_{p;m}\otimes R(H_n).
\tag{2}
\]

## 1. Full nc rank and the exact coefficient dimension

Choose n distinct finite points `t_1,...,t_n`. Both sets
`v(t_i)` and `w(t_i)` are bases by the Vandermonde determinant. Therefore
H_n contains the n-dimensional diagonal space

\[
\operatorname{span}\{v(t_i)\otimes w(t_i):1\le i\le n\}.
\tag{3}
\]

The sum of these n rank-one tensors is an invertible coefficient matrix.
After the indicated basis changes its R-image is multiplication by
`Omega=sum_i x_i wedge y_i`. Symplectic Lefschetz from total degree n-1
to n+1 restricts to the displayed bidegree and is an isomorphism there.
The elementary Boolean decomposition proves the same assertion in
characteristic greater than n. Hence `R(H_n)` contains an invertible
L-by-L scalar matrix `R(A_0)`, and the subspace
`K_{p;m} tensor R(A_0)` proves

\[
\psi(\widetilde T)=N.
\tag{4}
\]

The maps `V -> Hom(Lambda^a V,Lambda^{a+1}V)` and the corresponding W
map are injective for the displayed exterior degrees. Their tensor
product and the outer central exterior coefficient map are injective.
Thus no coefficient dimension is lost:

\[
\dim\widetilde T=m(2n-1).
\tag{5}
\]

## 2. A spanning pure curve with minimal degree for this space

Put `q=2n-1` and

\[
u(t)=\sum_{i=0}^{m-1}t^{qi}e_i,\qquad
\widetilde P(t)=K(u(t))\otimes R(v(t)\otimes w(t)).
\tag{6}
\]

The coefficient at exponent `qi+s`, `0<=s<q`, is precisely
`K(e_i) tensor R(C_s)`. These are the independent basis matrices in
(5), and every exponent from zero through `mq-1` occurs. Therefore

\[
\deg\widetilde P=m(2n-1)-1,
\qquad\operatorname{coeffspan}\widetilde P=\widetilde T.
\tag{7}
\]

This degree is minimal for a polynomial curve spanning this matrix space,
since any degree-D curve has at most D+1 independent coefficients. Each
of u,v,w has first coordinate one, and so the actual rank is constantly

\[
r=\binom{2p}{p}\binom{n-1}{a}^2.
\tag{8}
\]

The factor coefficient space H_n is also optimal in a related precise
sense: a matrix space spanned by a rank-one polynomial curve and having
nc rank n must have coefficient dimension at least `2n-1`, by the sharp
coefficient-dimension theorem. H_n attains that value. This does not
claim optimality among all possible restrictions of the entire three-factor
tester.

## 3. Every diagonal certificate transfers

The inclusion (3) is enough to repeat every scalar or padding witness
whose coefficient masks are diagonal in independent V,W bases. The
outer coefficient space is still all F^m, so the vector at every diagonal
site can be chosen independently, separately for each of the five
padding masks.

For a mark at any finite point `nu`, choose `t_1=nu` in (3). Then the
actual mark is `K(u(nu)) tensor R(v(t_1) tensor w(t_1))`, exactly the
first-site pure mark used in the fifth-pass gate proof. This transfers
the diagonal gate lower bound at every regular point of (6).

Using the notation R_0, R_- and t_p from the fifth-pass paired-family
note, the following bounds therefore hold unchanged:

\[
R_0\le\rho(\widetilde T)\le N-R_-,\qquad
R_0+r\le\gamma(\widetilde P)\le N-R_-+r,
\tag{9}
\]

\[
\gamma(\widetilde P)\ge\binom{2p}{p}
 \left(L+\binom{n-1}{a}^2\right),\qquad
\tau(\widetilde T)\ge t_pL.
\tag{10}
\]

The upper scalar bound follows directly from the same preceding complex:
its diagonal specialization of rank R_- is available inside the restricted
space, and its image always lies in the central kernel. The cubic padding
upper certificate also transfers: the universal syzygy identity survives
restriction, while the scalar coefficient A_0 used to certify its image
rank remains available. In particular

\[
\tau(\widetilde T)\le10N-(10d-t_p)
 \binom n{a-3}\binom n{a+4}.
\tag{11}
\]

For `a<p`, the direct gate calculation giving `R_0+r` is the one in the
fifth-pass note. This condition holds throughout its retained frontier.
The a=1 rank-five-site padding certificate transfers as well, since it
uses only the diagonal directions (3). The same observation applies to
the sixth-pass three-active-site/Catalan padding improvement.

## 4. Pure marks minimize the gate even after this restriction

There is a useful stronger statement than retaining the one curve (6).
Identify V and W with copies of `Sym^{n-1} F^2`, in bases scaled so that
the pure-power vectors have coordinates `(1,t,...,t^{n-1})`. The diagonal
SL_2 action preserves H_n. Its representation on H_n is the Cartan
summand `Sym^{2n-2} F^2`; the characteristic assumption makes the required
binomial normalizations invertible. Thus the coefficient representation
of (2) is

\[
F^m\otimes\operatorname{Sym}^{2n-2}F^2
\quad\text{under}\quad GL_m\times SL_2.
\tag{12}
\]

Every nonzero coefficient tensor has a projective orbit degeneration to
`e_0 tensor v(0) tensor w(0)`. Indeed, first select a nonzero outer
component by a GL_m one-parameter projection. This leaves a nonzero
binary form. Change the SL_2 basis so that its highest-weight coefficient
is nonzero, and take the highest-weight torus limit. A nonzero binary
form cannot vanish at every point over the algebraic closure, so this
basis change exists. Projective rescaling can be incorporated into the
central scalar in GL_m.

Both group actions are induced by invertible source/target operations
on the exterior maps and preserve the entire restricted space. For a
fixed mark A define

\[
g(A)=\operatorname{rank}_{Y\in\widetilde T,\,\rm gen}
 \begin{pmatrix}A&Y\\0&A\end{pmatrix}.
\]

This function is group-invariant and cannot increase in a specialization.
For rigor, `g(A)<=k` means that every (k+1)-minor vanishes identically
as a polynomial in the independent mask coordinates Y; its coefficient
equations define a closed condition on A. Hence

\[
g(A)\ge g(\text{pure mark})
\quad\text{for every nonzero }A\in\widetilde T.
\tag{13}
\]

Consequently all the lower gate bounds in (9)--(10), including r as the
pure-mark rank (8), apply to every actual spanning curve in this restricted
coefficient space. The upper gate bound in (9) remains an assertion about
the displayed pure curve, since other curves can have higher mark rank.

## 5. Finite-field simultaneous witnesses

Local diagonal-site rank proofs sometimes specialize different occupancy
blocks differently. This causes no incompatibility when they are only
used to prove lower bounds for generic masks. Choose, for each occupancy
block, one minor polynomial certified to be nonzero over the field. Their
product is nonzero in the polynomial ring, so the finitely many rank-open
conditions meet.

If an actual finite-field coefficient choice is desired, the sum of the
minor sizes is at most the total padding matrix dimension `10N`. Under
`N<=2^64` it is below `2^68`, much smaller than the field size. A nonzero
polynomial of total degree smaller than the field size has a nonzero
evaluation on that field. Thus algebraic generic simultaneous attainment
can also be realized over the intended field. This argument presupposes
that each local minor remains nonzero in the characteristic; the earlier
rank-five-site certificate proves that point for primes above `2^250`.

## 6. Numerical consequence for the previous frontier

The exact integer audit checks all 1,185 retained triples from the fifth
pass. Each satisfies `m(2n-1)<=30000`, with maximum 21,897 at
`(p,a,n)=(13,2,406)`. Its size is 18,258,132,529,792,890,000, below `2^64`.
The full coefficient space of that example has 4,450,572 directions;
the compressed space has 21,897. Both have the same pure-mark rank and
the same transferred bounds above.

This demonstrates why the degree cap alone does not finish the paired
family analysis. It leaves room for a stronger padding theorem to exclude
both the full and the explicitly compressed spaces. It makes no assertion
that a retained interval contains an actual breach of the target ratio.

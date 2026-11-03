# Coefficient dimension bounds the noncommutative rank of a spanning curve

2 November 2026, continued investigation. The characteristic-zero argument
has received an independent audit. The extension to characteristic greater
than the polynomial degree uses the smooth-orbit argument below.

Let `P(t)=sum_{i=0}^D t^i T_i` be a polynomial matrix, let
`T=span{T_i}`, and write

\[
m=\dim\mathcal T,\qquad r=\operatorname{rank}_{F(t)}P(t),
\qquad b=\psi(\mathcal T).
\]

All ranks are algebraic generic ranks. Work over an algebraic closure;
scalar extension does not change the ranks under discussion. Assume
characteristic zero, or positive characteristic `p>D`. Then

\[
\boxed{b\le r\left\lfloor\frac{m+1}{2}\right\rfloor.}
\tag{1}
\]

This is sharp for every `m`: a rectangular Hankel rank-one curve with
row and column dimensions summing to `m+1` attains the right-hand factor.
Direct sums of copies attain equality for arbitrary positive `r`.

The actual degree can greatly exceed `m-1`. The proof obtains a replacement
of degree at most `m-1` while preserving nc rank, rather than reparametrizing
the original curve or rescaling its coefficients independently.

## 1. A degree bound with an elementary factorization proof

For any polynomial matrix of degree at most `d` and generic rank `r`,
in any characteristic,

\[
\psi(\operatorname{coeffspan}P)
\le r\left\lfloor\frac{d+2}{2}\right\rfloor.
\tag{2}
\]

Here are details of the degree-controlled factorization input used in the
supplied conversation. The saturated polynomial column module

\[
M=F[t]^a\cap\operatorname{im}_{F(t)}P
\]

is a free `F[t]` module of rank `r`. Choose a column-reduced polynomial
basis `u_1,...,u_r`: their leading coefficient vectors are independent,
and let their degrees be `alpha_j`. Such a basis is obtained by eliminating
dependencies among leading columns by polynomial column operations; a
dependency strictly decreases the sum of column degrees. Since the columns
of `P` belong to `M`, there are polynomial rows `v_j` such that

\[
P(t)=\sum_{j=1}^r u_j(t)v_j(t).
\]

Independence of the leading columns gives the predictable-degree identity
for every column combination: its degree equals the maximum of the
degrees of its nonzero summands. If `beta_j=deg v_j`, then
`alpha_j+beta_j<=d` for every `j`.

The coefficient pencil of `u_j(t)v_j(t)` has a constant factorization
through the rectangular Hankel matrix

\[
H_{\alpha_j,\beta_j}(z)_{a,c}=z_{a+c},
\quad 0\le a\le\alpha_j,\quad 0\le c\le\beta_j.
\]

Its nc rank is at most `min(alpha_j+1,beta_j+1)`, which is at most
`floor((d+2)/2)`. Nc-rank subadditivity for the sum of these pencils proves
(2). Shared coefficient variables do not affect that upper bound.

## 2. A replacement retaining the number of coefficient directions

First restrict to a fixed `b` by `b` coordinate submatrix invertible over
the free skew field. The resulting curve has generic rank at most `r`
and coefficient dimension at most `m`. Thus assume the tuple is square of
size `b` and has full nc rank.

Regard `(T_0,...,T_D)` as a representation of the `(D+1)`-arrow Kronecker
quiver of dimension vector `(b,b)`. Full nc rank is precisely semistability
for the weight expressing the absence of a shrunk source subspace. Its
semistable moduli space is projective.

Impose the following closed invariant conditions on the coefficient tuple:

- The polynomial curve has generic rank at most `r` (all relevant minors
  vanish identically in `t`).
- The flattened coefficient tuple has rank at most `m`.

Their image in the projective moduli space is closed and nonempty. In
positive characteristic this follows from the universal closedness of the
adequate quotient; exactness of an invariant functor is not being assumed.
Every point of this closed image has a polystable representative satisfying
the conditions, since closed invariant subsets contain the closed orbit
in each quotient fiber.

The affine parameter group acts by `P(t) -> P(h^{-1}t)` and preserves both
conditions and semistability. Borel's fixed-point theorem gives a fixed
point in this projective closed subvariety. Choose its polystable
representative `Q(t)=sum t^i Q_i`. For every affine parameter transformation,
the transformed tuple is isomorphic to `Q`.

The same construction could retain any additional closed invariant rank
upper bounds from the supplied archive, but only the two listed bounds are
needed for (1).

## 3. Torus weights and a translation derivative

This step is stated without relying on a characteristic-zero Levi
decomposition or an exponential formula for an additive-group action.

Let `G=GL_b x GL_b` act by source and target changes of basis, and let

\[
H=\{(g,h)\in G\times\mathrm{Aff}:g\cdot(h\cdot Q)=Q\}.
\]

This is a subgroup because the two actions commute. Projection
`H -> Aff` is surjective. Its kernel is `Aut(Q)`, a product of general
linear groups because `Q` is polystable. In particular the stabilizer is
smooth. The orbit map `G -> G.Q` is therefore smooth, and `H -> Aff` is
its base change along the affine orbit map. It too is smooth. The affine
orbit map factors through the locally closed orbit `G.Q`: its image lies
there and its source is reduced.

For the multiplicative subgroup, a maximal torus in its preimage maps
onto `G_m`. A one-parameter subgroup of that torus therefore projects to
`lambda -> lambda^e` for a nonzero integer `e` (reverse the parameter if
necessary so `e>0`). Its source and target representations give weight
decompositions in which `Q_i` has Hom-weight `e*i`, up to a common sign.
These characters are distinct even in positive characteristic. Consequently
the nonzero coefficient matrices `Q_i` are linearly independent.

Smoothness of `H -> Aff` makes its differential surjective. Lift the
translation tangent vector to `Lie(H)`. Differentiating the stabilizer
identity gives constant matrices `N_Z,N_U` with

\[
Q'(t)=N_Z Q(t)-Q(t)N_U,
\qquad
(i+1)Q_{i+1}=N_Z Q_i-Q_iN_U.
\tag{3}
\]

The sign can be absorbed into the two matrices. No nilpotence assertion is
needed. Since `char F=0` or `char F>D`, every integer `1,...,D` is
invertible. Thus if any `Q_i` vanishes, every later coefficient vanishes.
The nonzero coefficients are exactly `Q_0,...,Q_d`, where `d=deg Q`.
They are independent by the preceding weight argument, so

\[
d+1=\dim\operatorname{coeffspan}Q\le m.
\tag{4}
\]

The replacement retains full nc rank `b` and curve rank at most `r`.
Applying (2) to `Q`, followed by (4), proves (1).

The restriction `p>D` refers to the original degree, not just the number
of nonzero coefficients. In smaller characteristic the recurrence can
skip at multiples of `p`; this proof makes no assertion in that case.

## 4. Consequence for the four-coefficient class

Suppose `m<=4` and let

\[
\gamma=\operatorname{rank}_{\rm gen}
\begin{pmatrix}P(t)&Y\\0&P(t)\end{pmatrix},\qquad
\tau=\rho(K_{2;5}\otimes\mathcal T).
\]

Equation (1) implies `b<=2r`, and the two diagonal mark blocks give
`gamma>=2r>=b`. The independently proved four-coefficient Koszul theorem
gives `tau>=6b`. Consequently **the entire leading joint inequality is
nonnegative for every `c>=0` in this class**:

\[
4\gamma+c\tau\ge(4+6c)b.
\tag{5}
\]

There is also an additive margin when `c>0` and `b>0`. If scalar rank
equals nc rank, the determinant-translation theorem gives `gamma>=b+1`.
Otherwise the four-coefficient equality refinement gives `tau>=6b+2`.
Therefore

\[
4\gamma+c\tau-(4+6c)b\ge\min\{4,2c\}.
\tag{6}
\]

For example, `c=2` gives margin at least four. In the finite construction
with `k` gates and `g=ck` padding gadgets, the surplus after the additional
determinant coordinate is at least `k min{4,2c}-b`. It has not been omitted.

This rules out growing adverse families of coefficient dimension at most
four under the stated characteristic/degree hypothesis, strengthening the
previous fixed-tester statement. It leaves coefficient dimension five as
the next case.

## Sources, provenance, and audit

The characteristic-zero affine replacement is an input in the supplied
conversation. The coefficient-span constraint, resulting degree bound, and
smooth-orbit derivative formulation are deductions made in this session.
The separate audit is `../small_coefficients/affine_replacement_audit.md`.

- King, *Moduli of representations of finite dimensional algebras* (1994):
  quiver semistability and projective moduli. Local PDF:
  `literature/king_1994_moduli_representations.pdf`.
- Belmans, Damiolini, Franzen, Hoskins, Makarova, Tajakka, *Projectivity and
  effective global generation of determinantal line bundles on quiver
  moduli*, Theorem A / Theorem 6.2.1, including arbitrary characteristic:
  [author PDF](https://www.math.ru.nl/~vhoskins/GMS_quivers.pdf).
  Saved as `literature/quiver_moduli_projectivity_arbitrary_characteristic.pdf`.
- Milne, *Algebraic Groups*: Borel fixed points, smooth orbits with smooth
  stabilizers, and maximal tori under quotient morphisms. Local PDF:
  `literature/milne_algebraic_groups_2017_notes.pdf`.

No numerical sampling is used to establish this theorem.

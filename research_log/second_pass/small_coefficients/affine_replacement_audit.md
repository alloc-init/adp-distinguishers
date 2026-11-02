# Audit of the affine replacement with a coefficient-dimension bound

2 November 2026. Independent proof audit of the source conversation's
affine-equivariant replacement and the new coefficient-dimension
constraint. The argument below is in characteristic zero. The lifting
step is essential; a translation action cannot simply be presumed to lift
from a moduli point.

## Conclusion of the audit

The affine replacement argument is valid with the additional closed
condition

\[
\dim\operatorname{span}\{T_0,\ldots,T_D\}\le m.
\]

It produces a full-nc-rank replacement whose actual polynomial degree is
at most (m-1). Combined with the polynomial-degree bound

\[
\psi(\mathcal T)\le r\left\lfloor\frac{D+2}{2}\right\rfloor,
\]

this yields

\[
\boxed{\psi(\mathcal T)\le
r\left\lfloor\frac{m+1}{2}\right\rfloor}
\]

for a polynomial curve of generic rank (r) whose coefficient span has
dimension at most (m), in characteristic zero. Here the inequality is
transferred back from the replacement: its nc rank is unchanged and its
curve rank does not increase.

The parent investigation gives the full theorem and applications; this
note records the independently checked steps and reference locations.
The full theorem is now written in
research_log/second_pass/curve_geometry/coefficient_dimension_bound.md.
That full text, including its characteristic-$p>D$ extension and additive
joint margin, has also received this independent audit.

## Closed conditions and the projective quotient

First take a square (b\times b) coordinate submatrix of full nc rank
(b=\psi(\mathcal T)). This can only lower curve and response ranks and
cannot increase coefficient-span dimension.

For fixed original degree bound (D), view the coefficient tuple as a
((D+1))-arrow Kronecker representation of dimension vector ((b,b)).
Full nc rank is the no-shrunk-subspace semistability condition. The
corresponding GIT quotient is projective. Bounds on generic curve rank
and on the generic gate or exterior responses are defined by the
vanishing of polynomial coefficients of minors. The span-dimension bound
is also closed: it says that the linear map from the arrow-coordinate
space to (\operatorname{Hom}(F^b,F^b)) has rank at most (m).

All these conditions are invariant under constant source/target basis
changes. Their semistable locus has a closed image in the projective
quotient. They are also preserved by affine reparametrization of the
curve, because that action is invertible on the coefficient coordinates.
The connected solvable affine group (H_{\mathrm{aff}}=G_a\rtimes G_m)
acts on this nonempty projective image. Borel's fixed-point theorem gives
a fixed quotient point.

Choose the unique polystable orbit over that point. Its representative
still obeys the closed rank and span constraints. The affine group
preserves polystability and fixes its quotient point, so it carries the
representative into the same constant-basis-change orbit.

## Lifting the affine group: the substantive audit

Let (G=GL_b\times GL_b) be the basis-change group, and let

\[
H=\{(g,a)\in G\times H_{\mathrm{aff}}:g\cdot(a\cdot P)=P\}.
\]

The two actions commute, so this is the stabilizer subgroup for their
product action. Projection onto (H_{\mathrm{aff}}) is
surjective because the polystable orbit is fixed. Its kernel is the
automorphism group (K) of the polystable quiver representation.
Writing that representation as a direct sum of stable factors shows
(K\cong\prod_jGL_{n_j}), hence (K) is connected reductive. The affine
group is connected, so the identity component of (H) already maps
surjectively; work with that component.

Let (R_u(H)) be its unipotent radical. Its intersection with (K) is
a normal unipotent subgroup of the reductive (K), hence trivial in
characteristic zero. Its image is a connected normal unipotent subgroup
of the affine group, so it is either trivial or its translation subgroup
(G_a). It cannot be trivial: that would make (H) reductive, and a
quotient of a reductive group in characteristic zero is reductive,
whereas (G_a\rtimes G_m) is not. Therefore

\[
R_u(H)\xrightarrow{\sim}G_a.
\]

The group isomorphism conclusion uses characteristic zero: no
inseparable isogeny is being silently inverted. It gives algebraic
translation representations on both source and target, of the form
(s\mapsto\exp(sN_U)), (s\mapsto\exp(sN_Z)) with nilpotent operators.

A maximal torus of (H) maps onto a maximal torus of the affine quotient.
One can choose a one-dimensional subtorus mapping by a nonzero integral
power onto that quotient torus. Reversing its parameter if necessary
makes the exponent (N>0). After this finite cover, the lift is compatible
with the lifted translations: conjugation on their one-dimensional
unipotent radical has weight (N).

Thus there are compatible source/target weight decompositions with

\[
P(t)=\exp(tN_Z)T_0\exp(-tN_U),\qquad
T_k\text{ of Hom-weight }Nk.
\]

This proves the lifting used by the source rather than assuming it.

## Why coefficient dimension bounds the degree after replacement

Differentiating the translation identity gives

\[
(k+1)T_{k+1}=N_ZT_k-T_kN_U.
\]

In characteristic zero, (T_k=0) forces (T_{k+1}=0). Full nc rank
excludes the identically zero tuple, so the nonzero coefficients form the
entire consecutive interval (T_0,\ldots,T_{D'}). Distinct (k) have
distinct torus weights (Nk), hence these nonzero matrices are linearly
independent. The retained closed span bound therefore gives (D'+1\le m).

## Check of the polynomial-degree estimate

For a polynomial matrix (P(t)) of rank (r), take a column-reduced
polynomial basis (A_1(t),\ldots,A_r(t)) for the module generated by its
columns. Express (P=A B), with (B) polynomial. If the basis-column
degrees are (a_i), the predictable-degree property gives a row-degree
bound (\deg B_i\le D-a_i).

The coefficient space of the rank-one summand (A_i(t)B_i(t)) is
contained in a fixed rectangle with target dimension at most (a_i+1)
and source quotient dimension at most (D-a_i+1). Its nc rank is thus
at most the minimum of those two numbers. Subadditivity and summing over
(r) summands proves the displayed degree bound. This argument does not
need the factors to have distinct degrees or their coefficient spaces
to be independent.

## Primary references checked and retained

- A. D. King, *Moduli of representations of finite dimensional algebras*
  (1994), Section 2, Theorem 4.1 and Proposition 4.3: GIT
  semistability, closed-orbit representatives, and projectivity.
  <https://www.math.uni-bielefeld.de/~sek/sem/stability/king.pdf>.
  Saved as `literature/king_1994_moduli_representations.pdf`.
- J. S. Milne, *Algebraic Groups*, 2017 course notes, Section 18a
  (Borel fixed points) and Section 22r (Levi decomposition and its
  characteristic-zero scope).
  <https://www.jmilne.org/math/CourseNotes/iAG200.pdf>.
  Saved as `literature/milne_algebraic_groups_2017_notes.pdf`.

Searchable source extractions are in this directory. These references
support the standard GIT and algebraic-group inputs; the span-bound and
degree argument above are the research deduction under audit.

## Smooth-orbit refinement in characteristic greater than the degree

The parent's subsequent argument avoids the characteristic-zero
unipotent-radical and exponential steps. It proves the same coefficient
dimension theorem when the original polynomial degree $D$ is less than
the characteristic $p$.

The stabilizer $K=\operatorname{Aut}(Q)$ of the polystable tuple is a
product of general linear groups, so it is smooth in every
characteristic. Consequently the orbit map $G\to G\cdot Q$ is smooth.
The affine parameter orbit lies in this same locally closed orbit, and
its map factors through it. The projection from the product-action
stabilizer $H\to\mathrm{Aff}$ is the base change of the smooth orbit
map (with inversion on $G$ if needed). It is therefore smooth and
surjective.

Its differential is surjective. A lift of the translation tangent vector
gives constant matrices $N_Z,N_U$ satisfying

\[
Q'(t)=N_ZQ(t)-Q(t)N_U.
\]

This directly gives the recurrence; no integration to an additive-group
representation and no nilpotence assertion is needed. The constants
$1,\ldots,D$ are invertible for $p>D$, which is exactly what its no-gap
conclusion requires.

Independently, a maximal torus in the preimage of the scaling torus
maps onto that quotient torus. A one-dimensional subtorus yields a
finite-cover lift and distinct coefficient weights $iN$. Even if
$p$ divides $N$, these remain distinct algebraic characters. No
compatibility between this torus lift and the chosen translation tangent
lift is required: one establishes coefficient independence and the other
establishes the no-gap recurrence.

The other required inputs are projective quiver moduli and Borel's
fixed-point theorem in arbitrary characteristic. The parent full theorem
supplies a primary arbitrary-characteristic moduli reference and phrases
closedness using an adequate quotient, avoiding an unjustified
characteristic-zero exact-invariant-functor argument.

Thus the argument proves the coefficient-dimension theorem in
characteristic zero and in characteristic $p>D$. It does not establish
the same theorem for arbitrary polynomial degrees in a fixed positive
characteristic. The full theorem's combination with the four-coefficient
Koszul result correctly gives the leading budget for every $c\ge0$,
and the additive margin $\min(4,2c)$ for nonzero testers and $c>0$.

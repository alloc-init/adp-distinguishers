# Independent audit of primitive symplectic multiplication

2 November 2026. This audits the separate construction in
`../new_group_families/primitive_symplectic_draft.md`.
The marked-rank formula and actual spanning-curve construction check out.
No padding-rank claim or adverse threshold is established by this audit.

Let A=Lambda(V)/(omega), dim V=2n, and
P(n,k)=binom(2n,k)-binom(2n,k-2) for 0<=k<=n. Work in characteristic
zero or the large-characteristic range in which primitive symplectic
decomposition and the indicated small sl2 modules are semisimple.
The user's approximately 256-bit characteristic is comfortably in that
range for the proposed finite examples.

## Exact isotropic marked rank

For q odd, a+q<=n, and phi=u_1 wedge ... wedge u_q with isotropic span,
the multiplication map A_a -> A_(a+q) has rank

\[
r(n,a,q)=\binom{2n-q}{a}-\binom{2n-q}{a-2}.
\tag{1}
\]

Here is a proof of the only substantive injection in the draft.
Let B_k=F[x_1,...,x_k]/(x_1^2,...,x_k^2), let L_k=sum x_i, and set
C_k=B_k/(L_k). In the primitive range, C_(k,j) has dimension
binom(k,j)-binom(k,j-1). After adding r new variables y_i, multiplication
by y_1...y_r is a well-defined map

\[
C_{k,j}\longrightarrow C_{k+r,j+r}.
\tag{2}
\]

It is injective whenever 2j+r<=k. Indeed, each primitive degree-j
multiplicity copy generates an sl2 module V_d with d=k-2j. The product
y_1...y_r is the top vector of the symmetric V_r summand in the r
additional two-dimensional factors. In the Clebsch-Gordan decomposition
V_d tensor V_r, its tensor product with the bottom vector of V_d has
nonzero projection to the bottom of V_(d-r), as long as d>=r. Passing to
the quotient by the raising operator retains precisely that bottom
component. Different primitive multiplicity copies remain independent.
The usual binomial coefficients in this decomposition have no
characteristic problem when the characteristic exceeds k+r.

Apply this to the pair-occupancy decomposition of Lambda(V). Let r of the
first q symplectic pairs contain v_i, and let l outside pairs be singly
occupied. Put k=n-q-l and a=r+l+2j. In the source, setting to zero the
q-r extra double variables induces a surjection onto C_(k,j). Multiplying
the r new target double variables then gives (2). The required inequality
2j+r<=k follows from a+q<=n.

The choices of the v_i subset produce distinct target single-occupancy
patterns; the outside single patterns are also disjoint. Their ranks
therefore add, giving

\[
\sum_{r=0}^{q}\binom qr P(n-q,a-r).
\]

Because a<=n-q, no primitive summand is truncated. Vandermonde's identity
gives (1).

This proves the rank on the isotropic-volume orbit itself. It does not
substitute a generic coefficient rank for an actual curve rank.

## The actual spanning curve

The isotropic-volume orbit spans the irreducible coefficient module A_q.
On the symplectic Cayley chart, write

\[
g(Z)=(I-Z)(I+Z)^{-1}
\]

with Z in the symplectic Lie algebra. Clearing det(I+Z)^q turns its action
on the fixed q-volume into a vector-valued polynomial of degree at most
2nq in the entries of Z.

To justify coefficient spanning over the finite base field, suppose a
linear functional vanishes on every rational chart point. Multiply its
polynomial numerator by det(I+Z); this polynomial vanishes on all field
points and has total degree at most 2n(q+1). When the field size exceeds
that degree, it is identically zero. Chart density and orbit spanning
force the functional to be zero. Thus M=dim A_q rational chart points
can be chosen whose coefficient values form a basis.

Interpolate their Lie-algebra coordinates at M distinct scalar nodes,
then clear the denominator along the interpolated chart. The resulting
polynomial isotropic-volume curve has degree at most 2nq(M-1), spans A_q,
and has the exact generic rank (1). Requiring the characteristic to exceed
that final degree is consistent with the user's regime.

For an s-row stack, choose sM points consisting of row covectors times
these orbit points and interpolate both the row coordinates and the
Cayley coordinates. This gives the stated bound
(2nq+1)(sM-1), while the marked rank remains r.

## A proved starting bound on stacked scalar syzygies

Let U=F^s and let phi in U* tensor A_q specify the row map
R_phi:U tensor A_a -> A_(a+q). Its first odd-Koszul syzygy is

\[
S_\phi:\operatorname{Sym}^2U\otimes A_{a-q}
\longrightarrow U\otimes A_a,
\qquad
uv\otimes x\mapsto u\otimes\phi(v)x+v\otimes\phi(u)x.
\tag{3}
\]

The identity R_phi S_phi=0 uses the anticommutation of the odd coefficient
operators. The source and target of (3) are irreducible for Sp(V) times
GL(U), and the coefficient action is nonzero whenever the indicated
stages are nonzero. Thus its matrix space has full possible nc rank

\[
\psi(S)=\min\left\{\binom{s+1}{2}P(n,a-q),\ sP(n,a)\right\}.
\tag{4}
\]

The strict scalar/nc theorem gives a rigorous lower bound
rank_gen(S)>=floor(psi(S)/2)+1. Consequently, with source dimension
D=sP(n,a),

\[
\rho(R)\le D-\lfloor\psi(S)/2\rfloor-1,
\qquad
\gamma(R)\le D-\lfloor\psi(S)/2\rfloor-1+r.
\tag{5}
\]

For the proposed n=12,a=6,q=3,s=7 example, psi(S)=56000, so the proved
image bound is 28001. This does not exceed its marked rank 48279.
The stronger expected image 56000-84 remains unproved: knowing the
dimension of formal relations is not an upper bound on all relations.
This is the next concrete mathematical bottleneck for that example.

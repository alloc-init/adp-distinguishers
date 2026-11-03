# Higher Clifford forms: an actual low-rank curve, followed by exclusion

2 November 2026. This is a new candidate family relative to the earlier
exterior, multigraded and rectangular searches. Its low-rank orbit curve
is attractive, but the practical-size family is excluded below the known
ratio by the new anticommuting-direction theorem.

Work over an algebraic closure of the base field, in characteristic zero
or sufficiently large odd characteristic. Let W=U direct-sum U* be split
quadratic of dimension 2n. The Fock spinor module is S=Lambda U, with
Clifford action c(u)=u wedge and c(f)=contraction by f. Let S+ and S- be
its even and odd parts, each of dimension L=2^(n-1).

For 1<=q<=n, take the coefficient space

    R_(n,q) = image[Lambda^q W -> Hom(S+, S^((-1)^q))],

and amplify it by K_(p;2p+1). At q=n the image selects the appropriate
half of the middle exterior representation; we always use the nonzero
isotropic orbit. No assertion of injectivity of the middle coefficient
map is needed.

## Full nc rank and the actual mark

An orthogonal q-frame of nonisotropic vectors gives an invertible Clifford
product, so R_(n,q) has full scalar rank L. Therefore

    psi(K_(p;2p+1) tensor R_(n,q)) = binom(2p+1,p)L.

For a totally isotropic q-plane, choose a decomposable volume u_1...u_q.
In the Fock model its operator is exterior multiplication by this volume.
Its rank on the suitable half-spin source is

    r_R=2^(n-q-1) for q<n;   r_R=1 for q=n.              (1)

At q=n one chooses the half-spin source on which the map is nonzero.
For product marks K(v) tensor c(phi), the actual marked rank is

    r=binom(2p,p) r_R.                                  (2)

Thus higher isotropic forms have genuinely small marked rank despite a
full-scalar coefficient space. This mechanism is different from exterior
multiplication in a fixed homogeneous degree.

## A genuine spanning polynomial curve of small degree

The appropriate isotropic q-plane orbit spans the image coefficient
representation R_(n,q): below the middle degree the exterior representation
is irreducible; at the middle degree the selected component is irreducible.
The following construction also makes the curve-degree issue explicit.

Let M=dim R_(n,q)<=L^2 and m=2p+1. In the dense Cayley chart of SO(W), write

    g(Z)=(I-Z)(I+Z)^(-1),  Z skew-adjoint.

The orbit of a fixed nonzero isotropic q-volume in this chart still spans
R_(n,q). Choose M chart points whose images form a coefficient basis.
Choose mM interpolation points and polynomially interpolate the
skew-adjoint parameters Z(t) and vectors v(t), so that their paired values
run through all products e_i tensor phi_j. The interpolants have degree
at most mM-1. Multiply the q-fold exterior Cayley action by
det(I+Z(t))^q to clear denominators. The resulting phi(t) is polynomial,
and is an isotropic decomposable q-form wherever that determinant is
nonzero. At the chosen points, its values are nonzero rescalings of the
selected basis values. Thus

    P(t)=K(v(t)) tensor c(phi(t))

has the full desired coefficient span, retains the generic actual rank
(2), and has degree at most

    (2nq+1)(mM-1).                                      (3)

Within dL<=2^64, one has n<=65, m<=67 and M<=2^128. Hence the crude bound
(3) is below 2^149, far below the approximately 256-bit characteristic.
The proof may be made over a sufficiently large finite extension; generic
rank and the exclusion bounds are unchanged by that extension. The
exclusion itself applies to every base-field spanning curve as well.

## Why the practical-size attempt fails

Choose orthonormal Clifford generators Gamma_1,...,Gamma_(2n).
They are invertible and anticommute. Fix a product C of q-1 distinct ones.

For even q, the q-blades C Gamma_j act on one half-spin space and are
pairwise anticommuting. There are 2n-q+1 of them. For odd q, identify
the two half-spin spaces by one invertible q-blade C Gamma_(j0).
The remaining q-blades become, up to fixed signs/scalars,

    Gamma_(j0) Gamma_j,

and these anticommute pairwise. There are 2n-q of them. Thus the theorem in
`five_direction_exclusion.md` applies whenever

    2n-q+1>=5 for even q,  or  2n-q>=5 for odd q.        (4)

For all n>=4 and 1<=q<=n, (4) holds. For n=3 it holds for q=1,2.
The remaining n=3,q=3 space is, after the natural target duality,
the full symmetric 4-by-4 coefficient space: S+ tensor S+ decomposes
as Lambda^2 S+ (the vector coefficient space) plus Sym^2 S+ (the
middle-form coefficient space). The six-direction symmetric theorem
therefore excludes that case too.

For n<=2, L<=2. Every nonzero isotropic mark has relative rank at least
1/2. The fourth-pass product-mark full-scalar theorem gives a sufficient
ratio strictly less than 8/7 for all p. The one-dimensional trivial cases
are covered directly by the unamplified central Koszul bounds.

Consequently **none of these canonical Clifford-form product-curve
families of size at most 2^64 improves the supplied 1.24437 ratio**. For
the cases satisfying (4), the stronger exclusion applies to arbitrary
actual spanning curves, not only the displayed product curve.

## Reference and verification scope

The Fock/half-spin model is reviewed in Peter Woit's Columbia lecture notes,
[The Spinor Representation](https://www.math.columbia.edu/~woit/LieGroups-2012/spinors.pdf),
downloaded to `literature/woit_spinor_representation_2012.pdf`.
The rank formula (1), anticommutation argument, curve construction and
finite exclusion are derived above. Small ranks are never interpreted as
generic upper bounds. The only computer-assisted step is the explicit
bounded-minor certificate for the symmetric 4-by-4 edge case.

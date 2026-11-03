# Equal-gap optimality among regular self-dual Pieri shapes

2 November 2026. Characteristic zero. Independently reviewed by the quantitative-interface agent; no substantive
gap was found in the BWB, boundary-density, or optimization arguments.

This extends the actual-five-direction geometric argument to arbitrary
pairwise-distinct positive self-dual slopes and identifies the scalar
corank coefficient with an elementary probability integral. It proves that
such a change of shape cannot improve the equal-gap plateau coefficient.
Together with the separately proved plateau family, the infimum in this
class, allowing the odd coefficient dimension to grow, is 4π.

Scope is stated precisely below. In particular, no claim here is based
on a common-isotypic-rank upper bound, and partially repeated slopes are
not silently included in the regular-slope theorem.

## Statement

Fix k>=1 and rational numbers c_1>...>c_k>0. Let p tend to infinity
through multiples of a common denominator, put a_i=p c_i, and choose
an integer M>=c_1. Consider the middle-cell Pieri pair

    λ_p=(Mp+1+a_1,...,Mp+1+a_k,Mp,Mp−a_k,...,Mp−a_1),
    ν_p=λ_p+e_(k+1),                  dim V=2k+1.

Let B=dim S_(λ_p)V=dim S_(ν_p)V, ψ its noncommutative rank, ρ its scalar
rank, ε=1−ρ/ψ and τ its actual K_{2;5} response. Set

    S = sum_i c_i^(-2),
    C(c) = (1/π) integral_0^∞
                [1−product_i(1+t²/c_i²)^(-1)] dt/t².

Then

    ψ=B,       ε ~ C(c)/p,
    τ/B−6 ~ 4S/p²,
    lim_(p→∞) (τ/B−6)/ε² = A(c) := 4S/C(c)².                 (1)

Let C_k=k binom(2k,k)/4^k, the unit-gap plateau scalar coefficient. Then

    A(c) >= 4k/C_k² = 4·16^k/[k binom(2k,k)²] = A_k.         (2)

For k>1 the inequality is strict under the distinct-slope assumption.
The infimum is achieved in the equal-slope limit, and the actual plateau
family realizes A_k by the separate proof in `higher_plateau_asymptotic.md`.
For every finite k, A_k>4π, and A_k tends to 4π as k tends to infinity.

The integral C(c) is well defined and continuous for all positive real
c_i, including repeated values. Its optimization below holds on that
whole domain. The direct geometric/branching derivation in this note is
proved for pairwise-distinct rational slopes and for the separate fully
equal plateau. Extending the identification to arbitrary partially
repeated clusters would require the corresponding confluent branching
or partial-flag argument; that extension is not needed for the stated
regular-slope conclusion.

## Actual K_{2;5} response from a full-flag complex

Complement-and-reversal in the rectangle of width 2Mp+1 proves equality
of the source and target dimensions. Irreducibility and the balanced trace
argument give ψ=B as before. Because all limiting row weights are distinct,
Weyl's formula gives B of degree D=k(2k+1) in p, with positive leading term.

Let Y=Flag(V) be the complete flag variety, and q:Y→P(V) its first-line
projection. For a weight γ, use the line-bundle convention in which a
dominant γ has H^0(Y,L_γ)=S_γ V* and no higher cohomology. Let λ_i denote
the entries of λ_p outside the varying middle entry. Define weights

    γ_j=(Mp−k−2+j, λ_1+1,...,λ_k+1, λ_(k+2),...,λ_(2k+1)),
    B_j=L_(γ_j),                       j=0,...,5.

For sufficiently large p, sorting γ_j+ρ moves its first entry past exactly
k entries. Borel–Weil–Bott therefore gives a single cohomology row:

    H^i(Y,B_j)=0 for i!=k,
    H^k(Y,B_j)=S_(λ_p with middle entry Mp−2+j) V*.            (3)

Increasing j by one tensors the line bundle with q*O(1). Five generic
linear forms on V consequently define the Koszul cochain complex

    C^j=Λ^j E tensor H^k(Y,B_j),       dim E=5.                (4)

For k>=3 its sheaf-level zero locus is the smooth codimension-five
subvariety Z=q^(-1)P(ker(V→C^5)). The full-flag projection is smooth.
As in the plateau note, the regular Koszul complex and (3) imply

    H^j(C^•)=H^(j+k−5)(Z,B_5|_Z) tensor Λ⁵E.

Along the chosen arithmetic progression in p, B_5 is a fixed line-bundle
power with fixed twist. Since dim Z=D−5, the general coherent-cohomology
bound gives dim H^j(C)=O(p^(D−5)). For k=1,2 the sections have no common
projective zero, so the complex is exact.

Writing d_t for the Schur dimension with middle entry Mp+t, the rank of
the geometric differential C²→C³ is therefore

    r_2=10B−5d_(-1)+d_(-2)+O(p^(D−5)).                       (5)

This also resolves the nonzero-map issue without assuming functorial
Bott maps are nonzero: the right side is 6B+O(p^(D−2)), hence positive
for large p. The induced GL(V)-equivariant map
V* tensor S_(λ_p)V*→S_(ν_p)V* is thus nonzero. The multiplicity-one Pieri
rule identifies it with the desired coefficient space up to scalar, so
r_2 is precisely the actual tester rank τ. This argument does not assume
anything about the ranks of common representation multiplicities.

Put r_i=a_i+k+1−i. Cancellation in Weyl's formula gives exactly

    d_t/B = product_i [(r_i+1−t)(r_i+t)/(r_i(r_i+1))].

The t=−1 and t=−2 products are respectively
R_2=product_i[1−2/(r_i(r_i+1))] and
R_6=product_i[1−6/(r_i(r_i+1))]. Substitution into (5) gives

    τ/B=10−5R_2+R_6+O(p^−5)
        =6+4S/p²+O(p^−3).                                 (6)

## Scalar corank as a boundary density

Marked-vector branching says that the missing source summands are exactly
the interlacing GL_(2k) weights whose k-th coordinate equals the source
middle entry Mp. Shift by Mp and scale by p. The top row tends to

    z=(c_1,...,c_k,0,−c_k,...,−c_1).

For pairwise-distinct slopes, Weyl's formula and a Riemann sum show that
p(B−ρ)/B tends to the boundary density at b_k=0 of the interlacing law

    f_z(b)=(2k)! Δ(b)/Δ(z),
    z_1>b_1>z_2>...>b_(2k)>z_(2k+1),                        (7)

where Δ is the positive Vandermonde for decreasing coordinates. More
explicitly, the missing-branch sum integrates (7) over all b_i except
the coordinate b_k, which is fixed at zero. The prefactor (2k)! is the
ratio of the two Weyl denominators. All intervals have positive length,
so this is an ordinary polynomial Riemann-sum asymptotic.

Here is a self-contained conversion of this boundary integral to a
simpler expectation. Choose weights w=(w_1,...,w_(2k+1)) uniformly on the
simplex, and let b be the zeros of

    sum_i w_i/(x−z_i)=0.

They interlace z. Conversely,

    w_i = product_j(z_i−b_j)/product_(h!=i)(z_i−z_h).

The Cauchy determinant gives the Jacobian Δ(b)/Δ(z), so the constant
simplex density (2k)! gives exactly (7). This is also the usual one-level
orbital-unitary interlacing law. A primary background reference is
Cuenca, “Universal behavior of the corners of Orbital Beta Processes”,
arXiv:1807.06134, Section 1.3; the PDF is saved in literature. The present
calculation uses only the displayed simplex change of variables.

Let w_0 be the weight at the central node zero. It has the Beta(1,2k)
density 2k(1−w_0)^(2k−1). Conditional on w_0, the normalized remaining
weights u_i=w_i/(1−w_0) are uniform on the 2k-coordinate simplex and
independent of w_0. Put

    L(u)=sum_i (u_(-i)−u_(+i))/c_i.

As w_0 tends to zero, the root b_k approaches zero from above exactly
when L(u)<0, and the secular equation gives

    b_k = w_0/(-L(u)) + O(w_0²)

away from L=0. Equivalently, solving for w_0 as a function of b_k gives
derivative -L(u) at zero. For a uniform domination argument, write F_u(x)=sum_i u_i/(x−z_i)
over the noncentral nodes. Then w_0(x)=−xF_u(x)/(1−xF_u(x)); for
0<x<c_k/2 both this expression and its derivative are uniformly bounded
on the simplex. The allowed domain F_u(x)<0 tends to L(u)<0. Thus
dominated convergence yields the positive-side boundary density

    C(c)=2k E[(-L)_+]=k E|L|.                                (8)

The equality uses the symmetry exchanging the positive and negative nodes.

Represent the uniform simplex by independent unit exponential variables
X_(+i),X_(-i), divided by their sum R. The normalized vector is independent
of R, and E R=2k. Hence if

    Y=sum_i (X_(-i)−X_(+i))/c_i,

then E|Y|=2k E|L| and

    C(c)=(1/2) E|Y|.                                        (9)

Each difference is an independent centered Laplace variable of scale
1/c_i. Its characteristic function is (1+t²/c_i²)^(-1).
Using integral_0^∞(1−cos(tx))dt/t²=π|x|/2 and Tonelli proves the
integral formula for C(c) stated above. Equations (6) and (9) prove (1).

## Optimization without evaluating the integral

Write x_i=c_i^(-2), so S=sum_i x_i. Arithmetic–geometric mean gives,
for every t>=0,

    product_i(1+t²x_i) <= (1+t²S/k)^k.

Taking inverses, subtracting from one, and integrating therefore gives

    C(c) <= sqrt(S/k) C_k,
    C_k=(1/π) integral_0^∞[1−(1+t²)^(-k)]dt/t²
       = Γ(k+1/2)/(sqrt(π)Γ(k))
       = k binom(2k,k)/4^k.

For non-equal x_i the integral inequality is strict. This proves (2),
and continuity of the integral allows distinct slopes to approach the
plateau value. The inequality product_i(1+t²x_i)<exp(St²) for t>0
also yields C(c)<sqrt(S/π), proving A(c)>4π directly for finite k.
The equal-gap constants tend to 4π by the central-binomial asymptotic.

For two gaps, direct integration gives

    C(1,t)=(1+t+t²)/(2t(1+t)),
    A(1,t)=16(1+t²)(1+t)²/(1+t+t²)²,
    A(1,t)−128/9
       =16(1−t)²(t²+4t+1)/(9(1+t+t²)²).

This agrees with the independent GL_5 determinant calculation by the
quantitative-interface agent.

## Arithmetic checks and limitations

`selfdual_shape_check.py` computes the exact missing-branch sum as a
determinant of interval moments, rather than constructing matrices.
Three tiny cases were first checked against direct branching enumeration.
It then checked eight slope lists of lengths one through six, at
p=10,100,1000, in approximately 0.013 seconds. For distinct slopes,
partial fractions give the exact rational expression

    C(c)=(1/2) sum_i
       x_i^(2k−1)/product_(j!=i)(x_i²−x_j²),   x_i=1/c_i,

which was compared with the exact scalar-rank asymptotic. Results are in
`selfdual_shape_results.json`. The numerical convergence is a check, not
a substitute for the density/Jacobian proof.

This result excludes improving the leading coefficient by a fixed
regular self-dual slope profile. It does not cover moving slope ratios,
small gaps that do not grow linearly, or joint k,p limits with uniform
error control. The favorable actual gate remains G=2ρ, so this is not a
new required-padding obstruction.

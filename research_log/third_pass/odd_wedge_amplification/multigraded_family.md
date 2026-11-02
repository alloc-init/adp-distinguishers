# Multigraded amplification: products of central exterior testers

2 November 2026. This gives the same universal scalar/padding upper bounds
as odd-form amplification, with a smaller finite free-module error and an
exactly degree-optimal spanning curve in the all-vector case. The construction
and elementary rank arguments hold in every characteristic.

## 1. General multidegrees

Fix p>=2, m=2p+1, and positive integers q_1,...,q_t with odd sum Q. Let
n_l=2a_l+q_l and dim V_l=n_l. Use the auxiliary graded algebra

    M=ΛV_1 tensor ... tensor ΛV_t,
    Z=Λ^(q_1)V_1 tensor ... tensor Λ^(q_t)V_t.

The coefficient space Z acts by factorwise wedge multiplication, raising
each multidegree by q_l. Two such homogeneous operators anticommute because
Q is odd. A pure coefficient squares to zero because at least one q_l is
odd; arbitrary coefficients also square to zero by cancellation of the
cross terms. This remains true in characteristic two. Thus any s generic
coefficients define an action of Λ(F^s), exactly as in the single-form proof.

Every neighboring stage

    tensor_l Λ^(a_l+kq_l)V_l -> tensor_l Λ^(a_l+(k+1)q_l)V_l

has full possible nc rank. Indeed its source and target are irreducible
under the product of the GL(V_l), and the nonzero matrix space is invariant.
The invariant-shrunk-space argument therefore applies verbatim.

Amplify the base K_(p;m) by this coefficient space. The resulting tester is

    T: F tensor Z -> Hom(
        Λ^pF tensor tensor_l Λ^(a_l)V_l,
        Λ^(p+1)F tensor tensor_l Λ^(a_l+q_l)V_l).

It is square and full nc rank, of size

    N=binom(m,p) product_l binom(n_l,a_l).

All the actual canonical exterior-algebra calculations in
`amplification_derivation.md` are unchanged: they depend on the number of
generic coefficient forms, not on their internal multidegrees.

## 2. Finite free-module error

Assume a_l>=s q_l for every l, and put B=product_l binom(n_l,a_l).
The dimensions along each product of s independent coefficient forms are
unimodal, with aligned maxima B at offsets zero and one. Their minimum
is bounded below by

    L=product_l binom(n_l,a_l-sq_l).

As before, the Sylvester expression is at least 2L−B. The product-ratio
bound in each factor gives

    L/B >= product_l [1−s(s+1)q_l²/a_l]
         >= 1−s(s+1)sum_l q_l²/a_l,

whenever the displayed factors are nonnegative. If a factor bound is
negative, the final estimate can simply be replaced by the trivial lower
bound zero. All parameters used below have positive factors.

Thus a valid uniform free-module error is

    η_s=2s(s+1)sum_l q_l²/a_l.                             (1)

Let δ_p and θ_p be the exact universal scalar deficit and padding upper
rank from the amplifier theorem. Then

    ρ/N <= 1−(1−η_m)δ_p,
    τ/N <= θ_p+(10−θ_p)η_(5m).                            (2)

The generic conditions required for the free-module injections are finite
intersections of nonempty open conditions. Their ranks are used only to
prove upper bounds; finite-field evaluations need not attain those generic
ranks for the upper bounds to remain valid.

## 3. Actual curve and degree

In each V_l use a decomposable q_l-form curve spanning Λ^(q_l)V_l, of degree
D_l given in `efficient_curve.md`. Substitute successively separated powers
of t into these curves, using strides product_(h<l)(D_h+1). Multiplication
of the resulting coordinate polynomials embeds their tensor product into
polynomials of degree less than product_l(D_l+1): this follows directly
from uniqueness of mixed-radix monomial exponents. The product curve
therefore spans the full Z, not a correlated subspace of it.

Adding the F factor by the same interval separation gives a spanning
curve for T of degree at most

    m product_l(D_l+1)−1.                                (3)

Its actual rank is

    r=binom(m−1,p) product_l binom(2a_l,a_l),
    R:=r/N=[(p+1)/m] product_l product_(j=1)^(q_l)
                                      (a_l+j)/(2a_l+j).   (4)

The universal marked-gate inequality γ<=ρ+r now gives

    γ/N <= G:=1−(1−η_m)δ_p+R.                            (5)

Equations (1), (2), and (5) are exact finite bounds.

## 4. Odd products of central vector-Koszul testers

The particularly simple choice q_l=1 for every l uses an odd number Q=t
of blocks. The coefficient space is tensor_l V_l, and the whole amplified
tester is a tensor product of Q+1 ordinary central exterior testers.
For equal a_l=A,

    η_s=2s(s+1)Q/A,
    R=[(p+1)/m][(A+1)/(2A+1)]^Q,
    degree <= m(2A+1)^Q−1.                               (6)

The degree in (6) is optimal for this full coefficient space: its dimension
is m(2A+1)^Q, and any spanning polynomial curve has degree at least that
dimension minus one. The curve is simply the tensor product of ordinary
rational normal curves, with mixed-radix parameter substitutions.

At the same leading free-module error as a single q=Q form block, A is
approximately a/Q. Compared with the efficient single-block curve, the
leading degree improves by the factor Q^Q/Q!. This is about 26 for Q=5
and 163 for Q=7. No restriction of the coefficient span is involved.

## 5. Exact real balancing under a fixed degree budget

For the all-vector family, balancing the block dimensions is favorable for
both terms in the finite upper bounds. Set x_l=log n_l, so fixing the degree
product fixes sum_l x_l. Then

    1/a_l = 2/(exp(x_l)−1),
    log[(a_l+1)/(2a_l+1)] = −log 2 + log(1+exp(−x_l)).

Both functions of x_l are strictly convex for x_l>0. Their second derivatives
are respectively

    2 exp(x)(exp(x)+1)/(exp(x)−1)^3,
    exp(x)/(exp(x)+1)^2.

Jensen's inequality shows that equal real n_l simultaneously minimizes
sum_l1/a_l and the curve-rank product at fixed product_l n_l. Consequently
it minimizes both G and U=θ_p+(10−θ_p)η_(5m), when θ_p<10.

This is an exact statement for real dimensions in the optimization bound.
Actual dimensions must be odd integers. Equal or nearby odd integers give
the natural discrete approximations, but this note does not assert a complete
integer optimizer for every arbitrary degree cap or leftover product budget.

## 6. Finite degree-admissible certificates

`multigraded_bounds.py` computes the following exact rational certificates.
The decimals below are rounded outward, and the corresponding JSON retains
all exact fractions.

| c | p | Q | A | upper γ/N | upper τ/N | upper joint margin | curve-degree bits |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 50 | 5 | 2,725,937,091 | 0.936973730627 | 6.083667166266 | −0.001103578696 | 169 |
| 4 | 200 | 5 | 43,436,761,048 | 0.975895316437 | 6.023736012286 | −0.001474685112 | 191 |
| 5 | 300 | 5 | 3,201,179,860,736 | 0.983145190005 | 6.013472595631 | −0.000056261828 | 222 |
| 101/20 | 326 | 5 | 31,623,961,225,491 | 0.984461101203 | 6.012306693677 | −0.000006792121 | 239 |

All four degrees are below 2^240 and hence far below a prime of the
256-bit scale. The c=5 example has a 222-bit degree bound, improving the
234-bit original curve and the 227-bit efficient single-form curve. The
last row was independently optimized and recorded by the quantitative-
interface agent in `finite_tensor_505_certificate.json`; it certifies
failure at c=101/20=5.05 with a 239-bit curve degree. Its exact necessary
ratio lower bound exceeds 5.050551904623.

The same log includes a c=6 example with a 267-bit degree bound. It does
**not** meet the 256-bit field constraint and is not presented as an
admissible finite-field certificate. This distinguishes the formal growing-
field obstruction from the explicitly degree-admissible examples.

All computations use exact rational arithmetic and fixed-size determinant
formulas. No matrix of the astronomical ambient tester dimension is built.

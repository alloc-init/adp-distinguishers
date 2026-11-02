# Independent audit of the rectangular Schur-sector construction

2 November 2026. Line-by-line review of
`../../third_pass/odd_wedge_amplification/rectangular_schur_family.md`.
No substantive gap was found. Its sufficient characteristic and curve-degree
conditions are valid. This audit does not supply an optimized amplified
example within the newly imposed matrix-size ceiling.

## Characteristic and exterior Cauchy

The assertion that polynomial degree below the characteristic suffices for
semisimplicity is justified here. Work over an algebraic closure of the base
field. For a homogeneous polynomial degree d<ell, Maschke's theorem makes
F[S_d] semisimple. Schur-Weyl duality identifies its tensor-power centralizer
with the Schur algebra, which is then a product of matrix algebras.
Consequently the degree-d polynomial representation category is semisimple.
In particular, the nonzero Schur modules of degree d are simple.

This argument applies for every d<=nQ under ell>nQ, independently to both
GL(V) and GL(W). Exterior Cauchy decomposition follows in the same range
by the ordinary Young projectors, whose factorial denominators are
invertible. Thus taking the SL(W)-invariant sector gives exactly

    direct_sum_(k=0)^n S_(Q^k)V tensor det(W)^k.

The determinant degree is essential: this is the invariant sector under
the algebraic group SL(W), and the polynomial GL(W) representations in
question are semisimple. No assertion that arbitrary rational
representations of a reductive group are semisimple in characteristic ell
is needed.

A primary reference for the positive-characteristic double centralizer is
Stephen Doty, *Schur-Weyl duality in positive characteristic*, Theorem 1,
[arXiv:math/0610591](https://arxiv.org/abs/math/0610591).
The paper was downloaded to
`literature/doty_2008_schur_weyl_positive_characteristic.pdf`.
The semisimplicity deduction above is included explicitly rather than
requiring a modular version of a characteristic-zero theorem.

## Multiplication and noncommutative rank

The coefficient element

    alpha(v)=wedge_(j=1)^Q (v tensor w_j)

is SL(W)-invariant and corresponds to v^Q up to one common nonzero
normalization. It has odd exterior degree. Its coefficients therefore
anticommute and square to zero. Multiplying the invariant wedge filling
k complete V-rows by alpha(e_(k+1)) fills one additional row and is nonzero.
This proves that every stage is the nonzero horizontal-Q-strip Pieri map.

The source and target at every stage are simple GL(V) modules. The
invariant maximizer-of-shrinkage proof therefore gives the full possible
nc rank at every stage. The central pair has equal dimension by rectangle
complementation. Amplification by the central vector-Koszul factor preserves
source and target irreducibility under the product group. There is no
uncertified assumption about a representation multiplicity map in this
argument.

## The actual marked rank

For V=Fv direct_sum V', split the exterior algebra by occupancy in
Fv tensor W. Multiplication by alpha(v) kills every positive occupancy and
is injective on occupancy zero. The SL(W)-invariant source at occupancy
zero is precisely S_(Q^a)V'. Hence

    rank R(v^Q)=dim S_(Q^a) F^(2a).

The hook-content ratio is

    rank R(v^Q)/dim S_(Q^a) F^(2a+1)
      = product_(j=1)^Q (a+j)/(2a+j).

The curve's marks are pure powers, and the full coefficient space remains
Sym^Q V. The rank at a generic coefficient is not substituted for the
rank at a curve mark.

## Dimension ratio and finite errors

For D_k=dim S_(Q^k)F^(2a+1), direct cancellation in the Weyl formula gives

    D_(a-j)/D_a
      = product_(h=0)^(Q-1) product_(i=0)^(j-1)
                    (a+h-i)/(a+h+i+2).

Each factor loss is at most (2i+2)/a, yielding
D_(a-j)/D_a >= 1-Qj(j+1)/a. Also

    D_(k+1)/D_k=product_(h=0)^(Q-1) (2a+1-k+h)/(k+1+h),

so the dimensions are symmetric and unimodal with aligned maxima at
k=a,a+1. The endpoint product-rank argument and weighted finite-error
bounds therefore apply with A=Q/a, as stated in the original note.

## The interpolation curve

The weak-composition vectors have coordinate sum Q, which is nonzero.
Restricting homogeneous degree-Q polynomials to that affine hyperplane
is an isomorphism onto polynomials of degree at most Q in n-1 coordinates:
homogenize with the nonzero linear form (sum x_i)/Q for the inverse.
The lower-set integer grid is unisolvent in the multivariate falling
factorial basis. In total-degree order, its evaluation matrix is triangular,
with diagonal entries product beta_i!, all nonzero for ell>Q.
Thus the M=binom(n+Q-1,Q) pure powers are independent.

The Lagrange nodes 0,...,M-1 are distinct when ell>M-1. Interpolating the
underlying vectors and then taking the Qth power gives degree at most
Q(M-1), while every mark remains a pure power. The tensor-factor interval
separation has degree bound m[Q(M-1)+1]-1 and preserves coefficient span.
The final condition ell>D implies the required interpolation and
field-value span conditions. No small exceptional prime is left implicit.

## Scope

The original construction and formulas may now be treated as independently
reviewed. Their large-parameter asymptotic interpretation remains separate
from a useful finite example with matrix dimension at most 2^64.
`diagonal_product_witness.md` and the accompanying exact scan address
one finite witness mechanism for that latter question.

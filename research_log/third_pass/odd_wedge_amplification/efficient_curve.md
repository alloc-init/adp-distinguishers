# An asymptotically optimal degree for a decomposable spanning curve

2 November 2026. Explicit construction over every characteristic.

Let n>=q>=1, c=2q−2, and use a basis e_0,...,e_(n−1). For j=1,...,q put

    v_j(t)=sum_(i=0)^(n−1) t^[binom(i+c,j)−binom(c,j)] e_i,
    φ(t)=v_1(t) wedge ... wedge v_q(t).

All exponents are nonnegative integers. The Plücker coordinates of φ(t)
are linearly independent over every field. Thus the coefficient span is
all of Λ^qV, while φ(t) is generically nonzero and decomposable. Its degree
is exactly

    D(n,q)=binom(n+2q−2,q)−1−sum_(j=1)^q binom(2q−2,j).    (1)

For fixed q and n→infinity,

    D(n,q) ~ binom(n,q).

Every polynomial curve whose coordinates span Λ^qV has degree at least
binom(n,q)−1, so this construction is asymptotically degree-optimal. It
improves the earlier base-n encoding degree bound n^q−1 by a factor
asymptotic to q!.

## Proof by the unique leading term of each minor

Write w_j(i)=binom(i+c,j)−binom(c,j). For 1<=j<q,

    [w_(j+1)(i+1)−w_(j+1)(i)]−[w_j(i+1)−w_j(i)]
      =binom(i+c,j)−binom(i+c,j−1)>0.                       (2)

Indeed i+c>=2q−2>=2j, and the ratio of the two binomial coefficients is
(i+c−j+1)/j>1. Hence the exponent array has strictly increasing differences: assigning a
larger column to a larger row strictly increases the total exponent when
an inversion is removed.

For ordered column indices i_1<...<i_q, the determinant of that q×q minor
therefore has one unique highest-degree term, namely the identity
permutation. Its leading coefficient is +1 and its degree is

    sum_(j=1)^q binom(i_j+c,j)−sum_(j=1)^q binom(c,j).       (3)

These degrees are distinct for different q-subsets. This is the standard
combinatorial-number-system uniqueness: for a strictly increasing list
I_1<...<I_q, the integer sum_j binom(I_j,j) uniquely determines that list.
For completeness, fixing I_q=s places this integer between binom(s,q) and
binom(s+1,q)−1, because the maximum lower-index contribution is
binom(s,q−1)−1. The intervals are disjoint, and induction recovers the
remaining indices.

Thus all Plücker-coordinate polynomials have different degrees and nonzero
leading coefficients. They are linearly independent in every characteristic.
The largest degree occurs at i_j=n−q+j−1. The hockey-stick identity gives

    sum_(j=1)^q binom(n−q+c+j−1,j)=binom(n+c,q)−1,

which proves (1). No coefficient division, Wronskian argument, or exclusion
of small characteristics is used.

## Use in the amplified family

Let m=2p+1 and put L=D(n,q)+1. The curve

    f(t)=sum_(i=0)^(m−1)t^(iL)f_i,
    f(t) tensor φ(t)

spans F tensor Λ^qV: the different F coordinates occupy disjoint degree
intervals, and within each interval the Plücker coordinates are independent.
Its degree is at most

    m[D(n,q)+1]−1.                                         (4)

Its matrix rank is exactly the same as for the earlier curve,
binom(m−1,p)binom(n−q,a); the entire rank and padding analysis is unchanged.
Only the explicit degree bound improves.

If the finite field has more than the degree in (4) elements, evaluating
this polynomial curve at sufficiently many distinct field points spans
its coefficient space by Vandermonde interpolation. The upper bounds on
scalar and padding ranks do not require generic-rank attainment over the
finite base field; its actual ranks can only be smaller than the algebraic
generic upper bounds.

`efficient_curve_check.py` checks every permutation in every q-column
minor for n<=10,q<=5, confirming the unique leading assignment and distinct
minor degrees, and compares the maximum with (1). This is an arithmetic
check of the proof, not the basis for extending the claim beyond the checked
range. The same script records the improved degree for the finite amplifier
certificates.

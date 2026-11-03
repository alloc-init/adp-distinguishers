# Independent audit of odd-form amplification and finite degree bounds

2 November 2026. The quantitative-interface agent independently checked
the actual GL6 map, its Kostant weights, the hook-content normalization,
and all retained finite certificates. No substantive gap was found.
The finite c=3,4,5 examples satisfy the user's degree-below-characteristic
condition; the unrestricted asymptotic statement allows the field size to
grow with the selected tester.

## Actual map and fixed GL1 weight

The universal padding operator is

    sum_(i,j) e_i wedge tensor f_j wedge tensor z_ij wedge,
    z_ij in E* tensor F*.

Apply particle-hole duality only to its5m odd z-variables. Their creation
operators become contractions, while f_j remains a creation operator.
Their product is the matrix unit E_(0,i) on

    Lambda((C row_0 direct-sum E) tensor F).

The possible basis signs are removed by conjugating the homogeneous
components; on a fixed total exterior-degree summand they are common
cochain-degree signs. Thus this is the actual Chevalley-Eilenberg complex
for the upper abelian parabolic nilradical, not merely a representation
with the same dimensions.

At cochain degree j the row_0 occupancy is p-2+j. The dual nilradical
cochain generator has GL1 weight-1. Hence the fixed total GL1 weight is
p-2. The determinant twist from particle-hole duality is a GL5/F twist;
it does not alter this GL1 weight.

Kostant's length-j coset representative moves the(j+1)-st entry of
lambda+rho to the first position. Subtracting rho gives

    GL1 weight lambda_(j+1)-j,
    GL5 weight(lambda_1+1,...,lambda_j+1,
               lambda_(j+2),...,lambda_6).

Therefore lambda_(j+1)=p+j-2 is precisely the correct summation condition
for H_j. In particular the j=0 condition is the highest-weight condition,
which independently fixes the orientation of the nilradical.

## Exact correspondence with the previous finite determinant

Put m=2p+1, h=m+1, L=m+5, M=p+3. In particle coordinates,

    z_i=lambda_i+6-i,

the selected entry is exactly M. Deleting it leaves the five coordinates

    y_i=mu_i+5-i.

The correct partition to compare with the earlier plateau correction is
beta=(h-mu_5,...,h-mu_1), the rectangle complement of mu. This distinction
matters: mu itself has5-j coordinates below the earlier thresholds, while
beta has exactly j. Complementation preserves the two Schur dimensions
and the absolute product of the five centered coordinates.

The dual Cauchy hook formula yields

    dim S_(lambda') C^m
       =[m!/(M!)^2] dim S_(mu') C^(m+1)
                         product_i |y_i-M|.

One independent normalization check uses the joint weights

dim S_lambda C^r dim S_(lambda') C^s
    =constant·Delta(z)^2 product_i binom(r+s-1,z_i).

Taking the ratio for(r,s)=(6,m) and(5,m+1), then using the Weyl ratio
between S_lambda C6 and S_mu C5, gives the insertion factor
binom(L,M)/(5! binom(L,5))=m!/(M!)^2. This agrees with the direct hook
cancellation in `amplification_derivation.md`.

After normalization by binom(m,p)2^(5m), the prefactor is exactly

    m!/[binom(m,p)(p+3)!^2 2^(5m)]
      =(p+1)/[2^(10p+5)((p+1)(p+2)(p+3))^2].

Thus the old correction formula is an exact identity, not an extrapolation
from the numerical matches. Its O(p^(-5/2)) moment estimate applies to
the actual amplified differential. The Euler part is6+4/p+O(p^(-2)),
which proves the claimed unbounded formal necessary ratios.

## Finite error checked independently

For s forms and every shift0<=j<=s, the degree sequence of the s product
stages lies on the q-spaced binomial grid with maximum
B=binom(2a+q,a). Both endpoints are at least
L_s=binom(2a+q,a-sq). Unimodality gives the Sylvester numerator at least
2L_s-B, including the monotone cases.

The exact ratio satisfies

    L_s/B=product_(i=0)^(sq-1)(a-i)/(a+q+i+1)
         >=1-s(s+1)q^2/a.

Indeed the sum of the factor losses is at most
sum_i(q+2i+1)/a=s(s+1)q^2/a. This yields the uniform
eta_s=2s(s+1)q^2/a, with no large-binomial approximation.

For scalar rank the dimension-only canonical kernel lower bound is
binom(m,p)^2. For padding the exact canonical kernel is
(10-theta_p)binom(m,p)2^(5m). Retaining those kernel counts gives exactly

    G=1-(1-eta_m)delta_p+R,
    U=theta_p+(10-theta_p)eta_(5m),

where R is the exact displayed product for the normalized curve rank.
The coefficient10-theta_p is therefore justified, rather than merely10.

## Positive characteristic and degree admissibility

All internal free-module matrices have integer entries0,+1,-1. Reduction
modulo a prime cannot increase their ranks. It can only enlarge their
kernels, which is favorable for the upper bounds G,U. Thus the auxiliary
characteristic-zero Kostant computation needs no positive-characteristic
analogue or exceptional-prime assumption in this application.

The full-nc-rank, product-rank, and socle embedding arguments already hold
in every characteristic. The explicit tensor-product curve has degree
D=(2p+1)(2a+q)^q-1. When D is smaller than the finite field size, its
coefficient span equals its rational-value span by ordinary interpolation.
This also resolves the coefficient/value-span distinction for the retained
finite examples.

The JSON in `finite_amplifier_bounds.json` was independently recomputed
using exact fractions from its p,q,a data. All normalized gate and padding
bounds, negative margins, directed decimal roundings, and degree integers
match. The preferred examples are:

    c3: p50,q5,a13629685424; degree180bits;
        certified margin<=-0.001103578694.
    c4: p200,q5,a217183805215; degree202bits;
        certified margin<=-0.001474685112.
    c5: p300,q5,a16005899303121; degree234bits;
        certified margin<=-0.000056261828.

All are below2^240, leaving at least16bits of separation from a
256-bit-scale characteristic. The additional retained p100,c4 certificate
also checks, with degree212bits. These are finite exact inequalities and
not empirical rank samples.

# Independent audit of the central-pair computation and dimension barrier

2 November 2026. Checked by the finite-odd-forms investigation independently
of the parent implementation. No substantive gap was found.

## Exact two-factor scalar and padding responses

Let m=2p+1, n=2a+1, d=binom(m,p), and B=binom(n,a). The tester has full
nc rank N=dB by product-group irreducibility.

When n>=m, the m vector coefficients of a generic scalar element are
independent. Split V into their span and an unused complement. Its exterior
algebra is the tensor product of a free exterior algebra on those m
coefficients with the complement algebra. The canonical action is wedge
by a nondegenerate symplectic 2-form on F^m direct-sum F^m. At fixed
bidegree (p,j), its rank is

    d min{binom(m,j),binom(m,j+1)}.

The whole Lefschetz injection or surjection restricts to this bidegree:
the operator raises both exterior degrees by one, so there is no competing
bidegree mapping to the same target. Summing against binom(n−m,a−j)
proves the script's exact scalar-rank formula in characteristic zero.

When n>=5m, all 5m vector coefficients appearing in the padding map are
independent. The same free-algebra decomposition gives exact padding rank

    sum_j [10d binom(5m,j)−K_j] binom(n−5m,a−j).

Here K_j is the kernel of the actual canonical padding operator, computed
by the already audited graded GL6 cohomology formula. Its middle fermion
degree is J=5m+2−|μ|. At that degree, rank-nullity across the preceding two
complex terms gives exactly

    K_J=5 binom(m,p−1)binom(5m,J−1)
        −binom(m,p−2)binom(5m,J−2)
        +H_0(J)−H_1(J)+H_2(J).

The signs, binomial shifts, and cohomology grading in the script agree with
this expression. The characteristic-zero ranks give upper bounds after
reducing the universal integer matrices. No modular Kostant theorem is
needed. The marked gate is only bounded above by ρ+r; equality is not
claimed.

I independently implemented the graded character sum in
`../finite_odd_forms/small_amplifier.py`. Its K_j vectors agree exactly with
`central_pair_bounds.py` for p=1,...,5. Their sums reproduce the independent
ungraded characteristic-zero θ_p calculation. Every one of the 70 retained
rows was recomputed, and selecting the maximum using exact rational
comparison agrees with the JSON's selected row:

    p=1, a=32,
    certified ratio=2094783554/26718134765
                   ≈0.07840306115770129.

This only describes the strength of the retained upper-response certificate;
it is not an exclusion theorem for the exact marked family.

## Nonzero full products impose an ambient-dimension barrier

For a multigraded odd coefficient of degrees q_l in factors of dimensions
n_l=2a_l+q_l, a product of s=5m coefficients has multidegree s q_l in each
factor. If it is nonzero, then n_l>=s q_l, equivalently

    a_l >= ((s−1)/2)q_l.

Put h=(s−1)/2 and Q=sum_l q_l. Monotonicity and the Vandermonde identity
give

    binom(n_l,a_l)>=binom(s q_l,h q_l)>=binom(s,h)^q_l.

The second inequality counts the subsets selecting exactly h elements
from each of q_l disjoint groups of size s. Multiplying over all factors,

    N>=binom(m,p) binom(5m,(5m−1)/2)^Q.                  (1)

Both factors increase with p, and the base of the power exceeds one.
Consequently for p>=2 and odd Q>=3, the smallest right side is

    10 binom(25,12)^3
      =1,406,323,374,040,270,000,000 > 2^64.

For p=1 and odd Q>=5, even

    3 binom(15,7)^5
      =33,102,745,181,017,565,625 > 2^64.

Thus the full s-generator free-module argument has zero top-product rank
throughout those size-restricted cases and supplies no padding kernel.
This is a barrier to that proof method. It does not imply that the actual
padding matrix has full rank or that the tested family cannot be adverse.
The p=1,Q=3 multigraded case survives (1), as does Q=1; those must be treated
separately.

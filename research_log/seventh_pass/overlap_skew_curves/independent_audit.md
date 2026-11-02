# Independent audit of the overlap-skew exclusion

2 November 2026. The construction, full nc rank, degree claims, shared-core
padding lower bound, Hankel degeneration, and complete finite exclusion
pass the audit. The exact independent screen checks all 25,159 admissible
pairs and reproduces the stated worst sufficient ratio

    2536269292270/2077290232701 = 1.2209508581630462... .

The exclusion uses only lower ranks and gamma>=rho, so it applies to every
spanning curve in the stated full coefficient space.

## Construction and nc rank

The two vectors defining P(t) are independent at t=0 and at every nonzero
t: the latter has a nonzero x_n component in u and none in v. The leading
coefficient is x_n wedge c. The rank is therefore exactly two and the
degree exactly 2n. The coefficient supports have distinct sums of the
specified coordinate weights, and every support is nonempty, including
h_n despite the vanishing c wedge c term. Thus there are exactly 2n+1
independent coefficients.

The h_0,h_n,h_(2n) restriction is indeed an Alt_3 block on y_0,c,x_n
and n-1 two-dimensional alternating blocks on x_i,y_(n-i). Those latter
blocks share h_n. In the displayed 2-by-2 blowup, eliminating the
invertible h_n block leaves the Schur complement
`E H^(-1)F-F H^(-1)E=-I_2`, up to the harmless global sign. This proves
full nc rank in every characteristic. An independent direct construction
of the blowup matrices at n=1,2,3,4 gives determinant one in each case.
The symbolic Schur-complement proof covers every n.

The degree bound for rank two rules out D<=2n-1 at odd nc rank 2n+1.
The coefficient-dimension bound similarly rules out m<=2n. Thus the two
minimality statements follow separately, with the required
below-characteristic hypothesis retained for the coefficient theorem.
The amplified monomial exponent intervals are disjoint, proving exact
coefficient dimension (2p+1)(2n+1) and exact degree one less.

## Correlated blocks give compatible lower bounds

The Alt_3 rank-open condition and the rank-open condition on the h_n
outer vectors are both nonempty conditions on one common parameter
space. Their nonzero minor polynomials have a nonzero product. This
justifies adding the alternating-core lower rank to all repeated
h_n-block lower ranks, even though the blocks are not independently
parameterized. The total minor degree is at most the relevant matrix
dimension, so simultaneous attainment exists over the stated field.

For scalar masks this gives s_p+(N-3)alpha_p; for padding masks it gives
q_p+(N-3)t_p. The separate witnesses for these two different generic
ranks need not be the same assignment. The p=1 constants are consistent:
the core is scalar-full of size nine, q_1>=54, and t_1=24. At N=3 the
padding lower bound equals 6b and rho=b, so the separate zero-ratio
branch is valid. For N>3 the same bounds give c=2/3.

## Deleting c and the Hankel degeneration

After deleting c, and reindexing x_i by i-1, the cross block has entries
h_(i+j+1), with both indices from zero to n-1. It is a full symmetric
Hankel space. The two off-diagonal blocks of its Koszul amplification
are the same matrix up to sign, so the retained submatrix has twice
that matrix's rank. This proves the factor two in the scalar lower
bound directly, without requiring an unjustified independence of the
two off-diagonal blocks.

For a partition into consecutive index intervals, choose row/column
weights from a convex piecewise-affine function, affine on each interval
and with strict slope changes outside it. At every midpoint in an
interval, the minimum sum of two weights occurs exactly on pairs inside
that interval. This includes endpoint midpoints. Anti-diagonals whose
midpoints fall in gaps may be set to zero. The remaining anti-diagonal
index ranges are disjoint, so the limit contains independently
parameterized Hankel blocks of the desired sizes.

The degeneration therefore supplies a scalar lower bound. A finite
coefficient field causes no problem: the resulting nonzero minor in the
original coefficient variables has degree at most the tester dimension,
well below the field size. No mark is carried through this degeneration,
and none needs to be: the final argument uses gamma>=rho for every mark.

## Profile calculations and characteristic transfer

The weight conventions in both helpers are correct. For Hankel entries
u+v=k, columns have weight sum(I)+v and rows sum(J)-u. For overlap entries
u+v=n+k, add n to the latter expression. Thus each matrix is an actual
direct sum of the listed weight blocks.

Exterior perfect pairings transpose grade j to grade t-1-j, where t is
the number of independent outer directions. All factor coefficients are
uniformly symmetric or uniformly skew-symmetric, giving the stated
rank reflection. Independent outer vectors form one dense GL_m orbit;
unused directions give exactly the binomial convolution used in the scan.

This audit reran H_2,H_3,H_4 and the overlap R_5,R_7 profiles. All agree
with the retained data. The H_5 and R_9,R_11 source construction, weight
splitting, duality, and pivot metadata were inspected without repeating
the larger R_11 elimination. The retained H_3,H_4,H_5 pivot numerators
and denominators are units; overlap maxima are 2,2,3,5. The usual
induction on exact elimination denominators shows these ranks persist
above the indicated small primes. The sixth-pass q_p witnesses retain
their stronger characteristic requirement above 2^250.

## Independent cap enumeration and dynamic programming

The independent runner uses a coin-first unbounded knapsack order,
rather than the incoming-partition recurrence of the primary runner.
For H_s it reconstructs the proved full-possible local profile as
`min{s binom(2s-1,j),s binom(2s-1,j+1)}`. It separately checks the
other local overlap ranks and the alternating-core bound.

The outer loop continues until the smallest factor size three fails a
cap, giving p=1,...,32. The n loop checks the original two inequalities
directly, avoiding reliance on the same floor-expression implementation.
It reproduces all per-p counts, the total 25,159 cases, and the worst
case p=31,n=6,N=13:

    b=11912056916126838471,
    coefficient slots=819,
    R=8024137434331325776,
    Q=84209691098677010340.

At this case the winning scalar witness comes from the Hankel partition
6=1+5; the core-and-pairs scalar bound is smaller. Every nonspecial case
has Q>6b. The joint inequality at the stated ratio therefore follows
from gamma>=rho>=R and tau>=Q, and remains valid at the larger supplied
ratio. This is a sufficient-ratio exclusion, not a claimed necessary
ratio of the displayed curve.

The optional exact gate profile for the generic t=1 mark is compatible
with the exterior duality and binomial convolution, yielding 186 and
638 at p=3,4. The boundary mark t=0 is correctly kept separate. That
optional profile is not needed by the all-curve proof.

## Reproduction

    python3 research_log/seventh_pass/overlap_skew_curves/independent_checks.py

This exact independent enumeration takes under a second. Its output,
small-profile reruns, and unit-determinant checks are retained in
[independent_checks.json](independent_checks.json). No additional
package or large matrix computation was needed.

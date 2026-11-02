# Independent audit of primitive factors with complementary Koszul pairs

2 November 2026. The full-nc construction, actual spanning curve, rank
inequalities, exact primitive-padding calculation, and final finite screen
pass this audit. A separate implementation reconstructs all small active
padding matrices using bit masks and a different rational row elimination.
It reproduces all seven primitive profiles, the additional seven-direction
three-site profile, and all 1,337 finite rows. The final screen excludes
all 1,337 cases, with sufficient constant `126511/104600`, approximately
1.2094741874. The base padding screen left 22 cases; the independently
checked three-site gain closes all of them.

The 1,337-case screen uses the explicitly stated nontrivial paired range
`a>=1`. The case `a=0`, whose paired factor is a full matrix space, has
now been separately proved excluded for all 231 capped endpoint pairs.
That argument is audited below; it does not assume that the older
ordinary-Koszul full-scalar theorem covers a primitive outer factor.

## Full nc rank and the preceding differential

Write the primitive factor as

    A=Lambda(V)/(omega), dim V=N,
    alpha=(d^2+d-2)/2, N=(d+1)^2-3,
    B0=P(N,alpha)=P(N,alpha+1), r0=P(N-1,alpha).

The balanced primitive vector map has nc rank B0. For even N this follows
from irreducibility under the symplectic group. For odd N, split off its
one-dimensional radical; the source has two irreducible summands with
distinct radical weights. The radical vector gives an identity between
the equal primitive-degree summands, and the two other vector arrows
span the remaining target summands. The canonical maximum-defect source
subspace must be a sum of these summands, and none is shrunk. The same
two-summand argument proves full column nc rank for the preceding map.
These are the arguments retained in the adjacent balanced-product note;
they do not assume an odd-dimensional primitive module is irreducible.

For the complementary ordinary pair, let `b=n-a-1`. Multiplication by
`Omega=sum_i x_i y_i` is an isomorphism from total exterior degree `n-1`
to `n+1`. It preserves the shift in the two exterior degrees, hence its
restriction from bidegree `(a,b)` to `(a+1,b+1)` is an isomorphism of
size `L=binom(n,a)binom(n,a+1)`. From bidegree `(a-1,b-1)` it is injective
by the same Lefschetz theorem below the middle degree.

Tensor the primitive nc witness with this ordinary invertible matrix.
This proves full nc rank `B=B0 L`. Tensoring the preceding column-full
nc witness with the preceding injective ordinary map likewise proves
the preceding nc rank

    P(N,alpha-1) binom(n,a-1) binom(n,b-1).

It would be incorrect to obtain B by separately tensoring rectangular
ordinary nc ranks. The invertible paired coefficient Omega supplies the
needed square witness instead.

## Actual curve and its degree

All three coefficient maps are injective, so the full tensor coefficient
space has dimension exactly `m=N n^2`. With mixed-radix exponents, take
the three vector curves with coordinates

    t^i, t^(N j), t^(N n k),
    0<=i<N, 0<=j,k<n.

Every exponent from 0 through m-1 occurs once, with a distinct tensor
basis coefficient. This gives a single actual curve of degree exactly
m-1 and full formal coefficient span, the minimum degree possible for
that full space. In odd N, put the radical vector in coordinate zero of
the first curve. Its radical coefficient stays one. All three vector
factors consequently remain on the rank orbits used in the formula

    r=r0 binom(n-1,a)^2.

For every full spanning curve, the generic marked coefficient can be
degenerated to the same pure orbit. In even N, project the two ordinary
coefficient factors to obtain a nonzero primitive vector and use
symplectic transitivity. In odd N, first choose ordinary projections for
which the primitive vector has nonzero radical coordinate. Such choices
exist generically along a full spanning curve: otherwise its entire
coefficient span would lie in the proper subspace with zero radical
projection. The relation-preserving group then moves that vector to the
radical direction. A mark lying entirely in the symplectic support need
not admit this degeneration; no assertion about every such individual
mark is needed for the full spanning-curve claim.

## Two-free-coordinate product gate

Degenerate the primitive relation so that two chosen coordinates e1,e2
are free, preserving the relevant source and target Hilbert dimensions.
This is allowed because d>=2, with the parity-adjusting passive coordinate
handled by the spectator Hilbert function. Set the mark to `e1 tensor Q`,
where Q is the pure paired mark of rank `rpair=binom(n-1,a)^2`. Choose
a mask `e1 tensor X+e2 tensor Y`, with Y an invertible paired coefficient.

On active exterior degree zero, the triangular gate has rank `L+rpair`:
Y forces the lower input to zero in the kernel, and the remaining upper
kernel is exactly ker Q. On active degree one, the top target is filled
by Y and the lower target has rank rpair, again giving `L+rpair`. The
degree-two source maps to zero. Spectator multiplicities sum to

    H_alpha+H_(alpha-1)=P(N-1,alpha)=r0.

Thus the specialized gate has rank `r0(L+rpair)`. Flatness and lower
semicontinuity give the claimed lower bound at the original generic
pure mark. The coefficient-orbit argument above extends this lower bound
to generic marks of every full spanning curve.

## Why the diagonal gate lower bound is valid here

The formula `gate_diagonal_lower=diagonal_scalar+r` needs a separate
argument: the general inequality with this shape is an upper bound.
Here choose the actual mark as the first diagonal site volume theta1,
and the specialized mask as `Y=sum_i c_i theta_i`, with nonzero generic
coefficients. The three-factor site volumes are odd and anticommute.

Fix all spectator basis choices and all partially occupied sites. The
remaining k sites are empty or full, giving an ordinary exterior module
`Lambda(F^k)`. If the marked site is one of these active sites, P is
multiplication by one exterior generator. In adjacent degrees,

    ker(P_j)=im(P_(j-1)),  Y P=-P Y.

Therefore `Y(ker P_j)` lies in `im P_j`; the gate residual
`ker P_j -> coker P_j` vanishes. Its gate rank is `2 rank P_j`.
Because Y is a nonzero exterior vector on the same k-site block, it has
the same rank as P_j. This block therefore contributes
`rank Y+rank P_j`. If the marked site is partial, P is zero and its gate
rank is just rank Y. These observations include the endpoint grades.
Summing all blocks gives the exact specialized equality

    gamma_special=scalar_diagonal+rank(P_special).

The free-coordinate degeneration retains `rank(P_special)=r`: after
removing the marked primitive coordinate, multiplication by the remaining
quadratic relation is still injective in the degrees needed for the
Hilbert number `P(N-1,alpha)`. The ordinary two factor ranks do not change.
Consequently lower semicontinuity proves

    gamma_original >= scalar_diagonal+r.

This does not reverse the general gate inequality or assume generic
equality for the original tester.

## Scalar and cubic-kernel upper bounds

All coefficient operators have odd total exterior degree three, so
their squares vanish in the graded quotient. Thus the image of the
preceding generic scalar differential lies in the central kernel. The
preceding full nc rank gives the standard strict half-nc scalar lower
bound; the common-site degeneration supplies a second scalar lower
bound. Taking their maximum Lprev yields

    rho<=B-Lprev, gamma<=B-Lprev+r.

The cubic padding map is the universal 50-generator map for odd
coefficients, with source `F^50 tensor M_(-3)`. Its image lies in the
padding kernel identically. At a common-site degeneration, the retained
exterior local profiles compute its image rank. Hence the specialized
image rank J is a lower bound for the generic kernel dimension, giving
`tau<=10B-J`. This uses a polynomial kernel identity, not an upper bound
deduced from a low sampled padding rank.

The code keeps two flatness requirements distinct. Central scalar and
padding lower bounds use at most d free primitive coordinates. The
preceding differential and cubic kernel map, which end at the central
source rather than its target, may use at most d+2. Parity is corrected
by a passive free coordinate only when that extra coordinate still fits
the applicable limit. Ordinary factors need no relation degeneration;
their spectator multiplicities are ordinary binomial coefficients.

## Exact primitive padding through spectator Lefschetz strings

This is the decisive new strengthening. For five generic coefficient
vectors, the symplectic group together with change of padding-color
basis reduces to a six-dimensional active symplectic space when N is
even. The five vectors span a rank-four hyperplane there. When N is odd,
the active space consists of a four-dimensional symplectic space plus
the radical, and all five basis vectors are coefficients. In both cases
the complementary spectator space has even dimension M.

The spectator exterior algebra decomposes into Lefschetz strings starting
in degree j, with multiplicity P(M,j), and string length
`s=M/2-j+1`. A string is the module `F[L]/L^s` with generator degree j.
In the full quotient the relation is `L+omega_active=0`, so that string
becomes exactly

    Lambda(active)/(omega_active^s), shifted by j.

Multiplication by the five active vectors respects this direct sum.
Thus padding rank is the sum of the small active ranks at degree
`alpha-j`, multiplied by P(M,j). There is no generic-maximal-rank
assumption about a large quotient map.

The local code computes the quotient rank as

    rank([target relations, ordinary padding])-rank(target relations).

Source relations need not be subtracted: multiplication preserves their
ideal and they already map into target relations. The seven retained
profiles were independently reconstructed by `independent_checks.py`
using bit-mask wedges and row elimination, with all entries agreeing.
The source and target dimensions from the Lefschetz decomposition also
reproduce B0 for every d=2,...,7. Exact primitive padding values are

    126, 8330, 2526200, 3453726000,
    20313575060660, 502218094157088680.

All local pivot numerators are at most six. The spectator Lefschetz
decomposition uses only small positive integer divisors in this range.
The exact ranks therefore hold in every intended characteristic.
Tensoring the padding witness with the invertible paired coefficient
gives `tau_product>=L tau_primitive`.

An earlier draft substituted a scalar lower bound into the full hybrid
padding expression. That expression decreases below scalar rank `2B/3`,
so the substitution was not generally valid. It was inactive and has
been removed; the final screen uses the valid product and diagonal
padding lower bounds and `tau>=6 scalar_lower`.

## Finite coverage, outcome, and the cubic-method limit

The script exhausts d=2,...,7, n>=3, and
`1<=a<=floor((n-1)/2)` under `N n^2<=30000` and `B0 L<=2^64`.
Interchanging the ordinary factors covers the omitted a>b orderings.
The next primitive factor, d=8, already exceeds the matrix cap by itself,
and the balanced dimensions increase thereafter. The coefficient cap
implies n<=70, allowing an independent brute enumeration of this stated
domain. It agrees with all 1,337 parameter rows.

Before the seven-direction improvement, the outcomes were 1,315 exclusions,
1,278 certified gate deficits, and 22 unresolved cases. All those base
survivors have d=6, primitive N=46:

- a=1, n=12,...,25;
- a=2, n=18,...,25.

Every base survivor has zero cubic source because `binom(n,a-3)=0`.
For the entire screen one can make a stronger limitation statement.
Let C be the cubic source dimension and G the already proved gate lower
bound. Any padding upper certificate using only this cubic map has
`J<=C`, and every valid gate upper certificate must be at least G.
Therefore its necessary-ratio certificate is at most

    4 max(0,B-G)/(4B-C).

All denominators are positive. Exact enumeration gives maximum
`36179/66320`, approximately 0.5455, over the full screen. On the 22-case
frontier the maximum is `25773/58750`, approximately 0.4387. These are
ceilings on this proof method, not lower bounds on actual padding rank.
Additional relations or stronger independent response arguments are
needed to improve those upper certificates. The independent padding lower
bound below instead settles these cases by exclusion.

## The seven-direction gain and final exclusion

The additional witness uses a three-site Boolean replacement module
and seven primitive vectors `v_(i,c)=e_(i+c)`. Its site operators commute;
there is consequently no exterior sign from ordering the Boolean site
subset. The exterior signs from padding color and primitive degree are
both present. The conserved weight increments cancel exactly:
`(c-2)+(i-1)+(3-i-c)=0`. The independent bit-mask implementation checks
every target weight and uses a separate rational row elimination. It
reproduces the full local profile

    [30,210,630,1028,630,210,30,0].

The author's saved nonzero-minor norm bounds are below `2^202` after
squaring, so these lower ranks hold in all intended characteristics.
For the active symplectic eight-space, the relation consists of the
four displayed disjoint pairs. At degree one the independent quotient
calculation reproduces rank240. The relation columns have distinct
padding/site labels and are independent; subtracting their rank30 is
therefore valid over every field. No sampled upper rank is needed.

For the 38-dimensional spectator, a primitive degree-j string has length
`20-j`. Put k=20-j at the desired total degree20. The active quotient is
by `omega_active^k`: only k=1 can affect source or target, since for
k>=2 its degree2k exceeds the target degree k+1. Thus the ordinary
seven-direction profile convolves with the unused eighth coordinate,
with its degree-one entry replaced by the checked quotient rank240.
Its degree-zero entry is unused because spectator degree20 does not
occur. The independent convolution gives

    X3>=64253400657180,
    Delta=X3-3 tau_primitive=3312675475200.

The six-direction obstruction in the supplemental note is also sound:
the generic six-space is symplectic, no local relation is present in
the relevant degrees, and the sum of rectangular dimension bounds is
exactly `3 tau_primitive`. The parameter space of coefficient tuples of
span at most six is irreducible, so a special tuple cannot exceed its
generic maximum. This is a dimension obstruction, not a modular upper
rank inference.

To transfer the gain, fix k=2h+3 active paired sites and assign the last
2h sites a common coefficient block. Their diagonal sl2 representation
has `Cat_h` trivial middle summands. Each carries the improved three-site
rank X3. The complement is invariant. If all coefficient blocks are
further identified, its central Boolean raising map is invertible:
the middle weight transition is from -1 to +1 on odd sl2 representations,
and every nonzero raising factor is smaller than the characteristic.
It therefore retains baseline primitive padding times its dimension.
The lower-rank opens for the trivial and complementary summands intersect
in their shared coefficient parameter space. This proves the gain

    binom(k,(k-1)/2) tau_primitive + Cat_h Delta.

Each full paired occupancy block may use a different specialization to
establish its nonempty rank-open condition. The finitely many conditions
again intersect in the common site-coefficient parameter space. This
justifies summing the Catalan-weighted gains despite shared mask variables.

The strengthened screen reproduces all 1,337 rows exactly and has no
survivors. Its largest sufficient ratio is `126511/104600`; among the
former 22 cases it is `538379952/466980125`. These are sufficient
exclusion constants, not adverse-ratio certificates. The improvement
changes only padding, so the audited generic-spanning-curve gate scope
is retained.

## The separately completed full-matrix endpoint

The endpoint proof at [matrix_endpoint.md](matrix_endpoint.md) is valid.
The coefficient map of `T_d tensor Mat_n` is injective, its nc rank is
`n B0`, and the mixed-radix pure curve has degree `N n^2-1` and rank r0.
These follow from the same tensor and coefficient-span arguments above.

The independent bit-mask construction reproduces the two-by-two active
wedge blowup profile `[2,8,8,2]` on a symplectic four-space. Adjoining
the two symplectic relation columns at active degree one retains rank8.
The original exact certificate has unit pivots, so these local lower
certificates hold in every characteristic.

The spectator string calculation is consistent in both parities.
For even N its relation exponent is `k+(d-2)/2`. For odd N, write the
spectator as a symplectic space plus its radical, with occupancy epsilon;
the exponent is `k+(d-3)/2+epsilon`. The only nontrivial quotient affecting
the four local ranks is the certified degree-one, exponent-one case
at d=2 or3. An apparent exponent-zero case has an out-of-range spectator
primitive degree and does not occur. In odd dimension the two occupancy
contributions combine by Pascal's identity into P(N-4,j). The independent
check computes the two occupancies separately and confirms the compact
formula for each d:

    R2=sum_k [2,8,8,2]_k P(N-4,alpha-k).

A mark in one matrix corner contributes gate rank2r0. On the remaining
matrix coordinates, block-diagonal two-by-two scalar witnesses and an
optional one-by-one witness contribute their scalar ranks because their
marks are zero. This proves the corner-gate lower bound without invoking
a general lower bound `gamma>=rho+r`. Taking its maximum with the
ordinary scalar lower bound is legitimate.

For general full spanning curves, independent left and right matrix
projections isolate a nonzero primitive-vector entry. In odd N, choose
one with nonzero radical coordinate at a generic curve point. Such an
entry must exist because the curve spans the entire coefficient space.
It lies on the same vector orbit as the displayed pure curve. Generic
gate rank cannot increase at the projection degeneration. Thus the
endpoint lower bound has the claimed all-spanning-curve scope, including
the odd-dimensional factors.

The independent enumeration reproduces all 231 endpoint parameters and
all sufficient ratios, using `tau>=n tau_primitive`. Its maximum is
`24149054/21041647`, approximately1.1476788865, at d=7,n=22. Consequently
the nontrivial paired range and its full-matrix endpoint are both excluded
under the stated caps. The endpoint count is separate from 1,337.

Reproduction takes about two seconds and builds no large tester:

    python3 research_log/seventh_pass/primitive_paired/independent_checks.py

The [independent output](independent_checks.json) retains the profiles,
dimension checks, frontier, and exact method ceilings.

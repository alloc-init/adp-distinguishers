# Almost-free modules give exact scalar and padding limits

2 November 2026. Independently audited deduction from the existing
free-exterior-module construction. The same argument also gives the exact
actual-gate limit of the unamplified odd-form family.

The formal limits below allow the ambient matrix dimension and, where
needed for curve evaluation, the field size to grow. They do not turn the
large-parameter constructions into feasible testers under N<=2^64.

## 1. The lower bound supplied by the same free modules

Fix s coefficient generators and matrices A_i:U→Z, i=1,...,s, over the
working field. Write u=dim U. In the setup of the fermionic reduction,
let B be the central graded dimension. Let

    kappa_j=rank(sum_i A_i tensor (z_i wedge −):
                U tensor Lambda^j F^s → Z tensor Lambda^(j+1) F^s),
    R_can=2^(-s) sum_(j=0)^s kappa_j.

Use the ranks kappa_j in the same characteristic as the tester. The
existing argument constructs a simultaneously embedded direct sum of
shifted free Lambda(F^s)-modules, with multiplicities h_j satisfying

    h_j >= (1−eta) B/2^s,       j=0,...,s,       0<=eta<=1.

At the source's central grade, this free submodule has dimension
sum_j binom(s,j)h_j, which is at least (1−eta)B. The action of the actual
operator on its j-th shifted free copies is exactly the canonical map
of rank kappa_j. The embedding into the ambient module remains injective
in the target grade, so the images of these independent free copies
remain independent. Hence

    rank(actual operator) >= sum_j kappa_j h_j
                          >= (1−eta) B R_can.             (1)

This is a lower bound on the actual generic rank: the product-rank
conditions and the actual maximum-rank condition hold on intersecting
nonempty open subsets of the same irreducible coefficient tuple space.

The earlier kernel argument gives the other direction:

    rank(actual operator)
      <= uB−sum_j [u binom(s,j)−kappa_j]h_j
      <= B[R_can+eta(u−R_can)].                           (2)

Thus the exact finite sandwich is

    (1−eta) R_can <= rank(actual operator)/B
                       <= R_can+eta(u−R_can).             (3)

The target free summands need not cover almost all of its central grade.
Source coverage and target injectivity suffice. No splitting of the
entire exterior module is being assumed.

When eta→0, (3) proves an exact limit R_can. The prior reduction's limsup
upper bound is therefore an equality in the same characteristic.

For single odd q-forms with fixed q,s and a→infinity, the proved
eta=2s(s+1)q^2/a tends to zero. For fixed multidegrees with every a_l→infinity,
use eta=2s(s+1)sum_l q_l^2/a_l. The independently audited rectangular
Schur-sector construction also satisfies the conclusion with eta tending
to zero, under its stated field condition.

## 2. Exact limits already present in the amplifier construction

For the unamplified odd-form scalar operator, s=1 and the canonical map
has ranks kappa_0=1,kappa_1=0. Therefore

    rho(T_(a,q))/B → 1/2.                                 (4)

For its K_(2;5) padding, s=5 and the canonical maps have ranks

    10,50,100,50,10,0,

in characteristic zero or in the sufficient large-characteristic range
used for the exterior Lefschetz calculation. Their sum is 220. Hence

    tau(T_(a,q))/B → 220/32=55/8.                          (5)

The coefficients in (4) hold in every characteristic. In a small
characteristic the abstract exact-limit statement still holds, but the
canonical padding ranks must be computed in that characteristic rather
than replaced by their characteristic-zero values. In the user's
characteristic regime this distinction introduces no exception.

For amplification by K_(p;2p+1), fix p and put

    m=2p+1, d=binom(m,p), N=dB,
    delta_p=d/2^m.

The scalar canonical map has exact characteristic-zero rank sum giving

    rho(T_(p,a,q))/N → 1−delta_p.                          (6)

The actual canonical padding operator is the one evaluated by the audited
GL6 cohomology calculation. Its normalized rank is theta_p, so

    tau(T_(p,a,q))/N → theta_p.                            (7)

Equations (6) and (7) are exact limits, rather than merely upper bounds.
As with (5), in a different characteristic they use the actual canonical
ranks in that characteristic. The characteristic-zero formulas supply
universal upper bounds after reduction; equality with their numerical
values requires their ranks to remain unchanged.

## 3. Exact actual-gate limit for the unamplified odd-form family

Fix the actual decomposable mark

    P=(u_1 wedge ... wedge u_q) wedge −,
    V=U direct_sum W, dim U=q, dim W=2a.

Its rank is r=binom(2a,a). Normalize the triangular marked gate by its
pivot blocks. Its exact rank has the familiar form

    gamma=2r+rank D_Y,

where D_Y is the induced map ker P→coker P for generic Y in the coefficient
space.

Expand source and target by the subsets S of the fixed basis of U.
The kernel of P consists of source components with S nonempty. Its image
is the target component with S=[q], so the cokernel consists of proper
subsets. Retain the components with S both nonempty and proper on each
side. Wedge multiplication by Y only sends an S component to an S'
component with S contained in S'. Ordered by cardinality, the retained
matrix is block triangular.

The diagonal block at a fixed subset S of size t is multiplication by
the U-degree-zero part Y_0 in Lambda^q W:

    Lambda^(a−t)W → Lambda^(a+q−t)W.

Its coefficient space has full possible nc rank by irreducibility of the
two exterior powers. Consequently its generic scalar rank is at least
one half of

    min{binom(2a,a−t),binom(2a,a+q−t)},

with the standard strict integer improvement when nonzero. These finitely
many lower-rank conditions hold simultaneously for the same generic Y_0.
The rank of a block triangular matrix is at least the sum of its diagonal
block ranks. Therefore

    rank D_Y >= (1/2) sum_(t=1)^(q−1) binom(q,t)
                    min{binom(2a,a−t),binom(2a,a+q−t)}.    (8)

For fixed q,t, each displayed binomial divided by
B=binom(2a+q,a) tends to 2^(−q). Also r/B→2^(−q). Hence (8) gives

    liminf gamma/B >= 2·2^(−q)+(2^q−2)2^(−q−1)
                    =1/2+2^(−q).                        (9)

On the other hand, gamma<=rho+r and (4) give the matching upper limit.
Thus the actual marked response satisfies exactly

    gamma(T_(a,q))/B → 1/2+2^(−q).                        (10)

This calculation uses the actual decomposable mark throughout. It does
not assume equality in gamma<=rho+r at finite a. The lower bound (8)
holds in every characteristic for algebraic generic ranks.

## 4. The unamplified asymptotic threshold is exact

Combine (5) and (10). For each fixed odd q>=3, the limiting normalized
joint margin at ratio c is exactly

    4(1/2+2^(−q))+c(55/8)−(4+6c)
       =−2+2^(2−q)+(7/8)c.

Its zero occurs at

    c_q=16/7−2^(5−q)/7.

Accordingly, c<c_q gives a strictly negative margin for all sufficiently
large a, and c>c_q gives a strictly positive margin for all sufficiently
large a. This proves that c_q is the exact threshold of the normalized
asymptotic local budget for this unamplified family. At c=c_q the leading
normalized limit vanishes; finite corrections and the extra finite
coordinate require separate analysis.

The amplified actual gate is not identified by (6) and (7) alone. Its
bounds still give the earlier adverse-family conclusion, but no equality
for its actual gamma is asserted here.

## 5. The same exact gate limit for unamplified multigraded families

Take fixed positive multidegrees q_l of odd total Q, with each a_l tending
to infinity. At the actual mark, split each V_l=U_l direct_sum W_l,
where dim U_l=q_l and dim W_l=2a_l. Index components by tuples of subsets
S_l of the U_l bases. The kernel excludes only the all-empty tuple, and
the cokernel excludes only the all-full tuple. The induced map is triangular
under componentwise inclusion.

For every other tuple, its diagonal coefficient space is
 tensor_l Lambda^(q_l) W_l, acting between the corresponding tensor products
of exterior powers. Both modules are irreducible under product_l GL(W_l),
so the diagonal space has full possible nc rank. Each source and target
dimension divided by B tends to 2^(−Q). There are 2^Q−2 retained tuples.
The argument of Section 3 therefore gives

    gamma/B → 1/2+2^(−Q),
    rho/B → 1/2,       tau/B →55/8.

The scalar and padding limits follow from Section 1. The gate and scalar
statements are characteristic independent; the displayed padding constant
uses the same canonical rank assumption as Section 2. Consequently the
unamplified multigraded families have the same exact normalized asymptotic
threshold c_Q. The many ways to partition the odd total degree do not change
that limit, though they can change finite corrections and matrix size.

## 6. The same gate limit for rectangular Schur sectors

Work in the field range of the audited rectangular construction. Fix odd Q
and split V=Fv direct_sum W, with dim V=2a+1 and dim W=2a. Let B be the
central rectangle dimension. The source's component having v-row occupancy
j, 0<=j<=Q, is the irreducible GL(W) module

    S_j=S_(Q^(a−1),Q−j) W.

The corresponding target component is

    T_j=S_(Q^a,Q−j) W.

These are the ordinary multiplicity-free GL(V) to GL(W) branching summands,
with the exponent of v recording the removed boxes. Write (x)_k for the
rising factorial. Cancelling the factors of Weyl's dimension formula gives

    dim S_j/B = binom(Q,j)(a)_j(a+1)_(Q−j)/(2a+1)_Q,
    dim T_j = dim S_(Q−j).                                (11)

In particular both dimensions divided by B tend to binom(Q,j)2^(−Q).
For j=0, (11) agrees with the already proved actual rank ratio
r/B=product_(h=1)^Q(a+h)/(2a+h).

At the pure-power mark alpha(v), the kernel consists of occupancies j>=1
and its image is the entire target occupancy Q. A coefficient form from
Sym^Q V can only increase v-row occupancy. Therefore the induced map from
the kernel to the cokernel is triangular in j. Its diagonal at 1<=j<Q
is the equivariant Sym^Q W multiplication S_j→T_j.

Every such diagonal map is nonzero. To see this in the invariant exterior
algebra, take a−1 full rows and the occupancy-j coefficient in
alpha(v+t w). Multiply by alpha(u), with u a further unused W row. Each
term remains a distinct nonzero exterior monomial, so the product is
nonzero. Irreducibility of S_j,T_j now implies full possible nc rank of
that diagonal coefficient space.

Using the scalar/nc comparison and (11),

    liminf rank(D)/B >= (1/2) sum_(j=1)^(Q−1)
                                    binom(Q,j)2^(−Q)
                         =1/2−2^(−Q).

The gate identity gamma=2r+rank(D) and gamma<=rho+r give the same matching
limit 1/2+2^(−Q). Thus the rectangular sectors too have exact asymptotic
threshold c_Q before amplification.

`marked_branching_check.py` independently compares (11) with the full Weyl
product in 432 finite branching cases, including the source/target symmetry
and total dimension. The argument above establishes the result for all
fixed Q; those checks validate the dimension normalization. As elsewhere,
none of these formal limits constitutes a practical-size counterexample.

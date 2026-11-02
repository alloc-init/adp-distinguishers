# Complete capped-family exclusion by Hankel blocks

2 November 2026. Independent evaluation of the overlap-skew construction
in the [family note](README.md). Every parameter pair satisfying

    p>=1, n>=1, (2p+1)(2n+1)<=30000,
    binom(2p+1,p)(2n+1)<=2^64

is excluded at the uniform sufficient ratio

    c=2536269292270/2077290232701
     =1.2209508581630462... <1.24437.                 (1)

This holds for **every actual spanning curve** in each full coefficient
space, not only the displayed rank-two curve. The proof uses scalar and
padding lower bounds and gamma>=rho. There are exactly 25,159 parameter
pairs under the two caps; all pass the exact arithmetic check. Prime
characteristic greater than 2^250 suffices.

## 1. Full nc rank and the shared three-coefficient witness

The three-coefficient restriction h_0,h_n,h_(2n) is the direct sum of an
Alt_3 core and N-3 scalar-invertible directions sharing h_n, where N=2n+1.
The explicit two-by-two blowup in the family note proves psi(R_n)=N.
Tensoring invertible blowups with a full blowup of K_(p;2p+1) proves
psi(T)=b=N d, d=binom(2p+1,p).

Write alpha_p=binom(2p,p), and let s_p be the scalar rank of
K_(p;2p+1) tensor Alt_3. The same restriction gives

    rho(T)>=s_p+(N-3)alpha_p,                        (2)
    tau(T)>=q_p+(N-3)t_p,                            (3)

where q_p is the earlier certified alternating-core padding lower bound
and t_p=rho(K_(2;5) tensor K_(p;2p+1)). Correlation through h_n causes no
problem: the core rank condition and the h_n factor rank condition are
nonempty open conditions on the same coefficient parameter space. Their
witnessing minor polynomials have a nonzero product. Its degree is at
most the relevant matrix size, below the field size, so simultaneous
attainment can be realized over the intended field too.

For p=1, s_1=9, alpha_1=2, t_1=24, and q_1>=54 because the core tester
is scalar-full. Thus for N>3,

    rho>=2N+3, tau>=24N-18, b=3N,

and c=2/3 already suffices. The N=3,p=1 case is scalar-full and needs no
positive ratio. For p>=2, s_p is the convolution of [3,9,3,0] with the
unused outer directions; q_p and t_p are the sixth-pass certificates.

## 2. Deleting the overlap coordinate exposes an ordinary Hankel factor

Delete row and column c from R_n. In the x/y ordering, the surviving
matrix is

    [[0,H],[-H,0]],

where H is an arbitrary symmetric n-by-n Hankel matrix. Its independent
coefficients are h_1,...,h_(2n-1). Consequently

    rho(K_(p;m) tensor R_n)>=2 rho(K_(p;m) tensor H_n),
    m=2p+1.                                         (4)

This is a submatrix lower bound. It loses the central coordinate, but
retains the full generic Hankel coefficient space on the remaining n
coordinates. A coefficient choice for H_n lifts to R_n by choosing the
same h entries.

### Independent Hankel blocks in a degeneration

Partition {0,...,n-1} into consecutive intervals I_1,...,I_r of sizes
s_1,...,s_r. Choose a convex piecewise-linear function f whose slope is
constant on each interval and increases strictly across their gaps.
Apply the congruence diag(epsilon^f(i)), clearing denominators in the
weights, and independently rescale each anti-diagonal coefficient by
its smallest occurring exponent.

For an anti-diagonal whose midpoint lies in I_j, convexity makes the
minimum occur exactly on pairs in I_j, with all its within-interval
entries retained. At an interval endpoint the same conclusion follows
from strict slope changes. The anti-diagonals crossing the gaps can be
set to zero. The within-interval coefficient ranges
`2min(I_j),...,2max(I_j)` are disjoint for different intervals.
The limiting space therefore contains an independent direct sum

    H_(s_1) direct-sum ... direct-sum H_(s_r).        (5)

A nonzero specialized minor in this limit is a nonzero initial coefficient
of a minor before degeneration. Thus (5) supplies a valid lower rank
bound in the original Hankel space. No generic upper bound is inferred
from the degeneration.

## 3. Exact small Hankel and overlap profiles

For H_s choose its 2s-1 coefficient vectors independently in the outer
space, when m>=2s-1. Exact rational calculation gives these local scalar
profiles, indexed by the outer degree j:

| s | Profile |
| --- | --- |
| 1 | [1,0] |
| 2 | [2,6,2,0] |
| 3 | [3,15,30,15,3,0] |
| 4 | [4,28,84,140,84,28,4,0] |
| 5 | [5,45,180,420,630,420,180,45,5,0] |

Every displayed rank is the full possible rank in its rectangular grade.
For s=3,4,5 all retained rational pivots have numerator and denominator
one in absolute value. Hence those exact ranks hold over every field.
The s=2 result is also the elementary invertible middle sl2 map; the
intended characteristic is more than sufficient.

The canonical scalar map on an overlap factor of size N uses N independent
outer coefficient vectors when m>=N. Additional exact profiles are:

| N | Profile |
| --- | --- |
| 5 | [5,25,48,25,5,0] |
| 7 | [7,49,147,239,147,49,7,0] |
| 9 | [9,81,324,756,1106,756,324,81,9,0] |
| 11 | [11,121,605,1815,3630,4971,3630,1815,605,121,11,0] |

Their maximum rational pivot numerators are respectively 2,2,3,5. All
introduced denominator prime factors occur in preceding pivot numerators,
so the same elimination works in every prime characteristic greater than
five. Genericity of the independent outer tuple identifies the full
canonical rank; the final exclusion only needs the resulting lower bound.

These calculations split into conserved-weight blocks. A coefficient
R_k has nonzero entries only at row u, column v satisfying u+v=n+k.
Thus a scalar-map column (I,v) has conserved weight sum(I)+v, while its
row (J,u) has weight sum(J)-u+n. For H_s replace n+k by k and omit the
final n. Exterior duality and symmetry or skew-symmetry of the coefficient
matrices supply the reflected grades. Exact elimination was independently
checked against modular elimination in each block.

The helper scripts and complete metadata are retained in
[overlap_audit](../lie_orbit_families/overlap_audit/). H_s profiles through
s=5 take under a second. The N=11 middle grade took approximately eleven
seconds; its largest weight block was 310. No matrix of the final tester's
size is constructed.

## 4. Exact dynamic programming over every admissible parameter

For each allowed H_s define

    a_s(p)=sum_j rank_s(j) binom(m-(2s-1),p-j).

Use s<=5 and 2s-1<=m. The strongest scalar rank obtained from these
Hankel block partitions is computed by

    D_p(0)=0,
    D_p(n)=max_(1<=s<=min(5,n), 2s-1<=m)
                   [D_p(n-s)+a_s(p)].                (6)

Equation (5) proves that every term is an available lower certificate.
Thus (4) gives rho(T)>=2D_p(n). We take the maximum of this, (2), and
the local overlap-profile bound when its N is available and N<=m.
Call the result R. Let Q be the padding lower bound in (3).

Every case except the already scalar-full p=1,N=3 case has Q>6b.
Its sufficient ratio is therefore

    c_suff=4(b-R)/(Q-6b).                            (7)

The finite limits are explicit:

    1<=p<=32,
    1<=n<=min(floor((floor(30000/m)-1)/2),
              floor((floor(2^64/d)-1)/2)).

These bounds follow directly from the two caps. The exact scan enumerates
all 25,159 pairs, evaluates (6) using integers and (7) using rational
arithmetic, and obtains (1) as the maximum. It occurs at p=31,n=6,N=13:

    b=11912056916126838471,
    coefficient slots=819, curve degree=818,
    R=8024137434331325776,
    Q=84209691098677010340.

Since gamma>=rho>=R, the joint inequality holds at (1). Its slope is
positive using Q>6b, so it also holds at the larger supplied barrier.
This establishes a full capped-family exclusion, not an estimate of the
best necessary ratio for its explicit curve.

## 5. Independent check of the actual generic gate at N=5

Although unnecessary for the curve-free exclusion, one exact gate
calculation confirms the importance of the generic curve mark. At N=5,
take mark P(1). For p>=3 the outer mark direction and the five mask
coefficient directions are generically independent. On their six-dimensional
span the triangular gate profile is

    [7,40,93,93,40,7,0].

Its largest rational pivot numerator is two. Convolution with the unused
outer directions gives exact generic-curve gates 186 at p=3 and 638 at
p=4, agreeing with the exploratory observations. The latter is above
b=630, while the boundary t=0 observation was below b. This gate profile
is asserted for the displayed curve; the exclusion above applies to
all curves because it uses only gamma>=rho.

## Reproduction

    python3 research_log/seventh_pass/overlap_skew_curves/exclusion_scan.py

The scan finishes in a fraction of a second and checks every admissible
pair. It saves total counts, the worst certificate, and per-outer-parameter
counts and worst certificates in [exclusion_scan.json](exclusion_scan.json).

To regenerate the small profiles:

    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/hankel_profiles.py --s 3
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/hankel_profiles.py --s 4
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/hankel_profiles.py --s 5
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/local_profiles.py --n 2
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/local_profiles.py --n 3
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/local_profiles.py --n 4
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/local_profiles.py --n 5
    python3 research_log/seventh_pass/lie_orbit_families/overlap_audit/local_profiles.py --n 2 --gate

All new certificate code uses the Python standard library and the existing
exact elimination routines. It does not require the exploratory NumPy runner.

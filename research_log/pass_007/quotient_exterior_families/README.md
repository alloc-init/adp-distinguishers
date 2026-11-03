# Products of vector maps modulo quadratic alternating relations

**Large-scale follow-up (3 November):** the
[presentation supplement](../../presentation/plots/primitive_large_scale.md)
adds a marked-gate lower bound and proves the exact profile
$(\rho/B,\gamma/B,\tau/B)\to(1/2,1/2+2^{-q},55/8)$ for fixed odd $q$ identical
balanced factors $T_d^{\otimes q}$ as even $d\to\infty$. Its threshold tends
to $16/7-2^{5-q}/7$. This uncapped corollary uses characteristic zero or
sufficiently growing characteristic; it does not settle the 22 capped
products below.

2 November 2026. This gives a new source of valid testers within this
investigation: odd tensor products of balanced vector multiplication maps
in exterior algebras modulo one quadratic relation in each factor. The
relations may have a one-dimensional radical. Thus the total algebra has
several independent quadratic relations, while the multigraded pieces
retain enough symmetry to prove full nc rank.

The complete finite screen of individually balanced factors produces
**24 new odd products** under both caps. A later
[pair-rank consequence](even_pair_consequences.md) excludes `(2,2,2)`
and `(2,2,3)`, leaving **22 unresolved**, including all **ten** products
with a proved actual-curve gate deficit. No barrier breach is proved.
The original `balanced_products.json` is preserved as the baseline
calculation before those two improvements. A separate method bound shows
that improving only its universal cubic-kernel map cannot certify a
breach for any of the 24 constructed products.

The [primitive-pair obstruction](even_pair_obstruction.md) also shows
that same-parity even pairs cannot be treated as scalar-invertible
amplifiers. The smallest pair has generic scalar rank exactly 169 out of
196. Larger identical pairs have explicit representation-theoretic upper
bounds, without a claim that they are attained. The
[supplemental independent audit](even_pair_independent_audit.md) checks
that obstruction, the branching computation, and the two exclusions.

The strongest retained necessary-ratio certificate is only 0.13866278.
Its tester has size 34,926,020,493,949,376 and an actual coefficient-spanning
curve of degree 10,647. The low coefficient count is proved directly;
there is no interpolation degree loss.

## 1. The factor family and all balanced parameters

For an integer d>=2 set

    N=(d+1)^2-3,       a=(d^2+d-2)/2,       N-2a=d.

Let V have dimension N, and choose an alternating two-form omega in
Lambda^2 V of maximal rank. Its radical has dimension N mod 2. Put

    A=Lambda(V)/(omega),
    P(N,j)=max{0,binom(N,j)-binom(N,j-2)},
    B=P(N,a)=P(N,a+1).

In every characteristic greater than N, exterior Lefschetz gives the
stated Hilbert function. For odd N this follows by splitting off the
one-dimensional radical and convolving the even-dimensional primitive
Hilbert function with 1+z. The vector coefficient space acts by

    T_d(v): A_a -> A_(a+1),       u -> v wedge u.       (1)

The positive adjacent Hilbert numbers are equal exactly at the displayed
parameters. Indeed, before truncation,

    P(N,a+1)/P(N,a)
       =(N-a+2)(N-2a)/[(a+1)(N-2a+2)].

Putting d=N-2a and setting this ratio to one gives
`2a=d^2+d-2` and `N=d^2+2d-2`. The positive range forces d>=2.

Under the matrix-size cap only d=2,...,7 occur:

| d | N | a | B | Actual vector rank r |
|---:|---:|---:|---:|---:|
| 2 | 6 | 2 | 14 | 9 |
| 3 | 13 | 5 | 1,001 | 572 |
| 4 | 22 | 9 | 326,876 | 177,650 |
| 5 | 33 | 14 | 463,991,880 | 245,642,760 |
| 6 | 46 | 20 | 2,789,279,908,316 | 1,453,986,335,186 |
| 7 | 61 | 27 | 69,923,143,311,577,493 | 36,089,364,289,846,448 |

Already d=8 gives B=7,237,577,480,931,700,810,180>2^64.
These dimensions increase thereafter. One elementary way to see
monotonicity is to use
`P(N+2,a+1)=P(N,a+1)+2P(N,a)+P(N,a-1)` in the positive range,
and then increase ambient dimension by one. The step d->d+1 consists
of d+1 such two-dimensional steps followed by one ambient step.

## 2. Full nc rank, including the odd-dimensional factors

For even N, source and target of (1) are nonzero irreducible primitive
Sp_N modules. The nonzero equivariant coefficient space consequently has
full nc rank B by the invariant maximally-shrunk-subspace argument already
used in the primitive family.

For odd N, write V=W direct-sum Fz, dim W=M=N-1, with omega symplectic
on W. At the balanced a, the two source and two target summands are

    source = P_a(W) direct-sum z P_(a-1)(W),
    target = P_(a+1)(W) direct-sum z P_a(W).

Here P_j(W) denotes the primitive representation. Put

    x=dim P_a(W),       y=dim P_(a-1)(W)=dim P_(a+1)(W).

The Hilbert ratios show x>=y. The nonzero coefficient arrows are

    P_a -> P_(a+1)       by W,
    P_a -> z P_a         by z, an identity,
    z P_(a-1) -> z P_a   by W.

The source is multiplicity-free under Sp(W) times the torus scaling z.
A canonical maximally shrunk subspace must therefore be a sum of its two
irreducible summands. The first summand has image spanning both target
summands; the second has image spanning z P_a, of dimension x>=y.
Neither summand nor their sum is shrunk. Hence psi(T_d)=x+y=B.

The preceding map A_(a-1)->A_a also has full column nc rank. Its source
summand dimensions are y and t=dim P_(a-2)(W), its target dimensions x,y,
and t<=y<=x. The same two-node argument applies. These inequalities can
also be checked directly from the displayed binomial formula.

The vector coefficient map is injective. In even dimension this follows
from nonzero equivariance on the irreducible standard representation.
In odd dimension the W summand acts nontrivially, while z acts as the
nonzero identity arrow; their distinct torus weights prevent cancellation.

Full nc rank is preserved by external tensor products: tensor invertible
matrix-blowup witnesses for the factors, and permute tensor factors.
The same observation preserves full column rank for the preceding maps.
No assertion that the odd-dimensional source itself is irreducible is used.

## 3. Odd products and an exact short spanning curve

Choose an odd number q of factors, with parameters d_1,...,d_q. Define

    M_k = tensor_i A_i,(a_i+k),
    Z = tensor_i V_i,
    T: Z -> Hom(M_0,M_1).

Multiplication has multidegree (1,...,1). Since q is odd, coefficient
operators anticommute and their squares are zero. The tester is square,
with

    B=product_i B_i,       psi(T)=B,
    m=dim Z=product_i N_i.

Injectivity of the factor coefficient maps proves dim T=m exactly.
For even-dimensional factors, every nonzero vector has rank

    r_i=P(N_i-1,a_i),

as proved in the earlier primitive-vector audit. In odd dimension every
vector with nonzero radical component is conjugate to z by a linear
transformation preserving omega: send z to z+w and fix W. Multiplication
by z has rank dim P_a(W)=P(N-1,a), giving the same formula.

Choose a basis beginning with z in each odd-dimensional factor, and any
basis in the even-dimensional factors. If
`b_i=product_(h<i)N_h`, use the coefficient curve

    v_i(t)=sum_(j=0)^(N_i-1) t^(b_i j) e_(i,j),
    phi(t)=v_1(t) tensor ... tensor v_q(t).

All exponents from zero to m-1 occur exactly once. Thus the actual tester
curve spans the entire coefficient space, has degree exactly m-1, and
has constant marked rank

    r=product_i P(N_i-1,a_i).

In odd-dimensional factors its radical coordinate is identically one;
in even-dimensional factors the first coordinate is one. No point leaves
the rank orbit used in the calculation. The degree is the minimum possible
for a polynomial curve spanning this m-dimensional coefficient space.

## 4. Flat degenerations of the quadratic relations

This supplies rank witnesses without assembling the large tester.
Degenerate omega_i to a symplectic form supported on an even-dimensional
subspace of dimension M_i, leaving F_i free exterior coordinates. Then

    A_i^special = [Lambda(F^(M_i))/(omega_i)] tensor Lambda(F^(F_i)).

Multiplication by omega_i on exterior degree k-2 is injective when
`k-2<M_i/2`. Consequently the quotient dimension remains P(N_i,k)
through degree k=a_i+1 if

    F_i<=N_i-2a_i=d_i.                              (2)

It remains flat only through degree a_i under the weaker condition

    F_i<=d_i+2.                                    (3)

On the open locus where the relevant relation maps are injective, their
cokernels form vector bundles. Multiplication and the universal syzygy
maps are maps of these bundles, so rank is lower semicontinuous. A rank
witness at the degenerate relation is therefore a lower bound at generic
maximal-rank relations. The maximal-rank relation locus is one GL orbit
in each parity, so it also gives the desired bound for our fixed relation
and generic coefficients.

**The distinction between (2) and (3) is essential.** Condition (3) is
used only for the preceding scalar map ending at M_0, or for a universal
kernel map also ending at M_0. It is not a fixed-dimension specialization
of the central padding map ending at M_1. The code uses (2) for every
central scalar/padding lower bound.

Take f=min d_i for (2), or f=min d_i+2 for (3). To preserve parity, let

    epsilon_i=(N_i-f) mod 2,       F_i=f+epsilon_i,
    M_i=N_i-f-epsilon_i.

The epsilon_i extra directions, when present, are passive. Since the
limiting factor has matching parity and other factors have enough room,
these F_i satisfy the appropriate inequalities. The spectator Hilbert
function is

    H_i(j)=P(M_i,j)+epsilon_i P(M_i,j-1).             (4)

## 5. The finite active-block calculation

Label the common f free coordinates by sites. At each site, the q factor
coordinates have either empty occupancy, full occupancy, or a nonempty
proper occupancy pattern. The diagonal odd volume

    theta_l = e_(1,l) ... e_(q,l)

acts only on the empty/full sites, as an exterior generator. Fixed partial
patterns and fixed spectator basis vectors give direct invariant blocks.
Signs from partial occupancies can be absorbed into the active exterior
basis.

For k active sites, j occupied active sites, and partial-degree vector
u=(u_1,...,u_q), the block multiplicity at M_offset is

    binom(f,k) c_(q,f-k)(u) product_i H_i(a_i+offset-u_i-j),       (5)

where c_(q,ell)(u) counts ordered ell-tuples of nonempty proper subsets
of {1,...,q} having coordinate totals u. The script computes these small
integer counts by a cached dynamic program.

For a generic nonzero diagonal scalar coefficient, the local rank is
`binom(k-1,j)`. For five diagonal coefficients with every at-most-five
columns independent, the local padding profiles for k=1,...,5 are

    [6,0], [9,9,0], [10,24,10,0],
    [10,40,40,10,0], [10,50,100,50,10,0].             (6)

For k>5, convolve the final profile with `(1+z)^(k-5)`. These are ordinary
exterior linear-Lefschetz ranks; they also follow from the retained
restricted-color Casimir formulas. One Vandermonde coefficient matrix
realizes the active-column independence in all direct blocks.

For the upper padding certificate, use the universal cubic kernel map
from the [fifth-pass nonfree-syzygy proof](../../pass_005/nonfree_syzygies/README.md).
It has source

    U tensor M_(-3),       dim U=50,

and image in the actual padding kernel. Its local image profiles are

    k<=2: 0,
    k=3: 10 z^3,
    k=4: 30 z^3+10 z^4,
    k>=5: (50z^3+40z^4+10z^5)(1+z)^(k-5).           (7)

The small projection ranks in (7) hold in every odd characteristic. The
flat degeneration (3), applied to this polynomial kernel map, makes its
specialized image rank a valid generic kernel lower bound. A sampled
padding rank is never used as an upper bound.

Let L be the maximum of the preceding diagonal rank and the strict
scalar/nc lower bound `floor(dim M_(-1)/2)+1`. The universal square-zero
identity gives

    rho(T)<=B-L,       gamma(phi)<=B-L+r.            (8)

Let J be the sum of the cubic-image ranks (7), weighted by (5) at offset
zero and with (3). Then

    tau(T)<=10B-J.                                 (9)

The lower scalar/padding witnesses use (2) and (6); the code also takes
`rho>=floor(B/2)+1`, `gamma>=rho+1`, and `tau>=6rho` into account.
All comparisons are exact integer or rational arithmetic.

## 6. Finite outcome

Since the smallest factor has N=6, the coefficient cap forbids q>=7.
The screen therefore checks q=1,3,5 and all nondecreasing parameter lists
from d=2,...,7, imposing B<=2^64 and m<=30000. There are six single
factors and 24 new products. Ten products have a certified gate deficit.
The smaller N=13 example and the strongest certificate are:

| Factors | Matrix size B | Coefficients | Curve degree | Gate upper / B | Certified necessary ratio |
|---|---:|---:|---:|---:|---:|
| 13,13,13 | 1,003,003,001 | 2,197 | 2,196 | 0.974539353347 | 0.025500599846 |
| 22,22,22 | 34,926,020,493,949,376 | 10,648 | 10,647 | 0.863114456723 | 0.138662780105 |

For the second example the exact bounds are

    r       =  5606549172125000,
    L       = 10387416461945976,
    gamma  <= 30145153204128400,
    J       =  1790583163326720,
    tau    <=347469621776167040.

Thus its necessary-ratio certificate is

    60819093347/438611524312 = 0.13866278010455835... .

These are lower certificates on the ratio the displayed pure curve may
require, not upper bounds on its true threshold. The baseline scalar/padding lower
witnesses are insufficient to exclude any of the 24 products at
1.24437. The later bounds in [even_pair_consequences.md](even_pair_consequences.md)
exclude two of them; this baseline JSON is intentionally unchanged.
No stronger actual obstruction has been established.

## 7. A concrete ceiling on the current cubic-only method

Every image estimate for the one universal cubic map is at most its
source dimension

    J<=50 dim M_(-3).

Over the 24 products, exact arithmetic gives

    50 dim M_(-3)/B <= 8575/19652,

with equality for the three N=22 factors, where
`P(22,6)/P(22,9)=7/34`. Hence an upper padding certificate made solely
from this map cannot be lower than

    10B-50 dim M_(-3) >= (10-8575/19652)B.

Even granting an unrealistically favorable gate upper bound zero, the
largest possible necessary-ratio certificate of this method is at most

    4/[4-8575/19652] = 78608/70033
                     = 1.122442277212... <1.24437.   (10)

This is **not** a lower bound on the actual padding rank. The actual
kernel may contain additional module-specific relations. Equation (10)
shows why merely improving the specialized image estimate for the same
50 universal cubic generators cannot produce the desired breach here.
New relations or a different generic-rank argument are needed.

## Reproduction and scope

    python3 research_log/pass_007/quotient_exterior_families/balanced_products.py

The initial triple-N22 calibration took about 0.013 seconds; the complete
screen takes about 0.25 seconds. It uses standard-library Python, cached
small occupancy counts, and exact binomial arithmetic. Source and target
dimension identities are checked for every retained parameter list.
The [JSON output](balanced_products.json) records all 30 cases, including
the six single factors used as consistency checks.

The characteristic requirement is much weaker than 2^250 for the new
Lefschetz steps; the stated field range comfortably covers all factor
dimensions, curve degrees, and retained canonical small certificates.
This is a finite classification only of odd products whose factors are
individually square. Products of nonsquare factors, row stacks, arbitrary
coefficient restrictions, and overlapping quadratic relations remain
outside this screen. No new package or external paper was needed: all
rank ingredients are proved above or in the linked retained audits.

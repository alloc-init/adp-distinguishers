# A primitive quotient factor with complementary Koszul factors

2 November 2026. This is a new mixed source of small-coefficient testers:
replace the central ordinary Koszul factor in the paired family by a
balanced vector map in an exterior algebra modulo a quadratic relation.
The full coefficient space has an explicit minimum-degree spanning curve.
No sampled rank is used as a generic upper bound.

The complete rigorous screen has **1,337 admissible parameters**, of which
**1,278 have proved actual-curve gate deficits**. All 1,337 are excluded
from breaching the supplied barrier, for every full coefficient-spanning
curve. A uniform sufficient constant is

    126511/104600 = 1.209474187380497... < 1.24437.

Two new ingredients make the exclusion possible: exact primitive padding
from small active blocks, and a seven-direction three-site padding witness
that improves the final 22 cases left by the product bound alone. The
new construction is valid and has many gate deficits, but no member in
the screened full-space domain breaches the barrier.

The strongest certified necessary ratio is only 0.2223461752. The
least-sized proved gate deficit has matrix size 53,200 and curve degree
2,399; its padding already excludes it. Exact curves and all rank bounds
are retained below, so this is an evaluated source of families rather
than a list of proposals.

## 1. Construction, nc rank, and exact degree

Use a [balanced primitive vector factor](../quotient_exterior_families/README.md):

    N0=(d+1)^2-3,       a0=(d^2+d-2)/2,       d=2,...,7,
    A=Lambda(F^N0)/(omega),       omega of maximal alternating rank,
    P(N,j)=max{0,binom(N,j)-binom(N,j-2)},
    B0=P(N0,a0)=P(N0,a0+1),       r0=P(N0-1,a0),
    T_d(v): A_a0 -> A_(a0+1).

Let n>=3, `1<=a<=floor((n-1)/2)`, and b=n-a-1. Define

    R=K_(a;n) tensor K_(b;n),
    L=binom(n,a)binom(n,a+1),
    T=T_d tensor R,       B=B0 L.

The pair R contains the invertible coefficient
`Omega=sum_i x_i tensor y_i`: symplectic Lefschetz maps its total degree
n-1 isomorphically to n+1. Its relevant bidegree is preserved. The earlier
primitive proof gives full nc rank B0 for T_d, including odd N0 by a
weighted two-summand shrunk-space argument. Hence `psi(T)=B`, by tensoring
an invertible matrix-blowup witness for T_d with Omega.

The three coefficient actions are odd and anticommute. With

    M_j=A_(a0+j) tensor Lambda^(a+j)F^n tensor Lambda^(b+j)F^n,

every scalar coefficient acts as a differential `M_j -> M_(j+1)`.
The preceding primitive map has full column nc rank. The preceding paired
map has irreducible source and target under GL_n times GL_n, spans its
target, and has source dimension at most target dimension. Thus it too
has full column nc rank. Their tensor product has nc rank

    H=P(N0,a0-1)binom(n,a-1)binom(n,b-1).             (1)

This argument does not require the individual second Koszul map to have
full column rank.

All factor coefficient maps are injective, so `dim T=N0 n^2` exactly.
Choose the first primitive basis vector outside the symplectic support
when N0 is odd, and any nonzero first vector otherwise. The curve

    v(t)=sum_(i=0)^(N0-1) t^i e_i,
    x(t)=sum_(j=0)^(n-1) t^(N0 j) x_j,
    y(t)=sum_(k=0)^(n-1) t^(N0 n k) y_k,
    phi(t)=v(t) tensor x(t) tensor y(t)

has all exponents from 0 through `N0 n^2-1`, each exactly once. Its degree
is the minimum possible for this coefficient span. Its marked rank is
constant and equals

    r=r0 binom(n-1,a)^2.                            (2)

All calculations hold in the stipulated prime characteristic greater than
2^250. In particular the degree is below characteristic. Exterior
Lefschetz only needs small-characteristic exclusions depending on N0,n.
The exact active-five/six matrices transfer above characteristic six;
the seven-direction witness uses nonzero integer minors of absolute value
less than 2^101.
Both are covered by the uniform assumption above 2^250. All scalar,
gate, and kernel-map rank minors used here have degree far below the field
size, so their nonempty rank-open conditions have field-rational points.

## 2. Flat degeneration certificates and the actual gate

Only the primitive quadratic relation is degenerated. Leave f common free
coordinates in each of the three factors. In the primitive factor put

    epsilon=(N0-f) mod 2,       M=N0-f-epsilon,
    H0(j)=P(M,j)+epsilon P(M,j-1).

The extra epsilon coordinate is passive. Ordinary spectators have Hilbert
function `H1(j)=H2(j)=binom(n-f,j)`. For central scalar and padding lower
bounds take `f=min(d,n)`. Then the primitive quotient dimensions stay
constant through degree a0+1. For the preceding map, or the universal
cubic-kernel map ending in M_0, take `f=min(d+2,n)`. This keeps quotient
dimensions constant through a0 only. **The latter specialization is not
asserted to preserve the central target dimension.**

At a site, three coordinate occupancies are either all empty, all full,
or one of six proper nonempty patterns. The empty/full sites carry odd
exterior generators. If k sites are active, j are full, and u is the
three-component occupancy sum of the other f-k sites, the multiplicity is

    binom(f,k) c_(3,f-k)(u)
      H0(a0+offset-u0-j)
      binom(n-f,a+offset-u1-j)
      binom(n-f,b+offset-u2-j).                     (3)

The small exact dynamic program c counts the six allowed patterns.
The [balanced-product derivation](../quotient_exterior_families/README.md)
gives the scalar, K_(2;5)-padding, and universal cubic-image ranks on each
active exterior block. The implementation also checks that the summed
source and target dimensions equal the required undeformed dimensions
whenever flatness is claimed.

Let R0 be the central scalar witness, Hdiag the preceding scalar witness,
Qdiag the central padding witness, and J the cubic-image witness. Then

    Hlow=max{Hdiag,floor(H/2)+1},
    rho(T)<=B-Hlow,       gamma(T,phi)<=B-Hlow+r,
    tau(T)<=10B-J.                                    (4)

The strict scalar/nc factor-two bound is applied only when H>0. The upper
bounds follow from differential-square-zero and the universal cubic
kernel identity, not from an upper estimate of a specialized matrix.
The cubic source has dimension

    50 P(N0,a0-3)binom(n,a-3)binom(n,b-3).             (5)

Thus the entire universal cubic source is zero whenever a=1 or 2.

Two useful gate lower bounds are

    gamma >= r0[L+binom(n-1,a)^2],
    gamma >= R0+r.                                  (6)

For the first, degenerate the primitive relation to leave two coordinates
v,w free; this is flat through a0+1 because d>=2. Specialize the mark to
`T_d(v) tensor (x tensor y)` and the mask to `T_d(w) tensor Omega`.
On active exterior degrees zero and one, the triangular gate has rank
`L+binom(n-1,a)^2`, exactly as in the earlier
[two-vector product-mark calculation](../../fourth_pass/small_size_families/product_mark_full_scalar.md).
The total spectator multiplicity is `P(N0-1,a0)=r0`.

For the second, use the first common site as the pure mark and the other
common sites as the mask. On its empty/full blocks the first-site
multiplication is a contractible two-term exterior complex; its homology
vanishes. On the partial-occupancy blocks it is zero. Splitting this local
complex gives gate rank equal to the rank of the full diagonal differential
plus the mark rank. Flatness and openness transfer the result to the
undeformed primitive quotient and generic masks.

These lower bounds exclude **every full coefficient-spanning curve**
when their joint budget is sufficient, not only the displayed product
curve. Projecting the two ordinary coefficient factors by one-parameter
GL_n degenerations sends any suitable nonzero mark to a pure product
`v tensor x tensor y`. If N0 is even, all nonzero v lie in the same
symplectic orbit. If N0 is odd, use marks whose projection outside the
symplectic support is nonzero. Every full spanning curve has such marks
generically, and the two projections can be chosen to retain that
component. This is a generic-spanning-curve statement; it does not claim
that every nonzero odd-dimensional mark is in the radical orbit.

## 3. Exact primitive padding from small active blocks

The old few-color lower bounds lose substantial rank for d=2,3,4. A direct
Lefschetz-string calculation determines the full primitive padding exactly.
This part concerns a single vector factor, not a row stack.

For even N0, a generic five-dimensional coefficient subspace has a
one-dimensional radical for the induced symplectic form. It lies in a
symplectic six-space U; choose coefficient vectors e0,...,e4 in the
standard symplectic basis, excluding e5. For odd N0, a generic coefficient
five-space is a nondegenerate symplectic four-space together with one
vector outside the symplectic support. Use U of dimension five, with
omega_U=e0e1+e2e3 and radical e4. The stabilizer of omega, together with
GL_5 on padding coefficients, is transitive on the relevant generic
five-tuples. Thus these are generic rank calculations, not an assumption
that an arbitrary five-vector specialization is generic.

Write `V=U direct-sum W`, q=dim U, M=dim W, and
`omega=omega_U+omega_W`. Spectator Lefschetz decomposition gives, for each
`0<=j<=M/2`, exactly P(M,j) strings of the form

    F[L]/(L^s),       initial degree j,       s=M/2-j+1,

where L has degree two. Quotienting by omega_U+L changes each summand into

    Lambda(U)/(omega_U^s),       shifted by j.       (7)

Padding acts only on U. Let h_(q,s)(k) be the rank of K_(2;5) tensor
vector multiplication from local degree k to k+1 in this quotient. Then

    tau(T_d)=sum_(j=0)^(M/2) P(M,j) h_(q,M/2-j+1)(a0-j).       (8)

The same formula applies to any vector multiplication degree a in a
single primitive exterior quotient, replacing a0 by a: it is not limited
to balanced factors. Its generic-five-vector description requires even
N>=6 or odd N>=5. It does not assert a formula for row stacks.

Powers s larger than q/2 give the ordinary exterior algebra. The exact
local profiles h, with degrees indexed from zero, are:

| q | s | Profile |
|---:|---:|---|
| 5 | 1 | 10, 50, 50, 0, 0, 0 |
| 5 | 2 | 10, 50, 100, 40, 0, 0 |
| 5 | >=3 | 10, 50, 100, 50, 10, 0 |
| 6 | 1 | 10, 60, 126, 0, 0, 0, 0 |
| 6 | 2 | 10, 60, 150, 140, 0, 0, 0 |
| 6 | 3 | 10, 60, 150, 150, 60, 0, 0 |
| 6 | >=4 | 10, 60, 150, 150, 60, 10, 0 |

[local_padding.py](local_padding.py) computes the rank by adjoining the
quotient relations to the ordinary padding columns, then subtracting the
relation rank. It uses exact rational column elimination. Every pivot
numerator has absolute value at most six, and the recorded pivot
denominators are one. The same elimination therefore works in every
prime characteristic above six. The entire calculation takes about 0.03
seconds; its largest ambient matrix has 200 rows. Results and deterministic
matrix hashes are in [local_padding.json](local_padding.json).

Equation (8) yields:

| d | B0 | Exact tau(T_d) | tau/B0 |
|---:|---:|---:|---:|
| 2 | 14 | 126 | 9 |
| 3 | 1,001 | 8,330 | 8.321678322 |
| 4 | 326,876 | 2,526,200 | 7.728312877 |
| 5 | 463,991,880 | 3,453,726,000 | 7.443505261 |
| 6 | 2,789,279,908,316 | 20,313,575,060,660 | 7.282730930 |
| 7 | 69,923,143,311,577,493 | 502,218,094,157,088,680 | 7.182430171 |

The last three values independently reproduce the previous exact
five-color formula. The first three improve the previous lower bounds
90, 6,380, and 2,261,000. The full mixed family consequently satisfies

    tau(T)>=tau(T_d)L,                              (9)

by using the same invertible paired coefficient Omega in all five masks.

## 4. A seven-direction padding gain closes the remaining cases

For d=6 write `q0=tau(T_6)=20313575060660`. The
[three-site certificate](three_site_gain.md) uses only seven primitive
coefficient directions:

    x_(i,c)=e_(i+c),       i=0,1,2,       c=0,...,4.

Its ordinary seven-variable rank lower profile is

    [30,210,630,1028,630,210,30,0].

The largest weight block has size 118. A modularly nonzero integer minor
with squared Hadamard bound below 2^202 has nonzero absolute determinant
below 2^101, so every prime characteristic above 2^250 preserves the
certified rank. The single quotient correction needed after embedding
these seven directions into a symplectic eight-space has exact rank 240,
checked with rational pivots at most two. Spectator Lefschetz decomposition
therefore gives a primitive three-site rank lower bound

    X3=64253400657180,       Delta=X3-3q0=3312675475200.

The Boolean spectator argument applies to an arbitrary outer matrix space:
one-dimensional middle strings retain the three-site gain, and the other
strings retain the baseline padding. Consequently

    tau(T)>=q0 L+Delta A(n,a),
    A(n,a)=sum_(ell=0)^(a-1)
        binom(n,2a+1-2ell)binom(n-2a-1+2ell,ell) Cat_(a-ell-1).    (10)

The separate proof checks compatibility of the shared coefficient
variables using products of nonzero minors, so every required block rank
is attained simultaneously over the actual field. It also explains why
at most six coefficient directions cannot provide a positive gain of this
kind for T_6. Seven directions are sufficient.

## 5. Complete finite exclusion and retained gate-deficit examples

The screen exhausts d=2,...,7, n>=3, and
`1<=a<=floor((n-1)/2)`, subject to

    N0 n^2<=30000,       B0 binom(n,a)binom(n,a+1)<=2^64.

Already d=8 violates the matrix cap before tensoring. The a=0 boundary,
where R is the full n-by-n matrix space, is **outside this 1,337-case
nontrivial-pair count**. A separate
[matrix endpoint proof](matrix_endpoint.md) excludes its 231 admissible
cases with sufficient constant 24149054/21041647=1.147678887... . Its
size is B0 n and its coefficient dimension is N0 n^2. Proper coefficient
restrictions are outside these screens.

The admissible counts for d=2,...,7 are respectively
543, 351, 224, 142, 70, and 7. The code compares exact integers in

    4(gamma_lower-B)+c(tau_lower-6B)>=0,
    c=124437/100000.

It combines (6), (9), (10), diagonal witnesses,
`rho>=floor(B/2)+1`, `gamma>=rho+1`, and `tau>=6rho`. The entire
1,337-case scan takes about one second after the recorded small-case
calibration. No dense tester matrix is constructed. The final maximum
sufficient ratio is 126511/104600, attained at d=5,n=30,a=1; hence every
row passes at 1.24437.

Without (10), exactly 22 rows would remain:

| Primitive d,N0,a0 | Paired a | Paired n |
|---|---:|---|
| 6,46,20 | 1 | 12 through 25 |
| 6,46,20 | 2 | 18 through 25 |

Equation (10) excludes all 22. Their largest resulting sufficient ratio
is `538379952/466980125=1.1528969289645892...`, at n=25,a=2.
All 22 have proved gate deficits, but (5) vanishes for all of them. The
strongest necessary certificate within this former frontier occurs at
n=18,a=2:

    B=348236017993435968,       degree=14903,
    r=26892931255600256,
    gamma<=291991820954116528,
    tau<=10B,
    c_necessary>=2577581855/15959101356=0.1615117165748765... .

The smallest case in the former frontier, n=12,a=1, has

    B=2209109687386272,       degree=6623,
    gamma<=1978565768895826,
    c_necessary>=178697/1712304=0.1043605574711033... .

Its baseline sufficient ratio was 1.2444821124; (10) improves it to
`16503443/16671924=0.9898943277...`. For comparison, the baseline maximum
among the 22 was 1.3679856046, at n=25,a=1. Sufficient ratios are exclusion
bounds, not necessary ratios or counterexamples.

Using the present gate upper bound at the strongest former-frontier
example, a breach of c=1.24437 would require a padding upper ratio strictly
below 6.5191758612. This was already below its baseline padding lower ratio
7.2827309300, and (10) increases that lower ratio to 7.4806718313. Thus its
small necessary-ratio certificate was not close to certifying a breach;
the final lower-bound exclusion is decisive.

Across all 1,337 cases, the largest certified necessary ratio is
`2401308652629/10799864895680=0.2223461752...` at d=5,n=20,a=9.
That case is already excluded by the stronger padding lower bound. The
smallest proved gate deficit is d=2,n=20,a=1:

    B=53200,       degree=2399,
    gamma<=53028,       tau>=478800=9B.

It is also excluded. Gate deficit alone is not evidence for a barrier
breach.

## 6. Reproduction and audit

    python3 research_log/seventh_pass/primitive_paired/local_padding.py --calibrate
    python3 research_log/seventh_pass/primitive_paired/local_padding.py
    python3 research_log/seventh_pass/primitive_paired/scan.py --calibrate
    python3 research_log/seventh_pass/primitive_paired/scan.py
    python3 research_log/seventh_pass/primitive_paired/three_site_gain.py
    python3 research_log/seventh_pass/primitive_paired/independent_checks.py

The complete parameter rows and bounds are in [scan.json](scan.json),
with small-case timings in [calibration.json](calibration.json).
The [independent audit](independent_audit.md) reconstructs the active
matrices with bit masks and a separate rational elimination, checks the
Lefschetz dimensions, and reproduces the finite counts. Baseline fields
are retained in the JSON to identify exactly which 22 cases require the
new three-site gain; the final `excluded` field includes it.

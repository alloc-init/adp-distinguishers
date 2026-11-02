# The full matrix-factor endpoint is also excluded

2 November 2026. The nontrivial paired-family screen assumes a>=1.
At a=0, its two ordinary Koszul factors instead give the full matrix
space Mat_n, so this endpoint deserves a separate argument. All 231
admissible parameters are excluded, for every spanning curve, at

    c=24149054/21041647=1.1476788865434346... .

Keep the balanced primitive factor T_d and the notation

    N_d=d^2+2d-2, a_d=(d^2+d-2)/2,
    B_d=P(N_d,a_d), r_d=P(N_d-1,a_d),
    P(N,j)=max(0,binom(N,j)-binom(N,j-2)).

The tester is T_d tensor Mat_n, of square size n B_d, full nc rank
n B_d, and coefficient dimension N_d n^2. Full nc rank follows by
tensoring an invertible blowup for T_d with the identity matrix. The
mixed-radix vector/rank-one-matrix curve spans this whole space with
degree N_d n^2-1 and rank r_d. The odd-dimensional primitive factor
uses radical coordinate identically one, as in the main construction.

## A small scalar blowup certificate

Use a symplectic four-space U in the primitive ambient vector space.
On it consider the 2-by-2 coefficient matrix of wedge maps

    D = [[e_0 wedge, e_1 wedge],
         [e_2 wedge, e_3 wedge]],
    omega_U=e_0 e_1+e_2 e_3.

On exterior grades k=0,1,2,3 the ranks of D are

    [2,8,8,2].                                           (1)

At k=1, quotienting its target by the two copies of omega_U leaves
rank 8. The script constructs these matrices and the relation columns
directly. Exact rational elimination has only unit pivots, including
the quotient calculation. These certificates therefore hold in every
characteristic; only the surrounding Lefschetz decomposition needs the
large-characteristic assumption.

Split off the symplectic spectator space and, in odd ambient dimension,
its one-dimensional radical. A spectator primitive vector of degree j
and highest raising exponent ell contributes an active quotient

    Lambda(U)/(omega_U^(ell+1)),

with degree shifted by j. This follows by eliminating the spectator
raising variable using omega_U+omega_spectator=0. If k=a_d-j is the
active degree, its relation exponent is

    k+(d-2)/2                       for even N_d,
    k+(d-3)/2+epsilon              for odd N_d,

where epsilon is zero or one according to radical occupancy. In every
source/target grade that contributes to (1), the relation is absent
except at k=1, exponent one, when d=2 or d=3. That exceptional rank is
already certified above. A purported k=0, exponent-zero summand is
absent because the spectator primitive degree would exceed its range.

Thus all relevant string lengths give the same local profile (1).
The spectator multiplicities, including both radical occupancies in
odd dimension, combine to P(N_d-4,j). Consequently the full two-by-two
primitive blowup has scalar rank at least

    R_2(d)=sum_(k=0)^3 [2,8,8,2]_k P(N_d-4,a_d-k).        (2)

Only a lower bound is asserted. Block-diagonal copies give

    rho(T_d tensor Mat_n)
       >= floor(n/2) R_2(d)+(n mod 2)r_d.                 (3)

## Keeping the mark in one matrix corner

For a pure mark T_d(v) tensor E_11, put zero mask in its matrix corner
and place two-by-two blowup witnesses in the remaining n-1 coordinates.
The marked corner contributes rank 2r_d to the triangular gate.
Every other diagonal block has zero mark and contributes its scalar
mask rank. Therefore

    gamma >= 2r_d+floor((n-1)/2)R_2(d)+((n-1) mod 2)r_d.  (4)

We take the maximum of (3) and (4). This avoids any unsupported general
lower bound of the form gamma>=rho+r.

For an arbitrary mark, left and right matrix projections degenerate
it to a single corner with a nonzero primitive vector coefficient.
In even ambient dimension all nonzero vector marks have rank r_d.
In odd ambient dimension, a spanning curve cannot have all coefficients
in the proper subspace W tensor Mat_n, where W is the symplectic
support. At a generic point some matrix entry has nonzero radical
coordinate; project onto that entry. Its primitive coefficient has
rank r_d. The degeneration preserves the full mask space up to source
and target equivalence, so (4) also bounds the generic gate of every
spanning curve.

## Padding and complete finite coverage

Let q_d be the certified exact primitive padding response established
in the [main paired-family note](README.md). Taking diagonal matrix
coefficients gives

    tau(T_d tensor Mat_n)>=n q_d.                         (5)

All q_d exceed 6B_d. For d=2,...,7 and every positive n with

    n B_d<=2^64, N_d n^2<=30000,

the script substitutes the gate lower bound G from (3)--(4) and
Q=n q_d into `max(0,4(n B_d-G)/(Q-6n B_d))`. There are 231 pairs.
The maximum is the sufficient constant stated above, at d=7,n=22:

    size=1538309152854704846,
    coefficient slots=29524, degree=29523,
    gate lower=1016418489343544224.

Already B_8>2^64, and the earlier factor analysis proves monotonicity,
so no larger d is omitted. These endpoint parameters are not included
in the separate 1,337 nontrivial-pair count.

Reproduce the local certificates and complete endpoint screen with:

    python3 research_log/seventh_pass/primitive_paired/matrix_endpoint.py

The [independent audit](independent_audit.md) also reviews this endpoint.

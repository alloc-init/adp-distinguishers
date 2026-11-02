# The rank-five site witness excludes the entire a=1 paired family

2 November 2026. Proved for every characteristic greater than 2^250,
including the intended approximately 256-bit prime field. All ranks
used to exclude testers are lower certificates. No generic upper rank
is inferred from a specialization.

Consider the a=1 paired factor on n-dimensional V,W,

    R_n: V tensor Lambda^2 W* → Lambda^2 V tensor W*,
    v tensor w ↦ (v wedge −) tensor iota_w,

and its central amplification T=K_(p;2p+1) tensor R_n. Put
m=2p+1, d=binom(m,p), L=n binom(n,2), N=dL. As in the paired-family
screen, n≥3 and N≤2^64. The result is:

**No tester in this a=1 family, with any actual spanning curve, requires
a ratio above the existing approximately 1.24437 barrier.**

The preceding exhaustive bounds left 33,300 a=1 cases, in intervals
with p=13,...,28. The new padding witness controls every one of them
already at

    c=31716119498856/40478578812871
     =0.7835284841762084... .                          (1)

Constant (1) refers to that previously surviving window. The claim for
the entire a=1 class combines this new result with the earlier bounds
outside the window; it does not assert that (1) uniformly controls every
previously excluded parameter choice.

## One simultaneous coefficient specialization

Let eta_i replace W_i by V_i at site i. These operators are even,
commute, and square to zero. They preserve the total occupancy at every
site. Choose five outer vectors x_(i,c) for each site, c=1,...,5, and
specialize the padding operator to

    D=sum_(i,c) (f_c wedge) tensor(x_(i,c) wedge) tensor eta_i. (2)

This is an allowed element of K_(2;5) tensor T. Every surviving p has
m≥27, so in particular m≥15. Choose the 5n vectors x_(i,c) to be columns
of an ordinary Vandermonde matrix of height m at 5n distinct field points.
Then every set of at most fifteen columns is independent. There are
enough distinct points in the stated field: the size cap gives n≤2^64,
and hence 5n<2^67<2^250.

Each occupancy stratum has either three active sites, or one active
site and one double site. For each stratum, an outer change of basis
identifies its fifteen or five active columns with independent coordinate
vectors. This need not be the same outer change of basis for different
strata: the occupancy strata are direct blocks of the single fixed
specialization (2). Thus their ranks may be computed separately and added.

## The two local operators

For k active sites, each with five independent outer directions, the
local operator is

    D=sum_(i=1)^k sum_(c=1)^5
                (f_c wedge) tensor(e_(i,c) wedge) tensor eta_i.

It acts from

    Lambda^2 F^5 tensor Lambda^j F^(5k) tensor B_(k,(k−1)/2)
       → Lambda^3 F^5 tensor Lambda^(j+1) F^(5k)
                                     tensor B_(k,(k+1)/2),

where B_(k,v) is the Boolean occupancy space on v-element subsets;
eta_i adds site i with coefficient +1 when it is absent.

For k=1, exterior symplectic Lefschetz gives the exact profile

    R_1(j)=[10,50,100,50,10,0], j=0,...,5.             (3)

For k=3 the following profile is certified:

    j: 0    1     2      3      4      5       6       7
    R: 30  450  3150  13650  40950  90045  147585  169079,

    R_3(14−j)=R_3(j), j=0,...,6, and R_3(15)=0.       (4)

The central entry in (4) is deliberately a lower bound. A modular
calculation observes the larger rank 176546, but that larger rank is
not needed for the exclusion and is not used in its field-uniform proof.

The symmetry in (4) is exact at the operator level. Use exterior perfect
pairings on F^5 and F^15 and the Boolean Frobenius pairing in which
complementary occupancy subsets pair to one. Transposition changes outer
degree j to 14−j and exchanges occupancy degrees one and two. The eta_i
are self-adjoint for the Boolean pairing. Exterior insertion transposes
to insertion with a degree-dependent overall sign, irrelevant to rank.
Thus the local ranks at j and 14−j agree in every characteristic.

## Small block certificates and characteristic transfer

Two weight systems split each local operator into small blocks:

    delta_i=outer degree in site i−V occupancy at i,
    kappa_c=padding occupancy of color c−outer degree of color c.

Independent site and color permutations identify blocks with the same
two weight multisets. The computation eliminates just one representative
of each S_3 tensor S_5 orbit. This is a signed row/column equivalence,
so both ranks and column-norm bounds transfer to all blocks in an orbit.

For j=0,...,6, the script computes rational ranks and agrees with an
independent modular rank calculation. During rational Gaussian
elimination it records the reduced numerator of every nonzero pivot.
The largest absolute numerator over these grades is

    142895915 < 2^28.                                 (5)

This supplies a characteristic certificate much smaller than the coarse
Hadamard bound. Every denominator appearing during elimination has prime
factors among earlier pivot numerators: induct on the elementary row
operations and division by a reduced pivot a/b. Therefore any prime
larger than every retained pivot numerator makes the same elimination
valid. Formula (5) proves that the ranks for j≤6 hold over the intended
field. The regeneration code performs this exact rational arithmetic.

For j=7, full rational elimination was stopped once a sufficient proof
was available. Instead, in every weight block, take the modularly
independent integer columns in the retained elimination order. Keep the
longest prefix whose squared Hadamard bound obeys

    product_(selected columns c) sum_rows c_row^2 < 2^500. (6)

Condition (6) is checked as an exact integer comparison, not a floating
logarithm cutoff. Some square minor of those columns is a nonzero integer
because they are independent modulo 1009. Its absolute value is less
than 2^250 by Hadamard, and it remains nonzero in every prime
characteristic greater than 2^250. Summing these per-block lower ranks
gives 169079. The exact largest retained integer product is saved in
`paired_rank5_central_modular.json` and copied into
`paired_rank5_capped_certificate.json`; it has 500 bits and is strictly
less than 2^500.

The noncentral rational stages together took about 63 seconds after
orbit caching. The exact-integer central capped certificate takes about
four seconds. Its largest exploratory block is 930-by-930, but only
64 weight orbits are processed. No ambient tester matrix is constructed.

## Padding lower bound for every n in the window

Define

    X_k(p)=sum_j R_k(j)binom(m−5k,p−j), k=1,3.

The unused outer directions supply the displayed binomial factors.
There are binom(n,3) three-active-site strata and n(n−1) one-active-site
strata. Therefore (2) gives

    tau(T)≥binom(n,3)X_3(p)+n(n−1)X_1(p).             (7)

The exact profile (3) gives X_1(p)=t_p, where
t_p=rho(K_(2;5) tensor K_(p;2p+1)). Equivalently,

    tau(T)/N≥(1−2/n)X_3(p)/(3d)+(2/n)t_p/d.           (8)

Every p in the retained window has m≥15, as required for the three-site
calculation. Formula (7) uses a single allowed specialization whose
active columns are simultaneously independent, not separate incompatible
specializations of different occupancy strata.

## All curves and the finite verification

The previous paired-family gate lower bound applies to every actual
spanning curve. One way to see the scope is to view the coefficient
representation as F^m tensor V tensor W. Every nonzero tensor degenerates
to a nonzero pure tensor: pick one nonzero coordinate and give its three
chosen basis vectors weight zero and all other basis vectors positive
weight. Equivariance preserves the matrix space, and generic gate rank
cannot increase at the limiting mark. All nonzero pure marks are in one
group orbit. Thus the pure-mark gate lower certificate used by
`../new_graded_families/noncentral_pair_screen.py` lower-bounds the gate
at every nonzero actual mark, independently of the spanning curve.

`paired_rank5_window_scan.py` enumerates every integer in the retained
33,300 a=1 intervals. It combines that gate lower bound G with (7), or
the previous padding lower bound when larger, and evaluates exactly

    4(N−G)/(tau_lower−6N).

The largest value is (1), at p=24,n=83. There

    N=17852274688868307324,
    G=10838127997218307500,
    tau_lower=142921646608336536480.

All 33,300 formerly surviving a=1 cases are therefore excluded. The
earlier exhaustive product/scalar/gate screen controls every other a=1
case under N≤2^64 at 1.24437 or better. Combining the two proves the
full-family statement at the start of this note.

## Reproduction

The default commands assemble and check the retained certificate and
rerun the complete finite window scan:

    python3 research_log/fifth_pass/new_quiver_families/paired_rank5_site.py
    python3 research_log/fifth_pass/new_quiver_families/paired_rank5_window_scan.py

For a complete regeneration of all small-block certificates, use

    python3 research_log/fifth_pass/new_quiver_families/paired_rank5_site.py --verify

This recomputes the rational j=0,...,6 blocks and the central capped
integer-minor certificate. It does not attempt the unnecessary full
rational central rank. All code uses the Python standard library.

The earlier rank-one and rank-three site masks are documented in
`paired_padding_audit.md`. Their failure to improve the old bound is
retained as an intermediate result; the five-direction witness above
settles the a=1 branch that they left unresolved.

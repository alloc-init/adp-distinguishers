# The derivative-Hankel family is excluded at every practical size

2 November 2026. The odd-factor cases left by the fifth pass are now
excluded. For every outer parameter `p≥1` and every derivative-Hankel
factor size `N≥3`, with total matrix size at most `2^64`, the local joint
inequality holds at

    c = 492890248/409261419 = 1.2043408567666625... < 1.24437.

This applies to every actual spanning curve. The new proof is entirely
curve-free: it lower-bounds scalar rank and padding, then uses
`gamma≥rho`. Thus it does not require the actual curve or its marks to
persist through a matrix-space degeneration. Prime characteristic
greater than `2^250` suffices. All numerical ranks used below are lower
certificates with a field-transfer proof.

The even-factor result and the `p=1` case were already proved in
[the fifth-pass derivative-Hankel note](../../fifth_pass/new_quiver_families/README.md).
This note settles every odd factor size, including the formerly open
`3≤N≤83` range. No coefficient cap is needed for this exclusion.

## Reduction to the three-dimensional alternating factor

The derivative-Hankel factor is

    R_(N−1) = { ((j−i) h_(i+j−1))_(0≤i,j<N) }.

Set `m=2p+1`, `d=binom(m,p)` and

    T_(p,N) = K_(p;m) tensor R_(N−1),       b=dN.

The existing support-graph proof gives full nc rank `b`. At `N=3`, the
three anti-diagonal coefficients span the full space of three-by-three
alternating matrices. Under the exterior volume identification this is
`K_(1;3)`. Rescaling the middle coefficient by two is allowed in the
stated field.

The exact scalar rank of the three-dimensional core is

    s_p = 3 binom(m−3,p) + 9 binom(m−3,p−1)
                              + 3 binom(m−3,p−2).       (1)

Indeed a generic coefficient array consists of three independent outer
vectors. An outer basis change makes them the first three coordinate
vectors. On outer degrees `j=0,1,2,3`, the local two-Koszul map has ranks
`[3,9,3,0]`. The middle map is the invertible trace-minus-transpose
operator on three-by-three matrices in characteristic different from two.
Splitting off the other `m−3` outer variables proves (1).

Write `q_p` for a certified lower bound on
`tau(T_(p,3))`. The new local certificates below give:

| `p` | `s_p` | `q_p` | `4(3d−s_p)/(q_p−18d)` |
|---:|---:|---:|:---|
| 2 | 24 | 270 | `4/15` |
| 3 | 78 | 937 | `108/307` |
| 4 | 270 | 3064 | `108/199` |
| 5 | 966 | 10792 | `420/619` |
| 6 | 3528 | 39110 | `3240/4111` |
| 7–32 | formula (1) | formula (3) below | at most `492890248/409261419` |

The size cap `3d≤2^64` forces `p≤32`. Every denominator in this table is
positive. Together with `gamma≥rho≥s_p`, the table proves the desired
inequality for the three-dimensional core.

## A fifteen-direction padding profile

For `m≥15`, choose fifteen independent outer vectors `e_(i,c)`, with
`i=0,1,2` and `c=0,...,4`. The allowed padding specialization is

    D = sum_(i,c) (f_c wedge) tensor (e_(i,c) wedge) tensor (g_i wedge).

Its local map at outer degree `j` is

    Lambda^2 F^5 tensor Lambda^j F^15 tensor F^3
      → Lambda^3 F^5 tensor Lambda^(j+1) F^15 tensor Lambda^2 F^3.

The third factor is exterior multiplication. Its insertion sign must be
included; replacing it by commuting Boolean occupancy gives a different
operator. The retained field-uniform lower profile is

    Q = [30,445,3075,13125,38675,82215,132510,151219,
         132510,82215,38675,13125,3075,445,30,0].       (2)

Exterior perfect pairings in the three factors identify the transpose
at grade `j` with the same operator at grade `14−j`, up to global signs.
Thus only grades zero through seven need certification. Unused outer
directions give

    q_p = sum_j Q[j] binom(m−15,p−j),       p≥7.      (3)

The small-block certificate uses two conserved weights. If `V` is the
third-factor singleton and `P` the padding two-subset, set

    delta_i = outer degree at site i − 1_(i in V),
    kappa_c = 1_(c in P) − outer degree of color c.

Every nonzero matrix entry preserves these weights. Site and color
permutations are signed basis equivalences, so sorted weight multisets
classify blocks up to `S_3 tensor S_5`. The largest block encountered is
930-by-930, and only 64 weight orbits occur at the middle grade.

For grades other than six, select columns independent modulo 1009 and
retain a prefix for which the product of squared integer column norms
is strictly below `2^500`. Some corresponding square minor is a nonzero
integer of absolute value below `2^250`; it therefore stays nonzero in
the intended characteristic. These are deliberately lower ranks, even
when a larger modular rank is observed.

For grade six, exact rational elimination certifies rank 132510 across
the weight blocks. Every reduced nonzero pivot numerator has absolute
value at most **27**, and every reduced pivot denominator is at most 16.
Inductively, all denominators introduced during elimination have prime
factors among preceding pivot numerators. The same elimination therefore
works in every prime characteristic larger than 27. This raises the
grade-six lower rank from the simpler capped-minor value 129585; the
improvement closes the last few outer parameters. Grade eight inherits
the same rank by transposition.

The local modular work took about five seconds, and the grade-six exact
calculation took 26.7 seconds. No ambient tester matrix was assembled.

## Small outer dimensions

For `p=2`, use five outer coordinates and the specialization

    D = sum_(i=0)^2 sum_(c=0)^4
          a_(i,c) (f_c wedge) tensor (e_((c+i) mod 5) wedge)
                                      tensor (g_i wedge),

where

    (a_(i,c)) = [[−1,−1,−1, 1,−1],
                 [ 1, 1,−1,−1,−1],
                 [ 1, 1, 1, 1, 1]].

The weight `sum(P)−sum(J)+sum(V)` modulo five is preserved. Its five
blocks have certified ranks `[55,55,55,55,50]`, giving `q_2=270`.

Use the same coefficient signs with seven outer coordinates and
`e_(c+i)` for the next specialization. The weights modulo seven split
every local outer grade into small blocks. Their certified rank profile is

    Q7 = [30,205,595,937,595,205,30,0].               (4)

For `p=3,...,6`, its convolution with the other `m−7` outer directions
gives the table above. Every selected block has its entire modular rank
certified by the same exact squared-Hadamard bound below `2^500`.
The explicit fixed signs in (4) are used at every grade; the convolution
does not combine incompatible specializations.

The script also retains an earlier three-color profile. That weaker
profile motivated (4) but is unnecessary for the final bounds. Both
small certificates together take less than one second to reproduce.

## From the core to every odd factor size

The previous convex diagonal degeneration of the derivative-Hankel
coefficient space contains an independent block sum of its consecutive
index intervals. For every odd `N≥5`, choose blocks of sizes three and
`N−3`. The second block has even size, hence contains an invertible
scalar matrix. With

    t_p = rho(K_(2;5) tensor K_(p;m)),
    t_p/d = 5(p+1)(11p^2−20p+6)/[(2p+1)(2p−1)(2p−3)],

the block degeneration gives

    tau(T_(p,N)) ≥ q_p + (N−3)t_p.                  (5)

For `p≥3` and `N≥5`, the existing six-direction certificate independently
gives

    rho(T_(p,N)) ≥ N t_p/10.                        (6)

These witnesses need not be the same scalar specialization: both are
lower bounds on their respective generic ranks. Write `delta=q_p−3t_p`.
Combining (5) and (6), a sufficient ratio is

    c_p(N) = 4N(d−t_p/10)/[N(t_p−6d)+delta].         (7)

For `p=3,4,7,...,32`, the exact bounds give `delta≥0`. Thus (7) is at
most its limit as `N` grows, already bounded in the previous
five/six-direction argument by `5456/4651 < 1.174`. For `p=5,6`, the
only negative differences are `delta=−68,−370`. Formula (7) decreases
with `N`, and at the first permitted odd size `N=5` gives respectively
`500/1043` and `160/279`. Therefore every odd `N≥5` is excluded.

For `p=2`, no six-direction assertion in five outer dimensions is needed.
The same block decomposition gives directly

    rho ≥ 24+6(N−3),       tau ≥ 270+100(N−3).

Its sufficient ratio is `(16N−24)/(40N−30)`, which is below `2/5`
for every `N≥3`. The case `p=1` was already scalar-full for every
`N≥3` by the fifth-pass finite block witnesses.

These bounds settle all odd sizes. The fifth-pass even-size theorem has
the smaller sufficient ratio `5456/4651`; hence the constant at the start
of this note controls the entire stated derivative-Hankel family.

The optional factor size `N=2` is a one-dimensional invertible factor:
its tester is `K_(p;m)` with multiplicity two. At every nonzero mark,
`gamma=4 binom(2p,p)>2d`, while padding is at least `6(2d)`. It is also
excluded. We do not need to include an outer parameter `p=0` in the theorem.

## Exact verification and reproduction

[closure_scan.json](closure_scan.json) records every outer parameter
`p=2,...,32`, its core ranks, and the appropriate endpoint of (7) under
the matrix-size cap. The largest sufficient ratio is at `p=32,N=3`:

    d     =  3609714217008132870,
    s_p   =  6894157482593554866,
    q_p   = 78044196355145992188.

It also directly checks all 1,198 pairs `p≥2`, odd `3≤N≤83` within
the matrix-size cap. The symbolic monotonicity argument covers larger
odd sizes without enumerating them.

Default reproduction assembles the retained exact profile and reruns the
cheap small witnesses and endpoint scan:

    python3 research_log/sixth_pass/derivative_hankel/odd_local_profile.py
    python3 research_log/sixth_pass/derivative_hankel/small_outer.py
    python3 research_log/sixth_pass/derivative_hankel/closure_scan.py

To regenerate every local certificate, including the necessary exact
grade-six rational calculation:

    python3 research_log/sixth_pass/derivative_hankel/odd_local_profile.py --verify

The default command retains the rational grade-six certificate; it does
not overwrite it with the weaker modular capped bound. All code uses the
Python standard library. The only reused computation routines are the
documented fifth-pass sparse modular and exact rational eliminators.

# The coefficient-cap investigation closes the full paired-family frontier

2 November 2026. This note concerns the **full coefficient spaces** of the
noncentral paired family from the fifth pass. It does not exclude arbitrary
proper coefficient subspaces of those spaces.

The fifth pass left 1,185 triples with matrix size at most `2^64`: 1,084 with
`a=2` and 101 with `a=3`. A coefficient-dimension cap of 30,000 leaves exactly
20 triples, all with `a=2`. A first padding lower witness excludes all 20;
a strengthening with Boolean primitive subspaces excludes **all 1,185**,
even without the coefficient cap. Combining this with the fifth-pass
exclusions proves that no full member of this paired family under the
matrix-size cap exceeds the supplied ratio near 1.24437.

The sufficient ratio for the 20 cases below the coefficient cap is at most

    60924560528 / 66198904923 = 0.9203258059761726... .

For all 1,185 formerly unresolved cases, it is at most
`1408192712024/1282422302403 = 1.0980725377165788...`. These smaller
constants refer to the indicated frontier subsets. Cases removed earlier
retain their earlier bounds.

The calculation uses the existing integer-minor certificate, valid for
prime characteristic greater than `2^250`. This includes the intended
approximately 256-bit characteristic. All exclusions use lower rank
certificates; no small-prime observation is treated as a generic upper rank.

## The coefficient count is exact

Write `m=2p+1`, `d=binom(m,p)` and

    T_(p,n,a) = K_(p;m) tensor K_(a;n) tensor K_(n-a-1;n),
    L = binom(n,a) binom(n,a+1),       N = d L.

For every `0≤j<s`, the coefficient map

    F^s → Hom(Lambda^j F^s, Lambda^(j+1) F^s),
    v ↦ [u ↦ v wedge u]

is injective over every field. For nonzero `v`, complete `v` to a basis
and wedge any `j` other basis vectors; its image is nonzero. The three
factor maps are injective, and a tensor product of injective linear maps
over a field is injective. The usual tensor-product identification of
the three Hom spaces with the Hom space of their tensor products gives

    dim T_(p,n,a) = m n^2.                              (1)

No irreducibility or characteristic-zero representation theory is needed
for (1). Restricting the coefficient domain to a subspace `A` gives
coefficient dimension `dim A`, not `m n^2`.

For a polynomial matrix curve of degree `D`, its coefficient span has
dimension at most `D+1`. Thus a curve spanning the full space (1) must
have `D≥m n^2−1`. This bound is attained by the pure curve with three
factor coordinates

    (t^i)_(0≤i<m), (t^(m j))_(0≤j<n), (t^(mn k))_(0≤k<n).

The products have distinct exponents `i+mj+mnk`, covering every integer
from zero to `m n^2−1`; coefficient injectivity proves independence of
the resulting coefficient matrices. All three factors have first
coordinate one, so the curve has the usual pure-mark rank everywhere.
Under the stipulated large characteristic, a Vandermonde evaluation also
identifies its formal coefficient span with its span of actual values.

These facts distinguish two possible readings of the user's bound:

* At most 30,000 coefficient directions implies `dim T≤30000`; it does
  not by itself bound the original polynomial degree.
* At most 30,000 consecutive coefficient slots means degree at most
  29,999, which implies the same dimension cap.

The exclusion below needs only the dimension cap. It does not replace the
original curve or assume its degree equals its coefficient dimension minus
one. The broader standing assumption remains that its actual degree is
much smaller than the characteristic.

## Exact finite screen

The resulting five windows are:

| `p` | `a` | `n` | Number | Coefficient dimension | Largest old sufficient ratio | First witness | Strengthened witness |
|---:|---:|:---|---:|:---|---:|---:|---:|
| 20 | 2 | 25–27 | 3 | 25,625–29,889 | 1.260205 | 1.066952 | 0.906999 |
| 21 | 2 | 23–26 | 4 | 22,747–29,068 | 1.269547 | 1.068485 | 0.909961 |
| 22 | 2 | 22–25 | 4 | 21,780–28,125 | 1.277142 | 1.068125 | 0.911491 |
| 23 | 2 | 20–25 | 6 | 18,800–29,375 | 1.290760 | 1.078921 | 0.920326 |
| 24 | 2 | 19–21 | 3 | 17,689–21,609 | 1.268633 | 1.031226 | 0.889704 |

Here a sufficient ratio is an upper bound on the ratio a tester could
require. It is not an achieved lower bound. The existing pure-curve
adverse certificates for these cases remain below 0.295; the largest is
`6120305/20766213 = 0.2947241752745192...`, at `(p,a,n)=(20,2,27)`.
For each of the 20 cases, [screen.json](screen.json) records its exact
old and new sufficient ratios, the pure-curve adverse lower certificate,
and all component rank bounds. Thus it supplies an exact enclosure for
the possible threshold of each explicit pure-curve tester.

## Independent audit of the first additional padding witness

Particle-hole duality writes the paired factor as a replacement operator
on `n` sites with total particle number five. With `ell` doubled sites,
the number of singly occupied active sites is `k=5−2ell`. For `a=2` the
three strata have:

| Active sites `k` | Doubled sites | Multiplicity | Boolean source dimension |
|---:|---:|:---|---:|
| 5 | 0 | `binom(n,5)` | 10 |
| 3 | 1 | `binom(n,3)(n−3)` | 3 |
| 1 | 2 | `n binom(n−1,2)` | 1 |

Their dimensions sum to the paired size:

    L = 10 binom(n,5) + 3 binom(n,3)(n−3) + n binom(n−1,2). (2)

Choose outer vectors `x_(i,c)` for each site and each of five colors so
that every set of at most 25 is independent. A Vandermonde matrix gives
one simultaneous choice whenever `m≥25`, which holds for every `a=2`
case left by the fifth pass. Specialize padding to

    D = sum_(i,c) (f_c wedge) tensor (x_(i,c) wedge) tensor eta_i.

Each occupancy stratum is a direct block of this single specialization.
An outer basis change identifies its active vectors with independent
coordinate vectors. Different basis changes for different direct blocks
are legitimate for computing and adding their ranks.

Let `t_p=rho(K_(2;5) tensor K_(p;m))`. On a five-active-site block,
degenerate the 25 independent outer vectors to five vectors that depend
only on the color. At the limit the operator factors as the usual
two-Koszul operator tensor

    eta_1+...+eta_5 : B_(5,2) → B_(5,3).

This central Boolean Lefschetz map is invertible in characteristic greater
than three; both sides have dimension ten. Rank cannot increase under
specialization, so every such independent-column block has rank at least
`10 t_p`. The one-active-site block has rank `t_p`.

For the three-active-site block use the already certified lower profile

    R3 = [30,450,3150,13650,40950,90045,147585,169079,
          147585,90045,40950,13650,3150,450,30,0],
    X3(p) = sum_j R3[j] binom(m−15,p−j).

The profile and its field transfer are documented in
[the fifth-pass rank-five-site proof](../../fifth_pass/new_quiver_families/paired_rank5_exclusion.md).
The middle entry 169079 is a rigorously retained lower certificate, not
the larger observed modular rank. Combining the three strata with (2)
gives the new lower bound

    tau ≥ t_p L + binom(n,3)(n−3) (X3(p)−3t_p).       (3)

For all screened cases, the parenthesized increment is positive. The
gate lower bound `G` from the previous exact diagonal calculation applies
to every actual curve spanning the full coefficient space. Pure marks
minimize that generic gate under the full product-group degeneration;
this argument relies on having the full space of masking coefficients.

Substituting (3) and `G` into

    c_sufficient = 4(N−G)/(tau_lower−6N)

excludes every one of the 20 cases. The maximum occurs at `(23,2,25)`:

    N         = 11125423270669500000,
    G         =  7251731571204322800,
    tau_lower = 81113889927077226000.

For comparison, the previous padding lower bound there was
`78756913537380000000`. The added rank suffices to lower the upper limit
from `1.2907600937531845...` to `1.0789213041171322...`.

## Strengthening by middle Boolean primitive subspaces

Consider any odd active-site block with `k=2h+1≥3`. Retain three sites
individually, and let the other `2h−2` sites be spectators. Specialize the
five color vectors of all spectators to the same five outer vectors;
the three retained sites have their own five-vector blocks. Only twenty
independent outer vectors are needed when `h≥2` (fifteen when `h=1`).

The spectator Boolean algebra has a middle primitive subspace of dimension

    Cat_(h−1) = binom(2h−2,h−1)/h,

killed by its Lefschetz operator. In characteristic larger than `2h−2`,
the Boolean Lefschetz decomposition splits this into length-one strings
and an invariant complement. Tensoring the primitive subspace with the
three retained sites gives `Cat_(h−1)` copies of the certified three-site
operator, contributing `Cat_(h−1) X3(p)` to the central rank.

The complementary block has equal Boolean source and target dimensions

    binom(2h+1,h) − 3 Cat_(h−1).

Degenerate the three retained color blocks to the spectator color block.
The Boolean map becomes the central Lefschetz map on `2h+1` sites, which
is invertible in the stated large characteristic. It preserves the
primitive/complement decomposition, so its complementary restriction is
also invertible. Lower semicontinuity gives, on that complement, at least
the displayed dimension times `t_p`. Since the decomposition is invariant
for the initial four-block specialization, the two contributions add:

    local rank ≥ binom(2h+1,h) t_p
                 + Cat_(h−1) (X3(p)−3t_p).            (4)

The one-active-site block still contributes exactly `t_p`.

For each global occupancy block, condition (4) is witnessed by a nonzero
minor polynomial in the same mask coordinates. Such conditions have a
nonempty intersection: the coefficient polynomial ring is a domain.
This avoids requiring all `5k` columns to be independent when `m<5k`.
It also gives an actual point over the intended finite field: the product
of one witnessing minor for each block has total degree at most the
sum of the block source dimensions, namely `10N<2^68`, whereas the field
has more than `2^250` elements. A nonzero polynomial of total degree less
than the field size cannot vanish at every field point.

Consequently for all paired `a` with `m≥20` and the stated large
characteristic,

    tau ≥ t_p L + W_(n,a) (X3(p)−3t_p),

    W_(n,a) = sum_(h=1)^a binom(n,2h+1)
                         binom(n−2h−1,a−h) Cat_(h−1). (5)

For the two remaining branches,

    W_(n,2) = binom(n,5) + binom(n,3)(n−3),
    W_(n,3) = 2binom(n,7) + binom(n,5)(n−5)
                            + binom(n,3)binom(n−3,2).

All 1,185 fifth-pass frontier cases have `p≥13`, hence `m≥27`. Formula
(5) therefore applies to every one. The exact sufficient ratios give:

| Branch | Cases | Cases still above 1.24437 | Largest sufficient ratio | Maximizing triple |
|:---|---:|---:|:---|:---|
| `a=2` | 1,084 | 0 | `124032063012320/118453078160709 = 1.0470986903695472...` | `(18,2,105)` |
| `a=3` | 101 | 0 | `1408192712024/1282422302403 = 1.0980725377165788...` | `(15,3,72)` |

At the worst cap-compatible triple `(23,2,25)`, (5) improves the padding
lower bound to `83588715136259313300`, producing the sufficient ratio
`60924560528/66198904923 = 0.9203258059761726...`.

## Scope and reproduction

The first witness (3) alone removes 658 of the 1,084 previously remaining
`a=2` cases, leaving 426; it already suffices to close the coefficient-cap
question. Formula (5) supersedes that intermediate frontier and removes
all remaining `a=2,3` cases. Both stages are retained in the machine-readable
output so their contributions can be inspected separately.

A proper coefficient subspace of a larger family may still have at most
30,000 directions. Its noncommutative rank, gate, and padding can all
change. The full-space masking witnesses need not belong to that subspace,
and full-space gate minimality need not remain available. Such restrictions
are **not** excluded merely by the ambient full-space coefficient count.

Run:

    python3 research_log/sixth_pass/coefficient_cap_screen/screen.py

The script imports the previous exact formulas and retained local-rank
certificate, checks all 1,185 frontier triples with integer/rational
arithmetic, and writes `screen.json`. A one-case calibration took about
0.00013 seconds; the full calculation took about 0.060 seconds. It creates
no ambient tester matrices and performs no new large rank experiment.

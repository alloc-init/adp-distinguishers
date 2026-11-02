# Short decomposable curves from cyclic cubic supports

2 November 2026. This investigation gives a new source of coefficient-efficient
families, a rigorous actual-gate deficit for the older cubic osculating
restriction, and finite exclusions for its smallest cases. It does **not**
produce a stronger necessary ratio than 1.24437.

The main new family is a polynomial decomposable cubic curve whose coefficient
space contains the monomial forms supported in cyclic windows of four
coordinates. Exact support matchings prove full noncommutative rank for every
odd ambient dimension `5<=n<=23`. At `n=23`, the tester size is 1,144,066,
the actual curve degree is at most 204, and the coefficient dimension is at
most 205. Its certified necessary ratio is only 0.043174443304.

The original cubic osculating curve at the same ambient dimension has degree
60 and 61 coefficients. Without presuming full nc rank, a monomial
degeneration proves that its actual gate is at least 29,038 below its nc rank.
Its certified necessary ratio is only 0.024728038835.

All theorem-level assertions below hold over the intended prime field above
`2^250`. The support-matching proofs themselves are characteristic independent.
The dense modular observations are explicitly separate from these proofs.

## 1. A support-graph nc-rank lemma

Let H be a set of three-element subsets of `[n]`, let `n=2a+3`, and set

    R_H = span{e_I wedge - : I in H}
          : Lambda^a V -> Lambda^(a+3) V.

Both matrix sides have dimension `B=binom(n,a)`. The full diagonal torus of
V preserves R_H. Its source weights, indexed by a-subsets, are all distinct.
The canonical maximum-defect, maximum-dimension shrunk subspace is unique,
hence invariant under this torus. It must therefore be a coordinate subspace.
For any coordinate source family S, its image under R_H is precisely the
coordinate span of all target subsets `J=I union U`, with `I in H`, `U in S`,
and `I intersection U` empty. Each monomial coefficient maps a basis vector
to one signed basis vector or zero, so this image statement has no cancellation.

Consequently Hall's theorem identifies nc rank exactly with the maximum
matching size of this bipartite support graph. Using the volume pairing,
identify a target `(a+3)`-subset with its complementary a-subset. The graph
then has the same vertex set on its two sides, with an edge

    U -> [n] \ (U union I)     whenever I in H and U intersection I is empty.

This is a noncommutative-rank statement. A support matching does not imply
scalar invertibility; odd exterior operators can have unavoidable scalar
kernels even when the support graph has a perfect matching.

The retained implementation verifies the matched map as an actual injection:
all images are distinct, every matched pair is an allowed edge, and the
inverse matching agrees. Smaller cyclic results retain a SHA-256 digest of
the verified permutation. The two largest n=23 calculations additionally retain
**the actual matching arrays**, and the deficient linear case retains its
**actual Hall-source set**, in portable compressed artifacts.

The [independent verifier](matching_certificates.py) reconstructs the graph,
checks every matched edge and injectivity, and computes the full neighborhood
of the supplied Hall set. It uses no augmenting-path search. Thus the n=23
proofs are independently checkable in about 2.5 seconds from the saved
witnesses. The [manifest](portable_certificate_manifest.json) records payload
and compressed-file SHA-256 digests; [verification output](portable_certificate_verification.json)
records the checked dimensions. See the [independent audit](independent_audit.md).

## 2. Cyclic local cubic supports

Let H_n consist of all triples contained in one cyclic interval of length
four in `Z/nZ`:

    H_n = { {i+j mod n : j in I} : i in Z/nZ, I subset{0,1,2,3}, |I|=3 }.

There are `3n` distinct directions for `n>=7`; at n=5 there are ten.
The exact matching calculation gives:

| n | a | B | Monomial directions | Verified matching size |
|---:|---:|---:|---:|---:|
| 5 | 1 | 5 | 10 | 5 |
| 7 | 2 | 21 | 21 | 21 |
| 9 | 3 | 84 | 27 | 84 |
| 11 | 4 | 330 | 33 | 330 |
| 13 | 5 | 1,287 | 39 | 1,287 |
| 15 | 6 | 5,005 | 45 | 5,005 |
| 17 | 7 | 19,448 | 51 | 19,448 |
| 19 | 8 | 75,582 | 57 | 75,582 |
| 21 | 9 | 293,930 | 63 | 293,930 |
| 23 | 10 | 1,144,066 | 69 | 1,144,066 |

It follows that `psi(R_H)=B` for these dimensions. This finite result is not
extrapolated to arbitrary n. Proving a matching for all odd n remains a
concrete combinatorial question. Ordinary Kneser Hamiltonicity does not settle
it, since H_n permits only a particular subgraph of the Kneser support graph.

The n=19 calibration took about one second; n=21 took about six seconds;
n=23 took about forty seconds. No ambient exterior matrix or matrix blowup
was constructed. Larger n were not attempted because the vertex count grows
exponentially, and a structural proof is preferable to that computational cost.

## 3. One polynomial curve, not a union of unrelated curves

The monomial coefficient space R_H is useful as an nc-rank witness, but it is
not enough to claim that its decomposable locus admits one spanning curve.
We instead construct a slightly larger, explicitly valid coefficient space.

Enumerate the triples as `I_j=(i_j1,i_j2,i_j3)`, for `0<=j<m=|H_n|`, and
choose m distinct field points t_j. For each k=1,2,3, let v_k(t) be the
vector-valued Lagrange interpolation polynomial of degree at most m-1 with

    v_k(t_j)=e_(i_jk).

Then

    phi(t)=v_1(t) wedge v_2(t) wedge v_3(t)

has degree at most `D=3(m-1)`, and `phi(t_j)=e_(I_j)`. Let S be its formal
coefficient span. It contains every H_n monomial form, so its wedge tester
contains R_H and therefore has full nc rank B in the verified dimensions.
At least one Plucker coordinate is nonzero as a polynomial; hence phi is
generically nonzero and decomposable. Its actual matrix rank is exactly

    r=binom(n-3,a).

This gives a legitimate single polynomial curve with

    dim S <= D+1,
    degree <= D,
    psi(S wedge -)=B.

It is not asserted that S equals the monomial space R_H. The extra directions
can increase scalar and padding ranks, and are retained in the construction.
At n=23, `m=69`, `D=204`, and `dim S<=205`, all far below the slot cap.

The Lagrange denominators use only distinct differences among m points and
are invertible over the intended field. Evaluation values lie in the formal
coefficient span without an algebraic-closure qualification.

## 4. Koszul amplification remains admissible

Tensor this tester with `K_(p;2p+1)`. Tensoring two nc-full spaces preserves
full nc rank: tensor their invertible matrix-blowup witnesses and reorder
factors. No scalar-full hypothesis is needed. The resulting tester has

    N=binom(2p+1,p)B,
    psi=N,
    actual curve rank=binom(2p,p)binom(n-3,a).

Multiply the three-vector curve above by the outer vector

    u(t)=sum_(i=0)^(2p) t^((D+1)i) f_i.

The exponent intervals are disjoint, so the coefficient span is exactly
`F^(2p+1) tensor S`. Its degree is at most `(2p+1)(D+1)-1`. The runner checks
both the matrix-size cap and this original-degree/slot cap separately.
For example, at n=23,p=23:

    N = 18446693477654742300 < 2^64,
    degree <= 9634,
    coefficient dimension <= 9635,
    curve rank = 1521175727508465600.

Thus a substantial amplified family fits both practical constraints. This
is an admissibility result, not a claim about its currently unknown generic
padding rank. The old unrestricted-amplifier asymptotic theorem cannot simply
be transferred to these small parameters.

## 5. Actual upper-response evaluation

The new coefficient space S is a subspace of all cubic forms, so every
proved generic scalar or padding upper bound for the full cubic-form tester
remains an upper bound for S. This does not require the specialized kernel
witness used to establish that full-space bound to lie inside S: maximum
rank over S is bounded above by maximum rank over the full space.

The displayed curve has rank r, so the standard actual-gate inequality gives
`gamma<=rho(S)+r`. Combining it with the full-space scalar upper bound and
[nonfree cubic-syzygy padding upper bound](../../fifth_pass/nonfree_syzygies/README.md)
gives:

| n | psi=B | Curve-degree upper bound | Gate upper bound | Padding upper bound | Necessary-ratio certificate |
|---:|---:|---:|---:|---:|---:|
| 21 | 293,930 | 186 | 289,615 | 2,939,250 | 1726/117567 = 0.014680990414... |
| 23 | 1,144,066 | 204 | 1,094,684 | 11,439,510 | 98764/2287557 = 0.043174443304... |

These are genuine actual-gate deficits in low-degree, full-nc testers. Their
necessary-ratio certificates are weak and do not approach 1.24437. There is
no exclusion of their actual responses, either: improving the restricted
padding upper bound could change the conclusion. The amplified cases are
recorded as admissible but are not assigned unsupported adverse certificates.

## 6. Progress on the original cubic osculating restriction

For comparison, let

    phi_osc(t)=v(t) wedge v^[1](t) wedge v^[2](t),
    v(t)=(1,t,...,t^(n-1)).

Its coefficient space has dimension `3n-8`, degree `3n-9`, and pure rank
`binom(n-3,a)`. The [earlier common-kernel result](../../third_pass/osculating_odd_forms/cubic_common_kernel_vanishes.md)
did not prove full nc rank.

Give coordinate e_i weight i^2 and rescale each coefficient after the induced
diagonal degeneration. For each fixed index sum, its unique minimum-weight
triple is one of

    (i,i+1,i+2), (i,i+1,i+3), (i,i+2,i+3).

The Vandermonde coefficient is nonzero in the intended characteristic.
The limit is a monomial space with `3n-8` independent directions, now on a
linear interval rather than a cycle. The support lemma gives a rigorous nc
lower bound for the original osculating space. The limit has a defect; that
is not evidence of a defect in the original space, since rank can decrease
under degeneration.

At n=23, exact matching plus a Hall witness gives rank 1,123,722 for this
limit. Therefore the original osculating tester satisfies

    1123722 <= psi <= 1144066,
    gamma <= 1094684,
    tau <= 11439510,
    degree=60, coefficient dimension=61.

In particular `psi-gamma>=29038` is proved without assuming full nc rank.
Using the lower nc bound in the joint inequality gives the necessary ratio

    58076/2348589 = 0.024728038835... .

The first matching at n=23 took 155 seconds; independent regeneration took
about 150 seconds. No larger matching was run. The portable artifact contains
1,123,722 matched edges and a Hall set of 332,233 source vertices. Its complete
neighborhood has 311,889 vertices, proving the defect 20,344. The independent
verifier checks both bounds directly from the saved arrays. The old full-space
upper responses then certify the actual osculating curve's deficit.

### Small osculating cases are excluded

Separate homogeneous-mask computations give lower scalar/gate certificates
for n=5,7,9,11,13. Source-index weights split them into blocks of size at most
73. Exact rational elimination has maximum pivot-numerator bit length 109;
all pivots therefore remain valid in every prime above `2^250`.

| n | Scalar lower | Actual pure-gate lower |
|---:|---:|---:|
| 5 | 2 | 6 |
| 7 | 21 | 21 |
| 9 | 80 | 94 |
| 11 | 319 | 336 |
| 13 | 1,200 | 1,304 |

For the generic rank b, use the supplied universal bound

    tau >= 6b - 7(b-rho)/36.

Its nonnegative additional term is omitted deliberately, so a scalar lower
bound may safely replace rho. With certified scalar R and gate G, the joint
lower bound at c=1.24437 is decreasing as b increases. Thus substituting the
ambient upper bound `b<=B` is safe, even without a full-nc theorem. Rounding
padding upward to an integer, every row in the table satisfies the local
inequality. The osculating coefficient representation is the irreducible
SL2 Cartan module: every nonzero coefficient degenerates to the highest
pure mark. Consequently this gate lower bound, and each exclusion, holds
for every spanning curve of the same coefficient space.

The separate dense probes through n=15 are only modular observations.
Their apparent ranks are never used as generic upper bounds or as
large-characteristic certificates.

## Reproduction and saved files

To check both largest matching certificates without rerunning the search:

    python3 research_log/seventh_pass/restricted_curve_families/portable_certificate_runner.py

The combined compressed witnesses occupy about five MB. Their payload is a
JSON header, little-endian signed 32-bit matching indices, and unsigned
32-bit Hall-source indices. Vertex order is the explicit Python combinations
order. To regenerate both witnesses and then verify them, use:

    python3 research_log/seventh_pass/restricted_curve_families/portable_certificate_runner.py --generate

This takes about three minutes. The other exact runners are:

    python3 research_log/seventh_pass/restricted_curve_families/cyclic_family.py
    python3 research_log/seventh_pass/restricted_curve_families/osculating_weight_certificate.py
    python3 research_log/seventh_pass/restricted_curve_families/osculating_deficit.py

The cyclic runner constructs and independently verifies every matching;
its complete default run takes about one minute. The small homogeneous-mask
certificates take about two seconds. The deficit runner uses saved exact
matching data and takes less than one second. To regenerate the slower
linear-interval degeneration matching:

    python3 research_log/seventh_pass/restricted_curve_families/local_triple_matching.py --max-n 23

`coherent_matching_search.py` retains exploratory alternative degenerations;
`osculating_gate_probe.py` retains dense modular observations and uses the
existing NumPy environment. No new package was installed.

The Kneser-graph literature search returned Merino, Mütze, and Namrata,
[*Kneser graphs are Hamiltonian*](https://arxiv.org/abs/2212.03918). Its PDF
is saved in `literature/merino_muetze_namrata_kneser_hamiltonian_2212.03918.pdf`.
It concerns the full Kneser graph and is background only; its theorem is not
used to assert matching in our cyclic local-support subgraph.

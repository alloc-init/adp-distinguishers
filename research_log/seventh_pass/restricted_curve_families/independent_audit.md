# Independent audit of the short-curve restricted families

2 November 2026. The construction, full-nc cyclic certificates, osculating
nc lower bound, and upper-response directions pass the audit. The largest
support witnesses are now retained as portable arrays and independently
verified without repeating their searches. No generic scalar upper bound
is inferred from a sampled rank, and no full nc rank is assumed for the
n=23 osculating space.

## Torus, shrunk subspaces, and matching

For a matrix space T let `delta(U)=dim U-dim T(U)`. Its maximum-defect
subspaces are closed under sum and intersection: the usual dimension
identity and `T(U intersection W) subset T(U) intersection T(W)` give
supermodularity of delta. Thus there is a unique maximum-dimensional
subspace with maximum defect. Every symmetry of T preserves it.

For a monomial exterior coefficient space, the full diagonal torus is
such a symmetry. Its source weights are the distinct a-subsets, so the
canonical shrunk subspace must be coordinate. The image of any coordinate
source subspace is exactly its coordinate neighbor span: each coefficient
maps each source basis vector to one signed target basis vector or zero.
This checks both directions of the graph reduction, not merely a support
upper bound. The shrunk-subspace formula for nc rank and the deficiency
form of Hall's theorem then identify nc rank with matching size.

The argument works in every characteristic. It does not identify scalar
rank with matching size. In particular the square-zero identities for odd
exterior multiplication remain compatible with full nc rank.

## Portable n=23 witnesses and direct verification

The original large outputs retained only matching digests or Hall counts.
Those alone did not permit an independent check of individual vertices.
This audit regenerated both n=23 witnesses once and added:

- `local_n23_matching.bin.gz`: the complete partial matching and Hall-source
  vertex indices, compressed to 2,688,573 bytes;
- `cyclic_n23_matching.bin.gz`: the complete perfect matching, compressed
  to 2,321,492 bytes;
- `portable_certificate_manifest.json`: payload/file hashes and counts;
- `matching_certificates.py`: a direct verifier, with no matching search;
- `portable_certificate_runner.py`: independent graph reconstruction and
  verification, with optional `--generate` to repeat the slower searches.

The payload format records the graph, n, a, and exact vertex ordering in
a JSON header. It then records little-endian signed 32-bit matching indices
(`-1` means unmatched), followed by unsigned 32-bit Hall-source indices.
The manifest is independent of the parameter-screen JSON files, so a smaller
screen rerun does not discard the portable proof metadata.

For verification, the cyclic triples are reconstructed by exhaustively
checking the cyclic interval condition on every triple. The linear triples
are reconstructed independently by minimizing the sum of coordinate squares
at each fixed index sum. These checks do not use the generating runners'
triple formulas. Every edge is then checked by disjointness and membership
of its three-element complement in the reconstructed support; target
indices must be distinct.

For the linear case, the verifier also reconstructs the entire neighborhood
of the supplied Hall-source set. The results are:

| Graph | Verified matching | Hall source | Hall image | Exact defect |
|---|---:|---:|---:|---:|
| Linear osculating degeneration | 1,123,722 | 332,233 | 311,889 | 20,344 |
| Cyclic support | 1,144,066 | — | — | 0 |

The local search reproduced the original rank and defect in about 150
seconds. The regenerated cyclic permutation has exactly the previously
retained SHA-256 digest `08e2630209f70bcbe07c75a11ee42fc7de07a7133377a5b47729d757d9e4d12a`.
Direct verification of both saved witnesses takes about 2.5 seconds.
The [verification output](portable_certificate_verification.json) records
all checked counts and payload hashes.

The cyclic matching ranks and retained permutation digests for n=5,7,...,21
were also independently regenerated. No claim about larger n is made.

## The interpolation curve and its span

At each interpolation node t_j, the three interpolating vector polynomials
take three distinct basis vectors in ascending order. Their wedge equals
the selected monomial exactly. Every evaluation of a polynomial vector
lies in its formal coefficient span, so the actual single-curve span S
contains the whole monomial witness space H. This proves nc fullness of S
without claiming S=H or that the decomposable locus of H alone is irreducible.

Each vector polynomial has degree at most m-1, hence the wedge curve has
degree at most 3(m-1). It is generically nonzero because it is nonzero at
all chosen nodes. Its actual wedge-map rank is therefore exactly
`binom(n-3,a)`. There are ample field points for the interpolation: m<=69
in the checked range, and the intended characteristic exceeds 2^250.

For amplification, separating outer exponents into intervals of length
D+1 proves that the coefficient span is precisely `F^(2p+1) tensor S`.
Tensoring invertible matrix-blowup witnesses proves full nc rank. The
independently checked n=23,p=23 arithmetic is

    size = binom(47,23)binom(23,10)
         = 18446693477654742300 < 2^64,
    degree <= 47*205-1 = 9634,
    rank = binom(46,23)binom(20,10)
         = 1521175727508465600.

These verify the actual dense-slot bound, not merely coefficient dimension.

## Osculating degeneration and characteristic

For each coefficient index sum, the weight `sum i^2` has a unique minimum
among distinct increasing triples. The resulting supports are exactly the
three displayed local patterns. Independent exhaustive checks verify this
for every odd n=5,...,23. Diagonal coordinate weighting and individual
coefficient rescaling produce a regular monomial limit. Away from the
limit these are changes of source/target basis and coefficient basis.

Every matrix-blowup rank is lower semicontinuous under this degeneration,
so nc rank of the original space is at least nc rank of the monomial limit.
The Wronskian coefficients are Vandermonde products divided by two; their
factors are smaller than n, hence nonzero over the intended field. The
3n-8 different index sums also prove coefficient independence and degree
3n-9 directly.

The n=23 limit has nc rank 1,123,722 by the two matching/Hall bounds above.
Only the inequality `psi(original)>=1123722` is used. The limit's defect
does not prove a defect of the original osculating tester.

## Upper-response restriction and use of a lower nc bound

For S contained in the full cubic coefficient space,

    rho(S)<=rho(full),       tau(S)<=tau(full).

Therefore every proved full-space upper response remains a valid upper
bound after restriction. The full-space kernel witness used to prove that
bound need not itself survive inside S. Its role was to establish the
full-space maximum rank, after which monotonicity suffices. The actual
marked curve remains decomposable, with the same rank r, so
`gamma<=rho(S)+r` gives the retained gate upper bound.

If only `psi>=b0` is known, and `gamma<=G`, `tau<=Q`, then for c>=0

    4gamma+c tau-(4+6c)psi
       <=4G+cQ-(4+6c)b0.

Hence, when b0>G and Q>6b0, the actual necessary ratio is at least
`4(b0-G)/(Q-6b0)`. This remains valid even if the true nc rank is larger;
it makes no substitution of the ambient size for an unproved nc rank.
The independently checked n=23 quantities give

    b0-G=1123722-1094684=29038,
    4(b0-G)/(Q-6b0)=58076/2348589=0.024728038835... .

For the cyclic full-nc family they instead give
`98764/2287557=0.043174443304...`. Neither is near the existing barrier.
The amplified cyclic cases have no unsupported adverse-ratio assignment.

## Small osculating exclusions

The exact rational homogeneous-block calculations for n=5,7,9,11,13 were
rerun and agree with the retained scalar/gate lower certificates:
`(2,6),(21,21),(80,94),(319,336),(1200,1304)`. The largest pivot numerator
is 390245583531047560692766965930014, with bit length 109. The usual pivot
argument therefore transfers these ranks to every prime above 2^250.

The residual gate matrix correctly restricts source columns to subsets
intersecting {0,1,2} and target rows to subsets not containing {0,1,2}.
These are respectively the kernel of the marked wedge map and its
cokernel quotient. Thus its rank contributes to the exact formula
`2r+rank(Y:ker P->coker P)`.

The omitted term in the universal padding bound is nonnegative. After
using the certified scalar lower bound, the resulting joint lower bound
is decreasing in the unknown nc rank b; substituting b<=B is safe.
Integer rounding preserves this monotonicity. The coefficient SL2 module
is irreducible in the stated characteristic, and every nonzero coefficient
degenerates to the highest pure mark, so the gate lower certificates extend
to every spanning curve of the same osculating space.

[Independent arithmetic records](independent_arithmetic_checks.json) retain
the convex-minimum checks, amplified dimensions, small rational ranks, and
cyclic digest comparisons. No new package was installed.

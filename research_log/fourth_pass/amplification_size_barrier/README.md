# A matrix-size barrier for the amplification proof

2 November 2026. This pass enforces the user's practical tester-size ceiling
`N<=2^64`, separately from the degree-below-characteristic requirement.
The following is a limitation of the almost-free-module proof. It is not
an exclusion theorem for the actual scalar or padding responses of the
underlying testers.

## 1. Nonzero top products require large ambient spaces

Consider the multigraded family from
`../../third_pass/odd_wedge_amplification/multigraded_family.md`.
Let `m=2p+1`, `d=binom(m,p)`, `s=5m`, and let the auxiliary blocks be

    Z = tensor_l Λ^(q_l) V_l,
    dim V_l=2a_l+q_l,
    Q=sum_l q_l odd,
    N=d product_l binom(2a_l+q_l,a_l).

The padding upper bound embeds free modules for an exterior algebra with
`s` generators. Its socle acts as the product of those `s` coefficient
forms. If any block has `2a_l+q_l < s q_l`, that product is identically
zero on the entire multigraded algebra. Every free-module multiplicity
`h_j` used by this proof is then zero. The resulting padding upper bound
is only `τ<=10N`.

Consequently a necessary condition for a nontrivial padding bound from
this method is

    a_l >= h q_l for every l,       h=(s−1)/2.

The central binomial coefficient increases with `a_l` at fixed `q_l`.
At the minimum, `2a_l+q_l=s q_l`, and choosing `h` elements from each of
`q_l` disjoint sets of size `s` proves

    binom(s q_l,h q_l) >= binom(s,h)^(q_l).

It follows that every member with a nonzero top product satisfies

    N >= d binom(s,h)^Q.                                  (1)

For `p>=2` and odd `Q>=3`, the smallest right side is

    10 binom(25,12)^3
      = 1,406,323,374,040,270,000,000 > 2^64.               (2)

Both `d` and `binom(5(2p+1),(5(2p+1)−1)/2)` increase with `p`,
so (2) covers all larger parameters and all partitions of `Q` into
multidegrees. The single odd-form family is included as one block.

Thus **throughout this core amplified family with `p>=2,Q>=3`, no
nonzero free-module padding kernel is available within `N<=2^64`**.
Since `γ>=0`, the trivial padding upper bound gives the normalized joint
upper estimate `4γ/N+4c−4`, which cannot certify a negative response for
`c>=1`. Sharper weighted errors or shorter coefficient-spanning curves do
not remove this obstruction: the top product itself vanishes.

This result does not claim that `τ=10N`, or that a different proof cannot
produce a useful kernel. It identifies a concrete reason the previous
amplification certificates sit far outside the practical size scale.

## 2. The remaining two-vector-factor cases

For one vector block, `Q=1`, the full coefficient space is the product of
central exterior testers `K_(p;2p+1) tensor K_(a;2a+1)`. The top product
can survive at practical size. When `n=2a+1>=s=5m`, generic coefficient
vectors span an `s`-dimensional subspace. The entire exterior algebra is
then a free module over its exterior algebra, so the decomposition is
exact, not an asymptotic approximation.

Let `κ_j` be the canonical padding rank at fermion degree `j`, and let
`K_j=10d binom(s,j)−κ_j`. Then

    τ = sum_j κ_j binom(n−s,a−j).                          (3)

These are exact characteristic-zero ranks and hence valid upper bounds
in every characteristic, by reduction of the fixed integer matrices.
The full nc-rank statement is characteristic independent.

For scalar rank, symplectic Lefschetz on the paired vector variables gives

    ρ = d sum_j min(binom(m,j),binom(m,j+1))
                                  binom(n−m,a−j).         (4)

The actual spanning pure-tensor curve has

    r=binom(2p,p)binom(2a,a),       γ<=ρ+r.                 (5)

The graded Kostant calculation already proved in
`../../third_pass/odd_wedge_amplification/exact_weighted_kernel.md`
computes the individual `K_j`. The script here retains their fermion
strands instead of summing them into one weighted moment.

Writing `H_i(j)` for cohomology in the strand whose middle-domain fermion
degree is `j`, rank-nullity in that complex gives

    K_j = 5 binom(m,p−1)binom(s,j−1)
          −binom(m,p−2)binom(s,j−2)
          +H_0(j)−H_1(j)+H_2(j).

Each Kostant summand indexed by the GL5 weight `μ` lies in strand
`j=s+2−|μ|`. Thus no unverified multiplicity-map rank is substituted.

## 3. Exact finite check

`central_pair_bounds.py` enumerates all 70 pairs with `p>=1`, `n>=5m`,
and `N<=2^64`. Its retained exact rational bound is

    C=4(N−ρ−r)/(τ−6N).

The largest positive value is

    p=1, a=32, N=10,829,142,651,024,398,610,
    C=2094783554/26718134765 = 0.0784030611577... .

The scan evaluates representation dimensions and short binomial sums in
about 0.05 seconds, never constructing the enormous ambient matrices.
A negative `C` indicates that this gate upper bound supplies no deficit.
No tested member improves the previously supplied ratio near 1.24437.
This conclusion concerns the stated upper-bound certificate, not optimal
actual gate ranks or all testers at this size.

For `n<s`, the top-product free-module method again supplies no padding
kernel. For `p=1,Q=3`, which escapes the general `p>=2` barrier, the
independent scan in `../finite_odd_forms/small_amplifier.py` covers the
remaining single-block practical cases and gives no larger obstruction.
The separate scan in `../finite_odd_forms/multigraded_cubic.py` covers all
191 potentially nonzero-top-product cases for partitions (3), (2,1), and
(1,1,1), modulo permutations of equal blocks. It likewise gives no stronger
certificate. These are bounds on the proof method, not actual-rank exclusions.
Odd `Q>=5`
at `p=1` already violates (1) if the top product is nonzero.

Rectangular Schur sectors have smaller central dimensions and are not
covered by (1). They are treated separately in `../rectangular_sectors/`.

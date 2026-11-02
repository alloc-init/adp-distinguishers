# Finite odd-form witnesses under a 2^64 matrix-size ceiling

2 November 2026. This pass sharpens finite upper bounds for the unamplified
odd-form tester without constructing its matrices. The sharper bounds do
**not** produce a new obstruction above the supplied approximately 1.24437
ratio at the user's matrix-size scale. This is a limitation of these
certificates, not a lower bound on the actual padding response or an
exclusion theorem for the family.

The square tester is

    T_(a,q): Λ^q V → Hom(Λ^a V, Λ^(a+q)V),
    n=dim V=2a+q, q odd, B=binom(n,a),

with full nc rank B and actual decomposable-curve rank r=binom(2a,a).
Those facts and the free-exterior-module argument are proved in
[the original theorem](../../third_pass/odd_exterior_forms/theorem.md).
Here we allow a>=q; the older a>=5q restriction is unnecessary once
out-of-range exterior dimensions and product ranks are interpreted as zero.

## 1. A common symplectic form gives explicit product witnesses

Let s be odd with s<=n. Split

    V=span(v_1,...,v_s) direct-sum W,
    dim W=n−s even,

and let ω be a nondegenerate 2-form on W. Put t=(q−1)/2 and

    φ_i=v_i wedge ω^t.

Then

    φ_1 wedge ... wedge φ_s
        =v_1 wedge ... wedge v_s wedge ω^(st),

up to a nonzero sign. Multiplication by this product kills every source
component containing a v_i. On the remaining Λ^k W it has exactly the rank
of multiplication by ω^(st). Consequently the generic product rank is at
least

    H_symp(n,q,s,k)
      =min{binom(n−s,k),binom(n−s,k+s(q−1))}.             (1)

As usual, a binomial outside its natural range is zero. Formula (1) is
valid in characteristic zero or characteristic greater than n.

For completeness, the needed exterior Lefschetz statement has an elementary
linear-algebra proof. Choose symplectic pairs e_i,f_i, write
ω=sum_i e_i wedge f_i, and pair wedge by ω with the sum of contractions
in the opposite order. Together with the degree operator they form sl2.
Each two-dimensional pair's exterior algebra consists of one two-term
sl2 string (1,e_i wedge f_i) and two trivial strings (e_i,f_i). Tensoring
these strings decomposes ΛW into strings symmetric about its middle degree.
Thus every power of wedge by ω has the smaller of its source and target
dimensions as rank. The coefficients in the string decomposition and its
raising powers only require nonvanishing integers at most dim W; the stated
characteristic bound suffices.

Use s=1,k=a−q to lower-bound the preceding scalar differential. Since an
odd form squares to zero, its image lies in the kernel of the central
tester. Therefore a preceding-rank lower bound L gives

    ρ(T)<=B−L,        γ<=B−L+r.                           (2)

Use s=5,k=a−jq to lower-bound the free-module multiplicity h_j for each
j=0,...,5. The simultaneous validity of these rank bounds follows from
intersecting finitely many nonempty open conditions on the five forms.
The witnesses establishing distinct conditions need not be the same tuple.

## 2. Disjoint volume sums give a second explicit bound

In a direct sum of m disjoint q-dimensional blocks, let φ be the sum of
their volume forms. For a single block, wedge by its volume has one
two-term free summand, in degrees 0 and q, and zero differential on all
intermediate degrees. Its homology polynomial is

    H_q(z)=(1+z)^q−1−z^q.

For m blocks, the tensor-product differential is wedge by the sum of the
volumes. The Künneth decomposition over a field gives homology H_q(z)^m.
It follows that the rank of this differential from degree k is the
coefficient of z^k in the polynomial

    F_(q,m)(z)=[(1+z)^(qm)−H_q(z)^m]/(1+z^q).           (3)

This quotient is a polynomial with nonnegative integer coefficients: it
counts the source degrees of the two-term free summands. The argument
works in every characteristic, including characteristic two. Additional
unused exterior variables multiply the rank polynomial by (1+z)^r.

For a product of five forms, assign m_i whole q-blocks to form i and let
r=n−q sum_i m_i be unused variables. The product has rank from degree k
equal to

    [z^k](1+z)^r product_(i=1)^5 F_(q,m_i)(z).            (4)

The script checks every unordered allocation of floor(n/q) blocks among
the five forms. This is an optimization of this particular witness class;
it is not claimed to optimize all possible five-form specializations.

## 3. The canonical five-generator kernels are already exact

On a free exterior module, the padding operator is

    D_j=sum_i(e_i wedge −) tensor(z_i wedge −):
        Λ²F^5 tensor Λ^jF^5 → Λ³F^5 tensor Λ^(j+1)F^5.

It is multiplication by a symplectic 2-form on the ten-dimensional direct
sum, up to fixed tensor-sign conventions. The Lefschetz injection or
surjection preserves the displayed bidegrees. Hence in characteristic zero
(and here in characteristic greater than ten),

    rank D_j=10 min{binom(5,j),binom(5,j+1)}.

The kernel dimensions at j=0,...,5 are exactly

    0, 0, 0, 50, 40, 10.

Thus the older dimension-forced free-module kernel counts have no missing
kernel in the low degrees. Improving the multiplicities h_j, or finding
kernels outside those free modules, is necessary to strengthen this route.

For each j, take the maximum of the common-symplectic witness (1), the
disjoint-block witnesses (4), and the earlier multilinear nc-rank bound.
All these generic lower bounds hold simultaneously. The free-module socle
argument gives the rigorous upper bound

    τ<=10B−50h_3−40h_4−10h_5.                            (5)

No sampled matrix rank is used as an upper bound.

## 4. Exact finite scan and outcome

The scan covers all 174 integer pairs with

    q>=3 odd, a>=q, binom(2a+q,a)<=2^64.

The q loop stops once binom(3q,q)>2^64; the a loop stops at its first
oversized binomial. Thus the specified finite domain is exhausted.
This does not address a<q or other tester families.

The best combined certificate occurs at q=3,a=32,n=67:

    γ/B <= 0.715271031129805,
    τ/B <= 9.689579065047936,
    certified necessary c >= 0.308684501782315.

The decimals above are outward bounds; exact integers and fractions are
retained in the JSON. The q=5 and q=7 maxima of the implemented bound are
approximately 0.11421928 and 0.02304974. None improves the existing
approximately 1.24437 family.

The common-symplectic witness alone gives only about 0.210 at q=3,a=32.
The disjoint cubic-volume sum improves the scalar deficit substantially;
the padding estimate remains too weak. This makes the finite-size issue
concrete: the asymptotic free-module multiplicities are not close to their
limiting proportions for these small ambient exterior dimensions.

Reproduction from the repository root:

    python3 research_log/fourth_pass/finite_odd_forms/finite_witness_bounds.py --bits 24 --optimize-blocks --out calibration_24.json
    python3 research_log/fourth_pass/finite_odd_forms/finite_witness_bounds.py --bits 64 --optimize-blocks

The 24-bit calibration took approximately 0.005 seconds. The complete
64-bit arithmetic scan took approximately 0.05 seconds. No new package was
installed and no large matrix was constructed.

The literal curve degree n^q−1 is also far below the 256-bit field size for
every scanned case. This is checked separately from the matrix-size bound;
the two constraints are not interchangeable.

## 5. The small single-block amplifier p=1,q=3

The parent investigation identified a simple size obstruction to using
the full free-module method at p>=2,q>=3: its 5(2p+1)-form product has
exterior degree 5(2p+1)q, which must be no larger than n. Even the smallest
p=2,q=3 then requires a>=36 and matrix size
10 binom(75,36)>2^64. The p=1,q=3 case can still have a nonzero product
within the size ceiling, so it was checked separately.

For p=1, the universal padding module has 15 exterior generators. The
already audited graded Kostant formula gives canonical kernel dimensions
at internal degree J=0,...,15 equal to

    0, 5, 75, 525, 2275, 6825, 17640, 38150,
    60540, 66885, 51415, 27825, 10575, 2705, 420, 30.

Their sum is 285890, agreeing with the retained ungraded canonical rank.
The script computes them from the graded cohomology sums, not from a
large matrix or a fitted pattern. Specifically, for m=3,s=15,

    K_J=5 binom(m,p−1)binom(s,J−1)
        −binom(m,p−2)binom(s,J−2)+H_0(J)−H_1(J)+H_2(J),

where the cohomology strand has J=s+2−|μ|. The formula and grading are
proved in [the weighted kernel note](../../third_pass/odd_wedge_amplification/exact_weighted_kernel.md).
The integral universal matrices ensure that these characteristic-zero
kernel counts remain valid lower bounds in positive characteristic.

Use (1), (3), and the multilinear nc estimate for products of three and
fifteen cubic forms. The scalar canonical kernels at the three-generator
degrees 2,3 are 6,3, so

    ρ<=N−6h_2^(3)−3h_3^(3),       N=3 binom(2a+3,a),
    γ<=ρ+2 binom(2a,a),
    τ<=10N−sum_J K_J h_J^(15).

All 29 cases a=3,...,31 are checked. The best certificate is at a=31:

    γ/N <= 0.929655207457798,
    τ/N <= 9.999960782173539,
    certified necessary c >= 0.070345482241431.

Again this does not improve the known obstruction, and says nothing
decisive about the actual ranks beyond the displayed bounds.
`small_amplifier.py/json` preserve the exact graded computation and all
finite certificates. The entire arithmetic run took approximately 0.067
seconds. The stated size obstruction for p>=2 concerns this particular
full-product proof method, not the actual padding ranks of those testers.

## 6. The other multidegree partitions of Q=3

The preceding single-block calculation does not by itself cover the
multigraded partitions (1,2) and (1,1,1). These are checked separately in
`multigraded_cubic.py/json`.

At p=1, a potentially nonzero padding top product has fifteen coefficient
factors. Each exterior block of degree q_l therefore requires a_l>=7q_l.
For every tuple meeting these inequalities and

    N=3 product_l binom(2a_l+q_l,a_l)<=2^64,

the script computes three-factor and fifteen-factor product-rank lower
bounds. It combines the exact multilinear Sylvester numerator for the
multigraded stages with a tensor product of the single-block witnesses.
For an odd-degree block the common-symplectic witness is (1). For an even
degree q_l=2, use the same nondegenerate symplectic form in every factor;
its s-fold product is ω^s and has rank

    min{binom(n_l,k_l),binom(n_l,k_l+2s)}.

Every tensor product of such coefficient choices is a valid specialization
of the full multigraded coefficient space. Its product rank is the product
of its factor ranks. This supplies a valid generic lower bound, regardless
of whether the specializing coefficient tensors are themselves generic.
The same canonical scalar kernels 6,3 and padding kernels listed above
then give the response upper bounds.

The full scan has 191 cases after removing permutations of identical
blocks and takes approximately 0.104 seconds:

| Multidegrees | Cases | Best a tuple | Best certified ratio |
| --- | ---: | --- | ---: |
| (3) | 11 | (31) | 0.07034548224143108 |
| (1,2) | 78 | (7,25) | 0.01714563268143376 |
| (1,1,1) | 102 | (11,11,11) | negative; no gate deficit certified |

Cases outside the nonzero-top-product dimension condition have no
fifteen-generator free-module contribution. That method then only gives
τ<=10N, which cannot certify a necessary c above one for any nonnegative
gate bound. Thus these additional finite calculations close the surviving
Q=3 part of the specified full-product certificate method under the size
ceiling. They do not exclude a stronger argument or an actual adverse
member of any of the multigraded families.

## Later pooled-block improvement

[Pooled volume witnesses](pooled_volume_witness.md) allow every coefficient
form to use all disjoint volume blocks. Their exact product-rank polynomial
strengthens the finite padding upper bound. A separate 174-case scan in
`pooled_volume_bounds.py/json` improves the strongest certified ratio to
0.38531041951242057, still below 1.24437. The earlier JSON remains intact
for comparison. Independent sparse exterior checks include this formula.

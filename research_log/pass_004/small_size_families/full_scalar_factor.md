# A full-scalar tensor factor excludes several small central Koszul amplifiers

2 November 2026. Proved finite-size bounds. This branch was investigated
while searching for a stronger obstruction below the practical tester
matrix-size cap 2^64. It gives an exclusion class rather than a new adverse
family. All gate statements retain the actual spanning curve.

Let R be an N-by-N coefficient space containing an invertible scalar
matrix. Let p>=1, m=2p+1, d=binom(m,p), and let

    T=K_(p;m) tensor R.

The tester is square of size b=dN and has full nc rank b: the subspace
K_(p;m) tensor A_0, with A_0 invertible in R, already has this nc rank.
The result applies to every polynomial or rational spanning curve in T;
the curve need not factor as a tensor product.

## 1. A scalar-rank lower bound for every actual gate

For any nonzero coefficient space S, let rho be its maximum scalar rank.
An actual spanning curve has triangular response

    gamma(S)>=rho+1.                                      (1)

Choose a rho-by-rho coordinate minor that is invertible at some member of
S. The projected curve spans the projected full-scalar coefficient space.
The determinant-translation theorem in
`research_log/pass_001/curve_degree/scalar_full_gate_any_characteristic.md` applies
to that projection, and restriction cannot increase gate rank. This proves
(1) in every characteristic, with no degree bound. It would be false for
an arbitrary fixed nonzero mark that does not come from a spanning curve.

In particular, choosing the coefficient R=A_0 gives

    rho(T)>=binom(2p,p)N,
    gamma(T)>=binom(2p,p)N+1.                              (2)

## 2. Exact padding response of one central exterior factor

Write t_p=rho(K_(2;5) tensor K_(p;2p+1)). In characteristic greater than
three,

    t_1=24,
    t_p/d=5(p+1)(11p^2-20p+6)
                   /[(2p+1)(2p-1)(2p-3)]       (p>=2).   (3)

Here is an actual-map proof, independent of representation multiplicities.
For p>=2, a generic 5-by-m coefficient array has rank five. Independent
basis changes reduce it to an identity array on a five-dimensional active
summand F_0 of F. Write F=F_0 direct-sum F_1. The padding operator is

    L=sum_(i=1)^5 (e_i wedge -) tensor(f_i wedge -).

On the summand with active exterior degree h in F_0, the source and target
are Lambda^2 E tensor Lambda^h F_0 and Lambda^3 E tensor Lambda^(h+1)F_0,
with multiplicity binom(m-5,p-h). The actual ranks for h=0,...,5 are

    10, 50, 100, 50, 10, 0.                               (4)

To prove (4), pair the five basis vectors e_i,f_i. Fix the sites occupied
by exactly one of e_i,f_i. On the remaining k<=5 sites, L adds one doubly
occupied pair, so it is the unsigned Boolean-lattice incidence map from
c-subsets to (c+1)-subsets. Every such map has full possible rank in
characteristic greater than three. The only square nontrivial middle map
is k=5,c=2. After complementing its output, it is the disjoint-pair
adjacency matrix on the ten two-subsets of a five-set. Its integer
determinant is 48. Indeed it is the Petersen graph adjacency matrix with
spectrum 3, 1 (multiplicity five), -2 (multiplicity four). The remaining
maps reduce to a complete-graph vertex/edge incidence map or its transpose,
which has full rank in odd characteristic, or to a rank-one endpoint map.
Thus the needed ranks hold over every field of characteristic >3.

Consequently

    t_p=sum_(h=0)^5 binom(m-5,p-h) times (4)_h,             (5)

with out-of-range binomial coefficients zero. Cancelling factorials in
(5) gives (3).

For p=1, reduce the generic 5-by-3 array to rank three and split E into
active dimension three and complement dimension two. The three summands
have ranks 3, twice 9, and 3, giving 24. The central 9-by-9 map is equivalent
to A maps to trace(A)I-A^transpose, which is invertible in odd characteristic.
In characteristic two its rank is eight, so t_1=22 instead.

## 3. A sufficient uniform ratio for this factor class

The separable specialization A_0 in R also gives

    tau(T)>=t_p N.

Combining this with (2), the normalized local joint inequality has margin

    4gamma+c tau-(4+6c)b
        >=N[-4(d-binom(2p,p))+c(t_p-6d)]+4.              (6)

In characteristic >3 this is at least four whenever c>=C_p, where

    C_1=2/3,
    C_p=4p(2p-1)(2p-3)/(7p^3+27p^2-58p+12), p>=2.       (7)

For p=1 the odd-characteristic proof needs no exclusion of characteristic
three, and characteristic two instead gives C_1=1. Thus every full-scalar
factor R in the smallest three-dimensional central Koszul amplifier is
excluded as a source of a ratio above the supplied 1.24437 obstruction,
regardless of N or the actual spanning curve.

Some exact values are:

| p | d | C_p |
|---:|---:|---:|
|1|3|2/3|
|2|10|2/5|
|3|35|2/3|
|4|126|28/33|
|5|462|105/106|
|6|1716|198/179|
|7|6435|2002/1665 = 1.202402...|
|8|24310|104/81 = 1.283950...|
|33|14226520737620288370|9009/4651 = 1.937002...|

In particular, no factor in this class with p<=7 can improve the supplied
threshold. For p>=8, these sufficient bounds alone leave room; they do not
construct an adverse tester or claim the thresholds are sharp.

## 4. Incorporate the 2^64 matrix-size ceiling

The dN<=2^64 constraint forces p<=33, because d increases strictly with p,
d_33<=2^64, and d_34>2^64. The function C_p increases strictly for integers
p>=2. This can be checked without a derivative: the numerator of
C_(p+1)-C_p, after multiplying by the two positive denominators in (7), is

    4320+11688x+11200x^2+4536x^3+656x^4,   x=p-2.

The denominators are positive since the denominator in (7) becomes
60+134x+69x^2+7x^3. Therefore every member of this full-scalar factor class
within the size cap satisfies the leading local inequality for

    c>=9009/4651 ~=1.937003.

This is an upper guarantee for this class, not a universal ADP theorem.
The finite assembled allocation has its additional coordinate cost; (6)
only gives the usual 4k-b leftover after k gates and padding at a ratio
covered by (7).

## Reproduction and limits

`full_scalar_factor.py` records exact rational formulas for p=1,...,33,
checks the discrete monotonicity identity and the dimension cutoff, and
builds the small universal padding matrices for p=1,2 as independent finite
arithmetic checks. Its modular ranks are lower certificates; exactness of
(3) is supplied by the active-pair decomposition above. No large matrix is
constructed.

A possible stronger family therefore needs either p>=8 with a carefully
structured full-scalar second factor, or a second factor that already has
its own scalar/nc deficit. Obvious commuting or almost-commuting algebras
with a low-rank actual curve are excluded by the next structural note.

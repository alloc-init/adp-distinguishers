# Catalan spectator blocks close the paired-family frontier

2 November 2026. This proves a padding lower bound for the paired Koszul
family and its diagonal-containing restrictions. It closes all 1,185 cases
left by the fifth pass, even without a coefficient cap. The earlier bounds
control the other parameters under matrix size `2^64`.

Throughout, `N<=2^64`. The field assumption is prime characteristic greater
than `2^250`, as in the retained three-site certificate. In particular the
characteristic exceeds every Boolean degree used below. The argument only uses lower bounds
on generic ranks. No sampled specialization supplies an upper bound.

## Statement and notation

Assume `1<=a<=(n-1)/2`, as in the fifth-pass paired family.
Let `m=2p+1`, `d=binom(m,p)`, and

    T = K_(p;m) tensor K_(a;n) tensor K_(n-a-1;n),
    L = binom(n,a) binom(n,a+1),       N=dL.

The paired factor has scalar rank L, so the full tester has nc rank N.
Use particle-hole duality in the last factor to write its source as
`Lambda^a V tensor Lambda^(a+1) W*`. Let eta_i replace W_i by V_i.
The eta_i commute, square to zero, and preserve total occupancy at every
site. They act on an active-site Boolean space by adding a site, with
coefficient +1. Fixed signs from the exterior identifications can be
absorbed into the basis: these replacements are even operators.

Write `t_p=rho(K_(2;5) tensor K_(p;m))`. Its exact formula is

    t_p/d = 5(p+1)(11p^2-20p+6) / [(2p+1)(2p-1)(2p-3)].

The previously certified three-site profile is

    R_3 = [30,450,3150,13650,40950,90045,147585,169079,
           147585,90045,40950,13650,3150,450,30,0].

Set

    X_3(p) = sum_j R_3(j) binom(m-15,p-j),
    Delta_p = X_3(p)-3t_p,
    Cat_r = binom(2r,r)/(r+1).

A binomial coefficient outside its natural range is zero. The entry
169079 is a field-uniform lower certificate, not an asserted exact rank.
Its [proof and small-block certificates](../../fifth_pass/new_quiver_families/paired_rank5_exclusion.md)
are reused without any new elimination.

For m>=20 and n>=2a+1, the new bound is

    tau(T) >= t_p L + Delta_p A(n,a),                 (1)

where

    A(n,a) = sum_(ell=0)^(a-1)
        binom(n,2a+1-2ell) binom(n-2a-1+2ell,ell) Cat_(a-ell-1).

One may always take the maximum of (1) and the old bound `t_p L`.
Delta_p is positive throughout the old frontier. Two special cases are

    A(n,2) = binom(n,5) + binom(n,3)(n-3),
    A(n,3) = 2 binom(n,7) + binom(n,5)(n-5)
                          + binom(n,3) binom(n-3,2).

The same inequality holds when the paired coefficient space is restricted
to any subspace containing n independent simultaneous diagonal rank-one
directions. Its nc rank is still N, since their sum gives a Lefschetz
isomorphism in the paired factor.

## The local Boolean lemma

Let B_r denote the square-zero commutative algebra on r generators,
graded by subset cardinality. Let L_B be multiplication by their sum.
Consider the local padding operator on k=2h+1 active sites:

    D = sum_(i=1)^k sum_(c=1)^5
          (f_c wedge) tensor (x_(i,c) wedge) tensor eta_i,

from

    Lambda^2 F^5 tensor Lambda^p F^m tensor B_k^h
      to Lambda^3 F^5 tensor Lambda^(p+1) F^m tensor B_k^(h+1).

For k=1 its maximum rank is exactly t_p. For k=3, choosing fifteen
independent x vectors gives rank at least X_3(p). For every odd k>=5,
with m>=20, its maximum rank is at least

    binom(k,h)t_p + Cat_(h-1) Delta_p.               (2)

Here is a proof of (2). Keep the first three site blocks distinct, and
set all the remaining 2h-2 site blocks equal to a fourth block:
`x_(i,c)=y_c` for i>=4. Choose the resulting twenty vectors independently.
On the spectator factor B_(2h-2), the operator is L_B.

The Boolean algebra decomposes into Lefschetz strings. In characteristic
greater than r, this follows directly from the tensor decomposition of
r copies of the two-dimensional sl2 representation. At each step,
`Sym^j F^2 tensor F^2 = Sym^(j+1) F^2 direct-sum Sym^(j-1) F^2`;
the splitting divides only by integers at most r. In B_(2h-2), the
one-dimensional strings in middle degree h-1 have total multiplicity

    binom(2h-2,h-1)-binom(2h-2,h-2) = Cat_(h-1).

Let P be their sum, and C the sum of the remaining strings. Both are
stable under L_B, and L_B vanishes on P. Consequently the specialized
padding operator is the direct sum of its actions on `B_3 tensor P`
and `B_3 tensor C`.

On the first summand, the source and target have active degrees one and
two. Every primitive spectator vector therefore contributes the old
three-site operator, of rank at least X_3(p). The unused outer directions
are already included in the convolution defining X_3(p).

For the second summand, further specialize the three active coefficient
blocks to equal the common spectator block. The operator now factors as

    [sum_c (f_c wedge) tensor (y_c wedge)] tensor L_(B_k).

The central map `L_(B_k):B_k^h -> B_k^(h+1)` is invertible: in every string of odd highest
weight it crosses the two central weights with a nonzero
integer coefficient of size at most k. Its restriction to the invariant
summand `B_3 tensor C` is therefore invertible as well. That summand's
central dimension is `binom(k,h)-3 Cat_(h-1)`. This further specialization
has rank exactly that dimension times t_p.

Rank cannot drop on passing from this further specialization to the
generic four-block tuple. All independent twenty-vector tuples form one
GL_m orbit, which is dense in the four-block parameter space. Such a
tuple simultaneously has the three-site lower rank on the first direct
summand and at least the displayed specialized rank on the second.
Adding them proves (2). This does not require 5k<=m.

For example, k=5 gives `X_3+7t_p`, and k=7 gives `2X_3+29t_p`.
The earlier bound `binom(k,h)t_p` discarded these primitive-spectator
contributions. This is the extra rank that closes the finite frontier.

## One simultaneous specialization across all occupancies

For total particle number 2a+1, let ell be the number of double sites.
There are k=2a+1-2ell single sites, and the active source degree is a-ell.
The multiplicity of this occupancy type is

    binom(n,k) binom(n-k,ell).

The corresponding Boolean central dimension is `binom(k,a-ell)`.
The direct-sum dimensions satisfy

    L = sum_(ell=0)^a binom(n,k) binom(n-k,ell) binom(k,a-ell).

Apply (2) in every block, using the exact k=1 bound for ell=a. Their
sum gives (1).

The per-block witnesses need not use the same twenty vectors. To justify
adding their lower ranks, regard all x_(i,c) as variables of a single
allowed diagonal padding specialization. In each occupancy block, the
local proof supplies a nonzero minor polynomial of the required size.
The product of these polynomials is nonzero. Its degree is the sum of
the selected ranks, at most `10N <= 10*2^64 < 2^68`. The field has more
than `2^250` elements, so a nonzero polynomial of this total degree
cannot vanish at every field point. There is one actual specialization
realizing all block lower bounds simultaneously. This also avoids any
assumption that all 5n vectors are independent.

## Finite exclusion and curve scope

For a certified gate lower bound G and padding lower bound Q>6N, the
sufficient ratio is

    c_suff = 4(N-G)/(Q-6N).

It is an upper bound on the ratio the tester could require, not a
necessary-ratio certificate. The exact scan of all 1,185 previously
unexcluded triples gives:

| Old frontier | Cases | Largest new sufficient ratio | Attained at (p,a,n) |
| --- | ---: | ---: | --- |
| a=2 | 1,084 | 124032063012320/118453078160709 = 1.047098690370... | (18,2,105) |
| a=3 | 101 | 1408192712024/1282422302403 = 1.098072537717... | (15,3,72) |
| Full coefficient dimension <=30,000 | 20 | 60924560528/66198904923 = 0.920325805976... | (23,2,25) |

All are below the conservative target 1.24437. Together with the previous
bounds outside the frontier, this excludes the entire full paired family
under N<=2^64 from breaching the supplied barrier. The ratio 1.09808
only summarizes the old frontier; it is not claimed as the uniform bound
for parameters previously excluded by other methods.

For full coefficient spaces, every nonzero mark degenerates to a pure
mark under the product linear groups. Thus the existing G applies to
every actual spanning curve. The [Hankel compression audit](../model_audit/README.md)
proves the corresponding all-mark statement for that restriction, and
shows that all earlier diagonal/product witnesses survive there. Hence
the compressed paired family is also excluded for every spanning curve.
Arbitrary coefficient restrictions need a separate audit; (1) alone does
not claim to control a subspace that loses these diagonal directions.

## Reproduction

Run the exact arithmetic screen:

    python3 research_log/sixth_pass/coefficient_cap_screen/screen.py

The script reads the retained field-uniform profile, checks its
characteristic-transfer metadata, and enumerates the fifth-pass windows.
No large tester matrix is assembled. The source and exact output are in
[the cap-screen directory](../coefficient_cap_screen/README.md).

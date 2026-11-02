# Central adjoint amplification: finite block evaluation

2 November 2026. This evaluates the full coefficient spaces

    T_(p,n)=K_(p;2p+1) tensor ad(sl_n),
    d=binom(2p+1,p), N=(n^2-1)d.

The companion [adjoint construction](../adjoint_sl_n.md) proves full nc
rank `psi=N` and gives a minimal-nilpotent spanning curve with exactly
`(2p+1)(n^2-1)` consecutive coefficient slots, degree one less than that,
and actual rank `2(n-1)binom(2p,p)`. We impose both caps independently:

    (2p+1)(n^2-1)<=30000, N<=2^64.

**Result: every capped member of this full adjoint family is excluded.**
The 960 pairs with p>=2 pass the joint inequality with the uniform
sufficient constant

    c=291549796097/403623974952=0.7223302236485626... .

The unamplified and p=1 members are already excluded in the companion
note. This closes the previously unresolved central amplification of
the full adjoint source, well below the barrier near 1.244374632.

The bounds here apply to every actual spanning curve of this full
coefficient space, not only to the displayed nilpotent curve. They do
not automatically exclude proper coefficient restrictions. All ranks
used in the finite screen are certified lower bounds; a surviving row
would indicate an unresolved case, not a counterexample.

## 1. Why the minimal-nilpotent mark controls every curve

Let a nonzero marked coefficient tensor lie in `F^m tensor sl_n`.
An outer linear change followed by a one-parameter projection degenerates
it to `e_0 tensor X`, with `X` nonzero and traceless. Since the
characteristic is greater than n, X is nonscalar. Some conjugate has
`X_(1,2)!=0`: if every vector were an eigenvector, X would be scalar.
For this conjugate set

    g(t)=diag(t^-1,t,1,...,1).

Then `t^2 g(t) X g(t)^-1 -> X_(1,2) E_(1,2)`. Every other entry has
strictly positive residual t-exponent. The scalar factor is supplied
by the outer GL_m action. These operations preserve the full matrix
space up to source/target equivalence. Generic-mask gate rank cannot
increase in this limit. It therefore suffices to lower-bound the gate
at the pure mark `K(e_0) tensor ad(E_(1,2))`.

Ranks may be evaluated over an algebraic closure, as usual for generic
rank. All curves and certificates themselves are defined over the stated
field. The relevant determinant degrees are far below its size.

## 2. Two-dimensional fundamental blocks

Write n=2k+e, e in {0,1}, and restrict the mask Lie algebra to `sl2^k`
acting on the fundamental direct sum of k two-dimensional blocks and
an optional one-dimensional trivial block. The adjoint representation
decomposes into:

- k three-dimensional adjoint sl2 blocks;
- k(k-1) ordered off-diagonal four-dimensional blocks, whose coefficient
  spaces are the standard so4 representation, equivalent to full skew4;
- 2ek two-dimensional standard sl2 blocks;
- k+e-1 trivial blocks, contributing zero to all these witnesses.

Choose the marked E_(1,2) in the first two-dimensional block. It marks
one adjoint block, `2(k-1)` four-dimensional blocks, and `2e` standard
blocks. The other nontrivial blocks have zero mark, so their gate is
just their scalar mask rank.

Although the blocks share mask coefficients, their rank lower conditions
are nonempty Zariski-open subsets of the same affine mask parameter
space. All finitely many opens intersect. Thus the individual generic
rank lower bounds can be added. Distinct specializations used to certify
different summands need not agree.

Let s2,s3,s4 be scalar lower bounds, g2,g3,g4 the corresponding marked
gate bounds, and q2,q3,q4 padding lower bounds. The resulting bounds are

    R = k s3 + k(k-1)s4 + 2ek s2,
    G = g3+(k-1)s3+2(k-1)g4+(k-1)(k-2)s4
        + e[2g2+2(k-1)s2],
    Q = k q3+k(k-1)q4+2ek q2.

An invariant nondegenerate symmetric form identifies the standard so4
matrices with alternating matrices by a left/right equivalence. The
marked off-diagonal action has rank two, and so becomes a decomposable
alternating mark. This justifies using g4 below even though the original
action E tensor I is nilpotent.

## 3. Local scalar and gate profiles

For a profile a on h active outer coordinates, write

    C_m,p(a)=sum_j a_j binom(m-h,p-j),

with out-of-range binomial coefficients zero. The three-direction sl2
scalar profiles give

    s2=C_m,p([2,6,2,0]), s3=C_m,p([3,9,3,0]).

The six-direction skew4 scalar profile is

    [4,24,60,60,24,4,0].

For m>=7 use this for s4. The independently checked exact E7 marked
skew4 gate profile is

    [6,40,110,152,110,40,6,0].

Here the seven active coordinates are one marked vector and six generic
mask coefficient vectors. The largest weight block has size26, and all
nonzero rational pivot numerators are at most three. These generic local
ranks therefore transfer to every prime greater than three.

For p=2 the independent-direction normal form is unavailable. The saved
five-direction signed specialization in `skew4_small.json` instead gives
`s4=40` and `g4>=44`. Its nonzero minors have absolute values below
`2^64`, already much smaller than the characteristic. No generic upper
rank is inferred from this specialization.

For b=2,3 the elementary sl2 proof in [the parent note](../README.md)
gives the exact pure-mark gate

    g_b = b*d*(2p+2)/(2p+1) - d*(p^2-1)/(4p^2-1).

### A stronger full sl3 marked block

Use the eight standard sl3 matrices: its six root matrices and
`diag(1,-1,0), diag(0,1,-1)`. On E9 define the mark as
`e_0 wedge tensor ad(E_(1,2))`, and pair the eight masks with the other
eight exterior coordinates. Exact rational elimination gives the local
gate profile

    [12,103,391,843,1086,843,391,103,12,0].

`sl3_gate.py` constructs the commutators directly in this integral basis.
Its conserved Cartan weights assign each outer coordinate the negative
weight of its paired root; the marked coordinate has the negative
marked-root weight as well. The largest weight block has size 178.
All pivot numerators are at most18. Grades0 through4 are calculated;
exterior duality and self-duality of the adjoint module identify grade j
with grade `8-j`. Thus the entire profile is certified in the intended
characteristic. For m>=9, the mark and eight generic outer mask vectors
are independent, so the profile is the generic local gate.

Let g8 be its convolution. For odd n>=3 use fundamental blocks
`3+2+...+2` instead of `2+...+2+1`. The first adjoint block now contributes
g8. Each ordered marked Hom(3,2) block has gate at least g4+s2, by
restricting the first sl3 to its marked `2+1` subalgebra. The remaining
blocks are unchanged. Hence for p>=4 replace G by

    max(G, G+g8-g3-2g2).

This closes every n=3 capped case already with the older padding bound.
The shared-mask open-intersection argument applies to this improvement
as well. Its padding lower bound can retain the original two-dimensional
decomposition, since padding and gate witnesses are independent.

## 4. Padding witnesses and the finite calculation

Put

    t_p/d=5(p+1)(11p^2-20p+6)/[(2p+1)(2p-1)(2p-3)].

Initially q2=2t_p and q4=4t_p follow from invertible coefficients.
The q3 lower bound uses the sixth-pass alternating-core padding profiles:
`derivative_hankel/small_outer.json` for p=2,...,6 and the E15 profile in
`derivative_hankel/odd_local_profile.json` for p>=7.

The five-color standard-sl2 padding calculation in `sl2_five_color.py`
supplies the E15 lower profile

    [20,300,2100,9100,27300,60060,98700,108440,
     98700,60060,27300,9100,2100,300,20,0].

It is the rank of the explicit specialization

    sum_(c=1)^5 sum_(X=E,H,F)
        (f_c wedge) tensor (e_(c,X) wedge) tensor pi_1(X),

from padding exterior degree 2 to 3. Five color-occupancy differences and
the sl2 weight split the matrix into small blocks. Permuting the colors
and the sl2 Weyl involution identifies blocks; only one representative
per orbit is computed. Grades 0 through 6 use exact rational pivots whose
numerators are below `2^52`. At grade 7 the raw modular rank is 119040,
but only 108440 is used: the selected independent columns certify
nonzero integer minors bounded in absolute value below `2^250`.
The exact middle-grade rational computation was stopped once this
stronger-than-needed lower bound had closed the entire family. Exterior
duality supplies grades 8 through 14. The largest middle block has size 960.

Set q2 to the maximum of 2t_p and this convolution when m>=15; retain
2t_p for smaller m. Restricting so4
to either of its sl2 factors gives two copies of the standard module,
so q4 can always be strengthened to `2q2`.

The screen also takes the maximum with the general scalar-derived bound

    Q >= 6N-floor(7(N-R)/36).

Only this first term of the general bound is used; no monotonicity of
its optional extra term under a substituted scalar lower bound is
assumed. The inequality tested is exactly

    4(G-N)+(124437/100000)(Q-6N)>=0.

The target is slightly smaller than the known barrier, so passing it
suffices. `block_screen.json` records every capped pair and its exact
rational sufficient ratio. The p>=2 grid has960 cases; p=1 is already
scalar-full by the principal sl2 decomposition, and the unamplified
case is excluded in the companion note. Since `3 binom(67,33)>2^64`,
no p>=33 can occur.

The final screen has no survivors. All its padding lower bounds exceed
6N, so the maximum sufficient ratio is well-defined and is attained at
p=30,n=7:

    N=11170280478126266112,
    G>=8583820952234602760,
    Q>=81344547626248684800,
    slots=2928, degree=2927.

Substitution gives the uniform constant above. This is a sufficient
exclusion bound; no optimality is asserted. The final screen and local
profiles are retained in their JSON artifacts, using only certified
large-characteristic ranks.

## Reproduction and audit

    python3 research_log/seventh_pass/lie_orbit_families/adjoint_blocks/skew4_gate.py
    python3 research_log/seventh_pass/lie_orbit_families/adjoint_blocks/skew4_small.py
    python3 research_log/seventh_pass/lie_orbit_families/adjoint_blocks/sl3_gate.py
    python3 research_log/seventh_pass/lie_orbit_families/adjoint_blocks/sl2_five_color.py --verify
    python3 research_log/seventh_pass/lie_orbit_families/adjoint_blocks/block_screen.py

The scripts use standard-library Python and existing exact elimination
routines. Larger calculations are split into torus-weight blocks and
calibrated at low exterior grades before proceeding. See the
[independent block audit](independent_block_audit.md) for a separate
review of the decomposition, mark equivalence, scalar profile and gate
profile.

# Exact all-size analysis of a stacked two-row Pieri family

2 November 2026. The statements in this note are over characteristic zero.
The finite computation below certifies dimension-independent multiplicity
maps; the all-size result is not extrapolated from finitely many tester sizes.

For s>=1, set n=6s-1, V=C^n, and define

    T_s(x_1,...,x_s) : (S_(3,2) V)^s -> S_(3,3) V,
                      (u_i) -> sum_i φ_(x_i)(u_i),

where φ is the nonzero one-cell Pieri map. This is square and full
noncommutative rank. Put

    B=ψ(T_s)=s^2(6s-1)^2(6s+1)(3s-1)/2,
    F(n)=dim S_(3,3) C^n=n^2(n+1)^2(n+2)(n-1)/144.

There is a spanning polynomial curve with rank r=B-F(6s-2). Its scalar rank,
actual curve-gate response, and K_{2;5} response are exactly

    ρ=B-F(5s-1),
    G=ρ+r=2B-F(5s-1)-F(6s-2),
    τ=s^2(179165s^4-92823s^3+6545s^2-2937s+770)/72.       (1)

The optimal uniform leading padding ratio for this family is

    c_*=31250/39197 approximately 0.797254891956.           (2)

More precisely, 4G+c_*τ>(4+6c_*)B for every finite s, and no smaller fixed
c works for every s. At c=1 there is the uniform positive fractional margin

    4G+τ >= (10+883/2592)B.                                (3)

The constant 883/2592 is the limiting normalized margin and is optimal in
(3). Thus this family gives no improvement over the previously known
necessary ratio approximately 1.24437.

## Construction and the actual marked curve

The dimension ratio for the unique-corner pair (3,2)->(3,3) is (n+1)/6.
At n=6s-1, source and target dimensions agree. The source is irreducible for
U(n) times U(s), the target for U(n), and the coefficient representation is
V tensor (C^s)*. Invariant Hermitian metrics make both coefficient-square
sums scalar identities. Equal dimensions make the scalars equal. The usual
trace argument excludes a shrunk subspace and proves ψ=B.

The partition (3,3) has a unique removable corner. Therefore

    im φ(L tensor S_(3,2)V)
       =ker[S_(3,3)V -> S_(3,3)(V/L)]                    (4)

for any subspace L. One proof is to apply a Young projector to tensor
powers. The kernel on the right is spanned by projected tensors with an L
entry in at least one slot. Each slot gives a map from L tensor V^tensor5.
Only the (3,2) Schur component of the other five slots can project nontrivially
to (3,3), because there is only one removable corner. The one-cell Pieri map
is unique, so all these images lie in the left side. The reverse inclusion
is immediate. This also explains the corresponding formula for arbitrary
rectangular target partitions.

Taking dim L=s gives ρ in (1). For the marked curve, take

    v(t)=(1,t,...,t^(n-1)),    x_i(t)=t^((i-1)n)v(t).

The sn coefficient directions have different exponents, so this curve
spans the complete tester space. Its rank is r=B-F(n-1), by (4).
At a generic marked point, change coordinates so x_1=v and x_i=0 for i>1.
The first-copy kernel contributes no mask residual: the base equivariant
Pieri space has constant rank, so its Flanders lower-right mask block is
zero. The other s-1 copies act on S_(3,3)(V/<v>) by s-1 generic projected
vectors. Their image has cokernel F(n-s). The exact triangular formula is
therefore G=ρ+r, retaining the actual curve mark.

## Why a finite representation certificate handles all s

Five generic coefficient selections contain 5s independent vectors, since
n=6s-1>=5s. Write

    V=(E* tensor W) direct_sum H,
    dim E=5, dim W=s, dim H=s-1.

After exterior duality cancels the same det(E) factor, the paired map is

    Λ^3 E* tensor S_(3,2)((E* tensor W) direct_sum H) tensor W
       -> Λ^2 E* tensor S_(3,3)((E* tensor W) direct_sum H). (5)

It is natural in W,H. Decompose its source and target as polynomial
functors under GL(E) times GL(W) times GL(H):

    direct_sum_(π,α,β) S_π E* tensor S_α W tensor S_β H
                         tensor multiplicity_space.

Cauchy, Littlewood–Richardson, Kronecker and exterior Pieri rules compute
the multiplicities. There are 223 types common to source and target.
Let m_S(q),m_T(q) be the two multiplicities. Representation theory alone
only gives the upper bound

    rank (5) <= sum_q min(m_S(q),m_T(q))
                   dim S_π C^5 dim S_α W dim S_β H.        (6)

The proof does **not** assume equality in (6). Sam–Weyman, Remark 2.15,
explicitly explains why multiple Pieri source/target summands need their
actual scalar maps, beyond a list of common irreducibles.

For each common label q=(π,α,β), the code evaluates the actual integer map
on its torus-weight block of weight (π,α,β). The representation upper bound
for that weight is

    U(q)=sum_t min(m_S(t),m_T(t))
                   K_(π_t,π) K_(α_t,α) K_(β_t,β),        (7)

where K denotes a Kostka number. In particular the tested irreducible
itself contributes min(m_S(q),m_T(q)), since its own highest weight has
multiplicity one.

**Every one of the 223 integer blocks has rank U(q) modulo 65521.**
Consequently its characteristic-zero rank is at least U(q), and (7) gives
the matching upper bound. Every contributing multiplicity map must have
full possible rank. In particular the map labelled q does. Doing this for
all 223 labels proves equality in (6).

This inference uses natural polynomial functors, not an empirical claim
about sufficiently large matrices. Schur–Weyl decomposition makes each
natural multiplicity map independent of dim W and dim H. Evaluation may
kill a Schur functor if its partition is too long, but cannot change the
matrix on a surviving multiplicity space. Thus testing q at

    dim W=length(α),    dim H=length(β)

is sufficient for that same map in every dimension where it survives.
The E dimension stays fixed at five throughout.

All 223 ranks, theoretical upper bounds, timings, and source-code SHA-256
hashes are retained in `area6_weight_certificate.json`. The integer matrices
are reconstructed by the retained, hashed code rather than stored as large
arrays. The reconstruction script is
`area6_weight_certificate.py`. Its running output file is named
`area6_weight_partial.json`; the complete preserved certificate is the
non-"partial" file.

## Actual Pieri matrices, rather than unspecified scalar choices

The target S_(3,3)V has the standard-monomial basis of degree-three products
of Plücker brackets [ab], with a<b, top row nondecreasing and bottom row
nondecreasing. The source S_(3,2)V has two such columns and a final singleton
c. The Pieri map is

    [a_1 b_1][a_2 b_2] c  ->
    [a_1 b_1][a_2 b_2][c x],

followed by Plücker straightening. If c=x the image is zero; otherwise
[cx] is oriented with its sign.

This descends through the source flag relations. For example, the basic
incidence relation [ab]c+[bc]a+[ca]b maps to the quadratic Plücker relation
[ab][cx]+[bc][ax]+[ca][bx]. Products of these and the existing quadratic
Plücker relations generate the source straightening relations. The resulting
map is natural, GL(V)-equivariant, and nonzero, so it is the desired unique
Pieri map up to one nonzero scalar.

The nonstandard-pair straightening rule, for a<c<d<b, is

    [ab][cd]=[ad][cb]-[ac][db].

After Hodge duality, the exterior part in (5) contracts one of the three
E* basis directions. All entries of the constructed blocks are integers.
No randomly chosen scalar maps between multiplicity spaces are substituted.

## Polynomial simplification and the sharp ratio

After equality in (6) is known, each term is a product of a constant E
Schur dimension, a Schur dimension polynomial in s, and one in s-1. Their
combined degree is six. Seven exact evaluations therefore determine the
polynomial identically. `area6_polynomial.py` checks the displayed formula
against the character sum at twelve sizes, including the seven necessary
for this degree-bounded identity.

Let

    J(s)=39197*4G+31250*τ-(4*39197+6*31250)B.

For x=s-1>=0 the exact identity is

    3J(1+x)=54964800+348900150x+867407860x^2
              +1061021599x^3+640831400x^4+153282311x^5.

All coefficients are positive. This proves the strict finite-s assertion
at c_*. Conversely, as s tends to infinity,

    (B-G)/B -> 15625/46656,
    τ/B-6 -> 39197/23328,

so the necessary ratio 4(B-G)/(τ-6B) tends to 31250/39197. This proves (2).

For the uniform margin (3), put

    M(s)=2592*(4G+τ-10B)-883B.

The corresponding certificate is

    2M(1+x)=2334790+15029273x+37681678x^2
               +46314477x^3+28037430x^4+6710148x^5.

Again all coefficients are positive, and the normalized margin tends to
883/2592. These exact polynomial certificates are independent of numeric
fitting or a finite-grid positivity inference.

## Calibration and scope

The initial s=1 map had size 1750 square and rank 1260, matching Wu's exact
five-dimensional Pieri calculation; it took approximately 0.01 seconds.
For s=2, weight decomposition reduced the 157300-square matrix to 5289
blocks, largest 359 by 514. Rank 119174 was obtained modulo both 65521 and
65519 in approximately 1.9 seconds each; it matched (6).

The all-size certificate then used only 223 selected weight blocks. It took
48.4 seconds total. The largest block was 11250 by 17100, had rank 10525,
and took 28.0 seconds. This was comfortably below the repository's stated
experiment limit and avoided constructing the far larger ambient matrices.

A modular rank equal to a characteristic-zero upper bound is sufficient
for the characteristic-zero equality. It does not by itself prove the same
rank at every other prime. This note gives no uniform bound on exceptional
primes for the fixed natural multiplicity maps. No additional packages were
installed.

This result rules out this concrete infinite stacked Schur family as an
improvement on the known padding obstruction. It does not assert equality
in common-multiplicity bounds for other rectangular or nonrectangular
Pieri families.

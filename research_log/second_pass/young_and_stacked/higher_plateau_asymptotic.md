# Higher odd-dimensional Pieri plateaux: the quadratic coefficient tends to 4π

2 November 2026. Characteristic zero. The argument below computes the leading
asymptotic of the **actual five-direction** K_{2;5} response. It does not
replace that response by the full-coefficient Koszul flattening. The main asymptotic proof has passed an independent review by the
quantitative-interface agent (bundle convention, nonzero map, spectral
sequence, cohomology estimate, and scalar asymptotic all checked).

Fix k>=1 and put n=2k+1. For an integer parameter p>=2 let

    λ_p=((2p+1)^k,p,0^k),      ν_p=((2p+1)^k,p+1,0^k),
    T_(k,p): V -> Hom(S_(λ_p)V,S_(ν_p)V),     dim V=n.

These are the unique one-cell Pieri maps, up to a nonzero scalar. Let
B=dim S_(λ_p)V=dim S_(ν_p)V, ψ=nc-rank(T_(k,p)), ρ its scalar rank,
ε=1−ρ/ψ, and τ=ρ(K_{2;5} tensor T_(k,p)). The five coefficient directions
in τ are chosen generically in V. Then, with k fixed and p tending to infinity,

    ψ=B,           ε ~ c_k/p,
    τ/B−6 = 4k/p² + O_k(p^−3),
    c_k = k binom(2k,k)/4^k.

Consequently

    lim_(p→∞) (τ/B−6)/ε²
      = A_k := 4·16^k/[k binom(2k,k)²],
    lim_(k→∞) A_k = 4π.

The first values are A_1=16, A_2=128/9, A_3=1024/75 and
A_4=65536/4900. This supplies families with asymptotic coefficient as close
to 4π as desired. The limits are iterated; no uniformity in k is asserted.
The surplus still has quadratic order for each fixed k. This is not a
K_{2;5} deficit or an improvement to the required padding ratio: the actual
curve-gate response in this constant-rank family is G=2ρ.

## Square size, noncommutative rank, and scalar corank

The complement-and-reversal symmetry inside the rectangle of height 2k+1
and width 2p+1 exchanges λ_p and ν_p. Hence their dimensions agree. The
irreducible equivariant coefficient space admits invariant metrics for
which both coefficient Gram sums are scalar identities, with equal scalar
values by equality of source and target dimensions. The balanced trace
argument of the earlier GL_3 note therefore gives ψ=B.

Put N=k(k+2), the degree of B as a polynomial in p. Marked-vector branching
for a one-cell Pieri map, as in Wu's Section 2.2, gives exactly

    Δ := B−ρ
      = sum_(v=0)^p dim S_((2p+1)^(k−1),p,v,0^(k−1)) C^(2k).       (1)

For completeness, the interlacing GL_(2k) branch common to both modules
has the coordinate above the changed row at least p+1. The missing source
branches have that coordinate equal to p; the next coordinate is v=0,...,p.
All other coordinates are forced by the two constant plateaux.

Here is an asymptotic calculation requiring no conjectural closed summation
of (1). Write A_r=product_(j=1)^(r−1) j! and D_r=product_(j=1)^(r−1) j!;
the two letters track the equal-block numerators and the full Weyl denominator.
An empty product equals one. Weyl's formula gives

    B ~ [A_k² 2^(k²)/D_(2k+1)] p^N.

For k>=2, the summand in (1), with t=v/p, has leading homogeneous part

    [A_(k−1)² 2^((k−1)²)/D_(2k)]
       p^(N−2) t^(k−1)(2−t)^(k−1)(1−t).

The integral of the displayed polynomial on [0,1] is 1/(2k), by the
substitution u=t(2−t). Dividing the resulting Riemann-sum asymptotic by B
and simplifying factorials gives ε~c_k/p. For k=1, (1) is
sum_(v=0)^p(p−v+1)=(p+1)(p+2)/2 and B=(p+1)(p+2)(2p+3)/2,
so the same conclusion ε~1/(2p) follows directly.

## A geometric complex that retains the actual five directions

The base field can be C; the resulting rank statements are characteristic
zero statements for the rational Pieri model. Let G=Gr(k+1,V), with
tautological subbundle S of rank k+1, and L=det S*. Let

    Y=P(S),       π:Y→G,       q:Y→P(V),

where P(S) parametrizes lines ℓ contained in S. Then dim Y=N, and
O_Y(1)=q*O_(P(V))(1). Define, for j=0,...,5,

    B_j = O_Y(j−p−k−4) tensor π*L^(2p+2).

The projective-bundle canonical line is
ω_π=O_Y(−k−1) tensor π*det S*. Relative Serre duality therefore gives

    R^k π_* B_j = Sym^(p+3−j) S tensor L^(2p+1),
    R^i π_* B_j = 0 for i!=k.                                  (2)

The exponent p+3−j is nonnegative for p>=2. On G, the bundle on the
right has dominant highest weight

    ((2p+1)^k,p−2+j,0^k).

Borel–Weil and dominant-weight vanishing therefore imply

    H^i(Y,B_j)=0 for i!=k,
    H^k(Y,B_j) ≅ S_((2p+1)^k,p−2+j,0^k) V*,                    (3)

up to exchanging all representations with their dual conventions. Write
d_t=dim S_((2p+1)^k,t,0^k)V, so d_p=B.

Choose five generic linear forms x_1,...,x_5 in V*. Multiplication by
these sections of O_Y(1) yields the Koszul cochain complex

    B_0 → E tensor B_1 → Λ²E tensor B_2 → ... → Λ⁵E tensor B_5,
    differential = sum_i (e_i wedge −) tensor multiplication by x_i,
    dim E=5.                                                   (4)

By (2), multiplication induces contraction
Sym^u S→Sym^(u−1)S by x_i|_S. The bundles in (2) are globally generated:
they are S_((2p+1)^k,p−2+j)(S*), hence Schur functors of the
globally generated bundle S*. Evaluation of global sections therefore surjects
onto a fiber; a nonzero contraction on that fiber proves that the map on
global sections is nonzero. Its equivariance and the multiplicity-one
Pieri rule identify it with the unique indicated one-cell map. Thus the
map in (4) at j=2→3, after taking H^k, has precisely the rank τ. A common
dualization or transpose does not change that rank; the exterior middle
map in dimension five is equivalent to its transpose by exterior duality.

For k>=3 the five forms are independent. Their common zero set is

    Z = q^(-1)(P(ker(V→C^5))).

The map q is the smooth Grassmann bundle with fiber Gr(k,V/ℓ), of dimension
k². Hence Z is smooth of codimension five in Y and dimension N−5. The
five sections form a regular sequence. Complex (4) has only one sheaf
cohomology, at its last position, namely B_5|_Z tensor Λ⁵E. The
single-row hypercohomology spectral sequence obtained from (3) yields

    H^j(C^•) ≅ H^(j+k−5)(Z,B_5|_Z) tensor Λ⁵E,                 (5)
    C^j=Λ^jE tensor H^k(Y,B_j).

The fixed one-dimensional determinant factor has no effect on dimensions.
For k=1,2, five generic forms span V*, so they have no common projective
zero. The sheaf complex and therefore C^• are exact, which is the same
conclusion with a zero error term.

In (5), the line bundle is

    B_5|_Z = [(O_Y(−1) tensor π*L²)|_Z]^p
               tensor [O_Y(1−k) tensor π*L²]|_Z.

For a fixed projective variety of dimension d, a fixed line bundle M,
and a fixed coherent sheaf F, all h^i(F tensor M^p) are O(p^d).
This standard bound is stated explicitly as Remark 2.2 of Küronya,
“Asymptotic cohomological functions on projective varieties”,
arXiv:math/0501491 (saved under literature/kuronya_2005_asymptotic_cohomology.pdf).
Consequently every homology dimension in C^• is O_k(p^(N−5)).
This is the step that controls the actual multiplicity maps, without
assuming that every common irreducible summand has maximal rank.

## Rank extraction and the leading coefficient

Let r_j be the rank of C^j→C^(j+1), and h_j=dim H^j(C^•).
The identity dim C^j=r_(j−1)+r_j+h_j gives

    τ=r_2=10B−5d_(p−1)+d_(p−2)−h_0+h_1−h_2
          =10B−5d_(p−1)+d_(p−2)+O_k(p^(N−5)).                 (6)

For fixed integer t, Weyl's formula cancels all pairs except those meeting
the middle row, giving

    d_(p+t)/B
      = product_(j=1)^k
          [(p+j+1−t)(p+j+t)/((p+j+1)(p+j))].                 (7)

In particular, put

    R_a = product_(j=1)^k [1−a/((p+j)(p+j+1))].

Equations (6) and (7) give

    τ/B = 10−5R_2+R_6+O_k(p^−5)
        = 6+4k/p²+O_k(p^−3).

For k=1,2 the first equality has no error term; it agrees with the exact
GL_3 and GL_5 formulas already proved from Wu's full-coefficient theorem.
Combining with ε~c_k/p proves the claimed A_k. Finally
binom(2k,k)~4^k/sqrt(πk), so A_k→4π.

## Scope and verification limits

The geometric proof addresses a generic five-dimensional coefficient
subspace (or a generic spanning five-tuple if n<5), which is precisely
the generic rank in K_{2;5} tensor T. It is not the larger K_(k;2k+1)
flattening and does not invoke Wu's full-coefficient image formula beyond
the scalar marked-vector branching calculation.

All constants implicit in the cohomology estimate may depend on k.
Nothing here proves an error bound uniform as k and p both grow, or
rules out a family with smaller order than ε². The proof is characteristic
zero. There is no claimed uniform bound on exceptional characteristic
primes as k,p vary.

## An exact GL_7 correction, beyond the leading asymptotic

For k=3, the residual base P(ker(V→C^5)) is P^1. Formula (5) gives
h_0=h_1=0 and h_2=h^0(Z,B_5|_Z). Choose V=E_0 direct-sum W with
dim E_0=5 and dim W=2, the forms vanishing on W. Over P(W), the quotient
bundle V/ℓ splits as E_0 tensor O direct-sum O(1). The variety Z is the
relative Grassmannian Gr(3,V/ℓ). If R is its tautological rank-three
bundle, then S contains ℓ and L=ℓ* tensor det R*. Consequently

    B_5|_Z = O_(P^1)(p) tensor (det R*)^(2p+2).

Grassmannian Borel–Weil and vanishing push this to

    O_(P^1)(p) tensor S_(a,a,a)(E_0* direct-sum O(−1)),
    a=2p+2.

The GL_5 times GL_1 branching rule gives the direct sum, for j=0,...,a,
of S_(a,a,a−j)E_0* tensor O(p−j). Thus the exact correction is

    H_p = sum_(j=0)^p (p−j+1) dim S_(2p+2,2p+2,2p+2−j) C^5,
    τ_(3,p) = 10B−5d_(p−1)+d_(p−2)−H_p.                       (8)

This also exhibits directly why the naive alternating dimension formula
ceases to be exact in coefficient dimension seven, while its error has
relative order p^−5. It is an exact cohomological formula, rather than
an assumption that the common representation multiplicities saturate.

`higher_plateau_check.py` checks Weyl and marked-vector branching formulas
for k=1,...,8 at p=2,10,100,1000. It checks the alternating expression
against the already-known exact k=1,2 formulas, and evaluates (8) for k=3.
The 32 cases take approximately 0.05 seconds and are saved in
`higher_plateau_results.json`. These arithmetic checks do not independently
verify Borel–Weil, regular-sequence exactness, or the hypercohomology argument.

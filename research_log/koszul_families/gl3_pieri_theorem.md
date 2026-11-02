# Exact K_{2;5} responses for middle-row GL_3 Pieri spaces

Research note, 2 November 2026. All representation-theoretic statements below
are over characteristic zero. The sharp envelope is a deduction here from a
published exact Koszul rank formula; no priority claim is made.

## Definition and exact formulas

Let V have dimension three. For integers a,b >= 0, take the nonzero Pieri map

    φ : V -> Hom(S_(a+b+1,a) V, S_(a+b+1,a+1) V).

Write T_(a,b)=φ(V), let m and n be its source and target dimensions, and set
L=a+b+3. Then

    m=(a+1)(b+2)L/2,       n=(a+2)(b+1)L/2,
    ψ=min(m,n),
    ρ=m-(a+1)(a+2)/2 = n-(b+1)(b+2)/2,
    h=ρ(K_{1;3} tensor T_(a,b))=m+n+L,
    τ=ρ(K_{2;5} tensor T_(a,b))=3(m+n)+2L.                 (1)

Every middle-row, one-cell Pieri map between polynomial GL_3 modules is of
this form after removing a common determinant twist. Transposing exchanges
a and b. Thus this covers the whole irreducible middle-row GL_3 one-cell family,
not just a selected sequence of partitions.

The scalar rank and h formulas are in Derek Wu, *Border rank bounds for
GL(V)-invariant tensors arising from matrices of constant rank*, Section 4,
pp. 11–12, arXiv:2405.05895v1. Its Theorem 1 gives the Koszul image from the
Pieri rule, citing Sam–Weyman. The local PDF is
`literature/wu_2024_border_rank_gl_invariant.pdf`.

### Proof of the two extra steps in (1)

**Noncommutative rank.** Equip the irreducible source and target with
U(3)-invariant Hermitian metrics, and choose an orthonormal basis T_i of the
coefficient representation. Schur's lemma gives

    sum_i T_i* T_i = α I_m,       sum_i T_i T_i* = β I_n,
    αm=βn,                      α,β>0.

For any source subspace W, let Z=sum_i T_i W. With orthogonal projections,

    α dim W = sum_i ||T_i P_W||_F^2
            <= sum_i ||P_Z T_i||_F^2 = β dim Z.

If n>=m, then dim Z >= (n/m)dim W >= dim W. There is no shrunk source
subspace, so ψ=m. If m>=n, apply the same argument to the transpose.

**Five-direction exterior response.** A generic five-tuple of coefficient
vectors has rank three. GL_5 change of basis in the exterior factor puts it
in the form (T_1,T_2,T_3,0,0). Split the five-dimensional exterior space as
V_3 direct_sum F_2. Its K_{2;5} map is the direct sum of

    K_{2;3} tensor T,   two copies of K_{1;3} tensor T,
    K_{0;3} tensor T.

The endpoint ranks are n and m: irreducibility and nonzero φ imply no common
cokernel and no common kernel. Therefore τ=m+n+2h, proving (1).

These arguments do not require constructing any of the large matrices.

## A sharp envelope over the whole two-parameter family

Define

    η=ρ/ψ,    ε=1-η,    S=τ/ψ-6.

Then every T_(a,b) satisfies the sharp inequality

    S >= 16 ε^2/(1-ε^2),                                      (2)

with equality precisely when a=b. In particular no member has a K_{2;5}
deficit, and no member has o(ε^2) normalized surplus as η tends to one.
The optimal asymptotic coefficient is 16. The word sharp here concerns this
specific irreducible GL_3 family, not arbitrary testers.

To prove (2), transpose if necessary so b=a+d, d>=0, and put A=a+1. Formula
(1) gives

    ε=(A+1)/((A+d+1)(2A+d+1)),
    S=(3d+4)/(A(A+d+1)).

The positive-denominator numerator of S(1-ε^2)-16ε^2 is

    N=(3d+4)[(A+d+1)^2(2A+d+1)^2-(A+1)^2]
        -16A(A+d+1)(A+1)^2
     =d(12A^4+68A^3+108A^2+68A+16)
       +d^2(36A^3+130A^2+126A+36)
       +d^3(39A^2+78A+34)+d^4(18A+16)+3d^5.

It vanishes exactly at d=0, and is positive when d>0.

For the central square sequence a=b=q,

    ψ=(q+1)(q+2)(2q+3)/2,
    η=1-1/(2q+3),
    S=4/((q+1)(q+2))=16ε^2/(1-ε^2).

This gives the precise quadratic behavior without relying on tentative
partition labels in the original discussion.

For the user's tentative pair

    S_(2p+1,p,1) V -> S_(2p+1,p+1,1) V,   p>=1,

remove one determinant twist. It corresponds to a=p-1,b=p, and therefore

    ψ=p(p+1)(p+2),  n=(p+1)^3,
    ε=1/(2(p+2)),  S=7/(p(p+2))=28ε^2/(1-4ε).

Its asymptotic coefficient is 28. It is consequently less adverse than the
central square sequence at the same small scalar-rank deficit. This identifies
the tentative pair conditionally; it does not assign a canonical meaning to
S_{2p+1,p+1,1} in the README.

For completeness, first-row additions give injective scalar maps and
third-row additions give surjective scalar maps (Wu, Section 2.2). Their
ρ=ψ=min(m,n), so ε=0 and the envelope is immediate from a one-direction
specialization τ>=6ψ. Consequently the inequality (2), though not the exact
formula (1), extends to every irreducible GL_3 one-cell Pieri map.

## Direct sums and actual curve marks

The envelope also holds for arbitrary finite direct sums of the above
spaces, determinant twists, transposes, and repetitions. Their ψ, ρ and τ
add, including when all summands share the same three coefficient variables:
a generic nonzero coefficient point simultaneously has maximal rank in
every summand, and generic spanning five-tuples simultaneously attain τ.
The function f(ε)=16ε^2/(1-ε^2) is convex on [0,1), so weighted Jensen gives
(2) with the aggregate ψ,ρ,τ. For independently parameterized summands the
same simultaneous genericity argument applies.

For any spanning polynomial curve P(t) in one of these constant-rank spaces,
its nonzero generic point has rank ρ. In Flanders coordinates there, the
lower-right block D_Y of every mask Y vanishes. The exact triangular formula
therefore gives the actual gate response

    G=rank [[P(t),Y],[0,P(t)]]=2ρ.

The same holds for the direct sums just described. In particular G>=ψ
(and actually G>ψ for any nonzero finite sum here), so this class imposes no
positive lower bound on a padding ratio through a negative gate budget.
The scalar ratio η above is deliberately distinguished from the archive's
symbol γ for the actual gate response.

## Checks and scope

`gl3_pieri_check.py` uses exact rational arithmetic to check the formulas,
the positive polynomial identity, and (2) on a finite grid. It reconstructs
h by summing the two Schur-module dimensions in Wu's formula, independently
of the simplified expression h=m+n+L. These checks audit algebra; the proof
is the preceding representation-theoretic argument.

No uniform K_{2;5} theorem for arbitrary matrix spaces, no better padding
obstruction, and no positive-characteristic uniformity in unbounded partition
size is claimed. For each fixed integer model, characteristic-zero ranks
persist outside finitely many primes, but this note does not bound those
exceptional primes. The actual large prime must be treated accordingly if
partition sizes are allowed to grow with it.

# Odd exterior-form testers give a stronger padding obstruction

2 November 2026. Proved; the product-rank, free-module, curve, and field
arguments have received three independent reviews. This family answers the
user's request to prioritize new potential counterexamples.

Let q be a fixed positive odd integer, let a>=5q, put n=2a+q, and let V be
n-dimensional. Consider the linear matrix space

    T_(a,q): Λ^q V -> Hom(Λ^a V, Λ^(a+q)V),
             φ     -> [u |-> φ wedge u].

The source and target dimensions agree:

    B=binom(2a+q,a)=binom(2a+q,a+q).

There is an explicit polynomial curve spanning this space with actual rank
r=binom(2a,a). Its noncommutative rank is B. For its actual marked triangular
response gamma and padding response tau=rho(K_{2;5} tensor T_(a,q)),

    gamma/B <= 1/2+2^(-q)+o(1),
    tau/B   <= 55/8+o(1),                         a -> infinity, q fixed.

Therefore any uniform leading padding ratio c=g/k for this family must obey

    c >= c_q := 16/7 - 2^(5-q)/7.

In particular,

    c_3=12/7,         c_5=15/7,         lim_(q odd -> infinity)c_q=16/7.

Thus the necessary uniform ratio increases from the previously supplied
approximately 1.24437 to at least **16/7, approximately 2.285714**. This is a
necessary bound, not a sufficiency result at or above 16/7. The argument does
not yet give a family that defeats every finite padding ratio.

All rank inequalities in this note hold in every characteristic, interpreted
as algebraic generic ranks. The application uses a large odd prime; no
characteristic-zero Schur decomposition or exceptional-prime assertion is
needed here. Explicit finite parameters below already exceed the old bound.

## 1. Full noncommutative rank of every exterior multiplication stage

For any d with 0<=d<=n-q, the coefficient space

    Λ^qV -> Hom(Λ^dV,Λ^(d+q)V)

has nc rank min(binom(n,d),binom(n,d+q)).

Here is a short characteristic-independent proof. The source and target
exterior powers are irreducible GL(V) modules over an algebraic closure:
the diagonal torus has distinct one-dimensional weight spaces, and
permutation matrices act transitively on the exterior basis vectors. The
matrix space is nonzero and GL(V)-invariant.

More generally, a nonzero invariant matrix space between two irreducible
modules has full possible nc rank. When the source is no larger than the
target, maximize the shrinkage

    f(U)=dim U-dim T(U)

over source subspaces U. It is supermodular. If the maximum were positive,
the sum of two maximizing subspaces would again maximize it, so there would
be a unique largest maximizer. Group invariance makes it invariant, contrary
to source irreducibility: neither zero nor the whole source has positive
shrinkage. The whole source maps onto the span of the target by target
irreducibility. Transpose when the target is smaller.

The absence of a shrunk subspace is the standard characterization of nc
rank. Applied at d=a, this proves psi(T_(a,q))=B. Applied at neighboring
degrees, it is also the main input to the padding bound.

## 2. An actual low-rank polynomial curve with the full coefficient span

With basis e_0,...,e_(n-1), set

    v_j(t)=sum_(i=0)^(n-1) t^(i n^j)e_i,       j=0,...,q-1,
    φ(t)=v_0(t) wedge ... wedge v_(q-1)(t),
    P(t)u=φ(t) wedge u.

Every ordered q-tuple of selected basis indices has a distinct base-n
exponent. A nonzero term with distinct indices contributes to exactly one
exterior basis coordinate, with coefficient +1 or -1. Different coordinates
therefore have disjoint monomial supports, and the coefficient span of φ(t)
is all of Λ^qV in every characteristic. The coefficient span of P(t) is
exactly T_(a,q).

The q vectors v_j(t) are generically independent: their first q columns give
a Vandermonde matrix in the distinct monomials t^(n^j). Hence φ(t) is a
nonzero decomposable q-form. Wedge multiplication by it has rank

    r=binom(n-q,a)=binom(2a,a).

The curve degree is at most n^q-1. For fixed q,

    r/B = product_(j=1)^q (a+j)/(2a+j) -> 2^(-q).

This is the crucial change from a single-vector exterior tester: the
spanning curve lies in the decomposable-form locus, whose rank is much
smaller than the generic scalar rank of the whole coefficient space.

## 3. Scalar rank and the actual gate upper bound

Every odd-degree exterior form satisfies φ wedge φ=0. In characteristic two,
this follows directly by expanding in squarefree monomials; monomial squares
vanish and cross terms cancel in pairs. Consequently

    Λ^(a-q)V --φ--> Λ^aV --φ--> Λ^(a+q)V

has zero composite. Put C_j=binom(n,a-jq). By Section 1, the first map's
coefficient space has nc rank C_1. The strict scalar/nc inequality
`2rho>psi` gives generic rank at least floor(C_1/2)+1. The same generic φ
attains the scalar ranks of both maps, so

    rho(T_(a,q)) <= B-floor(C_1/2)-1.                       (1)

We retain the actual curve in the gate estimate. For any rank-r mark P in
any matrix space of scalar rank rho,

    gamma <= rho+r.

Indeed, normalize P to diag(I_r,0) and let D_Y be the mask from ker P to
coker P. Elimination gives gamma=2r+rho(D). A minor of P+epsilon Y containing
the r pivot coordinates and a maximum D-minor shows rho>=r+rho(D).
This is also proved in the supplied archive's `q0_counterexamples/constructions.txt`,
Part I.5.

Combining with (1),

    B-gamma >= A := floor(C_1/2)+1-r.                      (2)

Since C_1/B->1, this yields gamma/B<=1/2+2^(-q)+o(1).

## 4. A multilinear product-rank lemma

Let L_i be independent linear matrix spaces of maps U_(i-1)->U_i,
i=1,...,m, with nc ranks b_i. For independent generic choices A_i in L_i,

    rank(A_m ... A_1)
      >= 2^(-m) [sum_i b_i - sum_(i=1)^(m-1)dim U_i].     (3)

A negative right-hand side can be replaced by zero.

To prove this, choose a full-rank blowup size d_i for each L_i, and give
the i-th substitution its own auxiliary tensor factor F^(d_i). On the
common auxiliary space of dimension D=product d_i, each substituted factor
has rank D b_i. Ordinary Sylvester gives product rank at least D times the
bracket in (3).

Now remove the auxiliary factors one at a time. With all other substitutions
fixed, the product is a linear pencil in the i-th coefficient group. The
scalar/nc inequality bounds any d_i-blowup rank by at most 2d_i times its
maximum scalar rank. All other factors act trivially on that auxiliary
factor, so this is exactly the relevant matrix blowup, after reordering
indices. Scalarizing all m groups loses at most 2^m D. This proves (3).

Independence here concerns the m coefficient choices A_i. It does not assert
that the different graded maps induced by one form have independent
coefficients. Each form appears once in the product to which (3) is applied.

## 5. Three large products of five generic odd forms

Choose five generic q-forms φ_1,...,φ_5 and let M=ΛV. For j=3,4,5, let h_j
be the rank of multiplication by φ_1...φ_5 from degree a-jq to degree
 a+(5-j)q. In (3), all five stage spaces have full possible nc rank by
Section 1. The binomial dimensions along a stage sequence are unimodal.
Using binom(n,a)=binom(n,a+q)=B gives the exact bounds

    h_3 >= ceil(max(C_3+C_1-B,0)/32),
    h_4 >= ceil(C_4/32),
    h_5 >= ceil(C_5/32).                                  (4)

These three generic product-rank conditions hold simultaneously: they are
nonempty open conditions on the same irreducible space of five-tuples.
For fixed q and a tending to infinity, every C_j/B tends to one, so each
h_j is at least B/32-o(B).

## 6. Product images force free exterior-algebra submodules

The five odd forms anticommute and square to zero. They therefore give M
an action of A=Λ(F^5), whose generators act by multiplication by the φ_i.
Its socle is the one-dimensional top exterior power, generated by
z_1...z_5.

For each j=3,4,5, choose homogeneous vectors of M_(a-jq) whose images under
φ_1...φ_5 form a basis of that product image. There are h_j such vectors.
They induce a homomorphism from the direct sum of h_j copies of the free
A-module, with the corresponding degree shifts, into M.

This homomorphism is injective on its socle. Within each j, the top-product
images are independent by construction; between j=3,4,5 they lie in the
different ordinary degrees a+2q,a+q,a. It is therefore injective on the
whole free module. To see this last step directly, every nonzero submodule
of a finite free A-module meets its socle: take the last nonzero power of
the nilpotent radical acting on that submodule. A nonzero kernel would
contradict socle injectivity.

Thus these free submodules genuinely coexist. No assumption that M is
itself free, no choice of a splitting, and no generic-exactness conjecture
for exterior forms is needed.

## 7. The actual five-direction padding rank is at most 55B/8+o(B)

Let E be five-dimensional. The matrix whose generic rank is tau is

    D: Λ²E tensor M_a -> Λ³E tensor M_(a+q),
       D=sum_i (e_i wedge -) tensor (φ_i wedge -).

On a free A-module generated in degree a-jq, the source and target pieces
are Λ²E tensor A_j and Λ³E tensor A_(j+1). Their dimensions alone force
kernel dimensions at least

    j=3: 10 binom(5,3)-10 binom(5,4)=50,
    j=4: 10 binom(5,4)-10 binom(5,5)=40,
    j=5: 10 binom(5,5)-0=10.

The independent free submodules from Section 6 therefore give

    tau <= 10B-50h_3-40h_4-10h_5.                          (5)

There is no characteristic restriction in these dimension counts. In
particular, this step does not use a Hard Lefschetz theorem, a conjectural
maximal rank of a multiplicity map, or a Koszul-complex identity D²=0
(which is generally false here in odd characteristic).

Substituting (4) gives a completely explicit finite upper bound U for tau.
As a tends to infinity with q fixed,

    U/B -> 10-(50+40+10)/32 = 55/8.

## 8. The stronger necessary ratio and finite certificates

The leading joint margin is

    J_c=4gamma+c tau-(4+6c)B.

For c>=0, equations (2) and (5) imply

    J_c <= -4A+c(U-6B).                                   (6)

Whenever A>0 and U>6B, every c<4A/(U-6B) therefore fails. If U<=6B and A>0,
(6) would give failure for every c>=0; no such case is asserted here.

Taking a to infinity gives

    liminf necessary c >= 4(1/2-2^(-q))/(7/8)
                         =16/7-2^(5-q)/7.

Taking fixed odd q arbitrarily large proves the necessary uniform bound
16/7. These are iterated limits. To disprove any particular c<16/7, first
choose one finite odd q with c<c_q, then choose one sufficiently large finite
a. The additional determinant coordinate in the finite construction only
makes a negative leading margin more negative.

`finite_bounds.py` evaluates (2), (4), and (5) with exact integers and
rational arithmetic. It constructs no tester matrices. The retained output
is `finite_bounds.json`; twelve certified cases took approximately 0.8 seconds.
For example:

| q | a | n | Certified upper gamma/B | Certified upper tau/B | Necessary c lower bound |
| --- | --- | --- | --- | --- | --- |
| 3 | 1600 | 3203 | 0.6308208801 | 7.1756415925 | 1.2560941101 |
| 3 | 2000 | 4003 | 0.6296628360 | 7.1179547989 | 1.3250523702 |
| 5 | 30000 | 60005 | 0.5320903689 | 6.9215208544 | 2.0310321961 |

The first example already certifies failure at c=5/4, above the earlier
approximately 1.24437 obstruction. The last certifies failure at c=2.
These are large mathematical testers, not claims of inexpensive direct
matrix evaluation. Their curve-degree bounds, n^q-1, are nevertheless far
below a 256-bit prime for the displayed parameters.

## Provenance and remaining question

The family was proposed during the renewed search for counterexamples.
The proof combines the supplied scalar/nc comparison and gate upper bound
with a new five-factor product argument and an explicit exterior-module
kernel construction. Independent reviews are recorded in
`../odd_form_curve_and_field_audit.md` and the collaboration notes; all
critical steps are reproduced above so the result is independently readable.
No claim of priority over the external literature is made.

The result supplies a stronger necessary padding ratio. It does not settle
whether any fixed ratio works for every tester, or whether a different
family can force a ratio above 16/7 or make padding uniformly ineffective.

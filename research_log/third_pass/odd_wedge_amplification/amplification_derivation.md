# Odd-form amplification of a wedge tester defeats every fixed padding ratio

2 November 2026. The free-module reduction, particle-hole identification,
Kostant weights, and exact hook-content comparison have received independent
reviews from the audit and quantitative-interface agents. This note gives
the complete construction and separates the characteristic-zero auxiliary
rank calculation from the characteristic-independent upper bound it implies.

## 1. Construction and conclusion

Fix p>=2, set m=2p+1, and let q be odd. Let a be large, n=2a+q,
dim F=m and dim V=n. Consider the tensor-product coefficient space

    T_(p,a,q): F tensor Λ^qV ->
      Hom(Λ^pF tensor Λ^aV, Λ^(p+1)F tensor Λ^(a+q)V),
    f tensor φ -> (f wedge −) tensor (φ wedge −).

Put d=binom(m,p), B=binom(n,a), and N=dB. Both source and target have
dimension N. Their irreducibility under GL(F) times GL(V), and invariance
of the nonzero coefficient space, imply ψ=N by the invariant-shrunk-space
argument proved in `../odd_exterior_forms/theorem.md`, Section 1. This
argument holds in every characteristic.

There is an explicit polynomial curve spanning T whose actual rank is

    r=binom(m−1,p) binom(2a,a).

Let γ be its actual triangular-gate response and τ the K_{2;5} response.
Define

    ε_p = binom(2p+1,p)/2^(2p+1)
        = binom(2p+2,p+1)/4^(p+1).

There is an explicit rational number D_p, computed below, such that for
fixed p,q and a→infinity,

    ρ(T)/N <= 1−ε_p+o(1),
    γ/N <= 1−ε_p + [(p+1)/(2p+1)]2^(−q)+o(1),
    τ/N <= D_p+o(1),
    D_p=6+4/p+O(p^(−2)).                                  (1)

The upper bounds hold in every characteristic as algebraic generic-rank
statements. The number D_p is calculated in characteristic zero; reduction
of its fixed integer matrix to another characteristic can only decrease
rank, which is the favorable direction here.

Since ε_p~1/sqrt(πp), first taking a→infinity, then q through large odd
integers, gives the necessary-ratio bound

    c >= 4ε_p/(D_p−6) ~ sqrt(p/π).                         (2)

This diverges as p grows. Thus **every fixed finite padding ratio c>=0
is defeated by some finite member of this family**. The conclusion does
not require a single fixed tester with τ<6ψ. For a prescribed c, choose p,
then one odd q, then one sufficiently large a so that the leading joint
margin 4γ+cτ−(4+6c)N is strictly negative.

## 2. A genuine spanning curve and its gate

Use the decomposable q-form curve φ(t) from the preceding odd-form theorem:
its Plücker-coordinate polynomials have disjoint monomial supports and span
Λ^qV in every characteristic. Its degree is at most n^q−1. Put L=n^q and

    f(t)=sum_(i=0)^(m−1) t^(iL)f_i.

Then f(t) tensor φ(t) has disjoint degree intervals for the different F
coordinates, so its coefficient span is the full F tensor Λ^qV. Its degree
is at most m n^q−1. Both factors are nonzero generically. Wedge multiplication
by a nonzero vector has rank binom(m−1,p), and multiplication by a nonzero
decomposable q-form has rank binom(2a,a), proving the formula for r.

In particular

    r/N -> [(p+1)/(2p+1)]2^(−q).

For any marked matrix space, γ<=ρ+r, by the elementary P+tY minor argument
in the preceding theorem. This uses the actual displayed curve, rather
than replacing its marks by generic elements of the coefficient space.

## 3. Odd forms asymptotically model any finite exterior-algebra action

The following reduction is useful beyond this example. Fix an integer s,
fixed odd q, and integer matrices A_1,...,A_s:U→W. Let u=dim U and define

    L_a=sum_i A_i tensor (φ_i wedge −):
           U tensor Λ^aV -> W tensor Λ^(a+q)V,

where the φ_i are independent generic q-forms and n=2a+q. Write
A=Λ(z_1,...,z_s), and let

    κ_j=rank[sum_i A_i tensor (z_i wedge −):
                      U tensor A_j -> W tensor A_(j+1)],
    j=0,...,s.

Then, in every characteristic,

    limsup_(a→∞) rank(L_a)/B <= 2^(−s) sum_j κ_j.          (3)

Here κ_j may be replaced by the characteristic-zero ranks of the same
integer matrices, giving a characteristic-independent upper bound.

To prove this, for j=0,...,s consider multiplication by φ_1...φ_s from
ordinary degree a−jq to a+(s−j)q. The multilinear product-rank lemma in
the preceding theorem gives rank

    h_j >= 2^(−s)(B−o(B)),

because every intermediate exterior dimension is B(1+o(1)) for fixed
s,q. These conditions hold simultaneously on a nonempty open set. Lift
bases of the product images. The induced homomorphism from a direct sum
of shifted free A-modules into ΛV is injective on its socle: its top-product
images are independent and occur in different ordinary degrees. Every
nonzero submodule of a finite free exterior-algebra module meets the socle,
so the entire homomorphism is injective.

On these independent free copies, the kernel of L_a has dimension at least

    sum_j [u binom(s,j)−κ_j] h_j.

Since every bracket is nonnegative, rank-nullity gives (3). Quantitatively,
if all h_j>=(1−η)B/2^s, then

    rank(L_a)/B <= 2^(−s)sum_j κ_j + uη.                  (4)

No freeness of the entire exterior algebra, no generic-exactness conjecture
for higher exterior forms, and no repetition of a coefficient group in the
multilinear product lemma is assumed.

## 4. The scalar response of the amplified tester

Apply (3) with s=m and A_i=(f_i wedge −):Λ^pF→Λ^(p+1)F. By source and
target dimensions alone,

    κ_j <= d min(binom(m,j),binom(m,j+1)).

For odd m=2p+1, the sum of these minima is 2^m−binom(m,p). Hence

    limsup ρ(T)/N <= 1−ε_p.

This upper bound is all that is needed. In characteristic zero the maps
have the indicated ranks by symplectic Lefschetz, but the proof of the
upper bound does not use that equality or any characteristic restriction.

## 5. The universal matrix for the padding response

For K_{2;5}, use E of dimension five. Apply (3) with s=5m and coefficient
matrices (e_i wedge −) tensor (f_j wedge −). The universal matrix is

    D: Λ²E tensor Λ^pF tensor Λ(U) ->
         Λ³E tensor Λ^(p+1)F tensor Λ(U),
    D=sum_(i=1)^5 sum_(j=1)^m
              (e_i wedge −) tensor(f_j wedge −) tensor(z_ij wedge −),
    U=E* tensor F*,     dim U=5m.                         (5)

The full exterior algebra Λ(U) in (5) means the direct sum of all its
grades. Define D_p=rank_C(D)/(d 2^(5m)). Equation (3) then gives
limsup τ/N<=D_p in every characteristic.

Each coefficient matrix of (5) is defined over the integers with entries
0,+1,−1. Its rank in positive characteristic is at most its rank over Q.
Thus a characteristic-zero calculation of D_p supplies an upper bound in
all characteristics; no positive-characteristic version of Kostant's theorem
is being asserted.

Unlike the previous one-factor odd-form tester, the universal map here is
part of a genuine complex. Its three wedge factors are odd, so D²=0.
The terms relevant to its rank are

    C^j=Λ^jE tensor Λ^(p−2+j)F tensor Λ(U),
    dim C^j=binom(5,j)binom(m,p−2+j)2^(5m).                (6)

The Λ(U) degree shifts by one at each differential. Since all its grades
are included, this does not change the dimensions in (6). Let H_j denote
the total dimension of the cohomology at C^j. Rank-nullity gives exactly

    rank(D)= [10d−5binom(m,p−1)+binom(m,p−2)]2^(5m)
                        −H_0+H_1−H_2.                    (7)

## 6. Identify the actual cohomology by particle-hole duality

Apply exterior duality only to the 5m variables z_ij. Their wedge operators
become contractions, up to harmless basis signs and determinant twists.
Consequently f_j wedge followed by contraction in z_ij becomes the matrix
unit E_(0,i) on

    Λ((C row_0 direct-sum E) tensor F)=Λ(C^6 tensor F).

The five E_(0,i) commute. They are the abelian nilradical of the upper
maximal parabolic GL_6 with Levi GL_1 times GL_5. The complex (6) is exactly
its Chevalley–Eilenberg cochain complex. A cochain generator has GL_1 weight
−1, while row_0 has weight +1. At cochain degree j, its row_0 occupancy is
p−2+j. Therefore the complex is the GL_1 weight p−2 part.

By exterior Cauchy decomposition,

    Λ(C^6 tensor F)=direct-sum_(λ⊂m^6) S_λ C^6 tensor S_(λ')F.

Kostant's parabolic theorem says that the degree-j cohomology of S_λ C^6
has GL_1 weight λ_(j+1)−j and GL_5 highest weight

    μ=(λ_1+1,...,λ_j+1, λ_(j+2),...,λ_6).

Here the first displayed segment has exactly j entries. The condition for
the desired weight is therefore

    λ_(j+1)=p+j−2.                                       (8)

Thus, for j=0,1,2, the exact cohomology dimensions are

    H_j=sum_(λ⊂m^6, λ_(j+1)=p+j−2)
                    dim S_μ C^5 · dim S_(λ') C^m.         (9)

This is a calculation of the actual differential (5), not a representation
upper bound whose multiplicity maps have been assumed nonzero. The primary
reference is Kostant, “Lie Algebra Cohomology and the Generalized Borel–Weil
Theorem”, Annals of Mathematics 74 (1961), Theorem 5.14. The PDF is saved as
`literature/kostant_1961_lie_algebra_cohomology.pdf`.

## 7. Exact comparison with the previously evaluated finite determinant

Set h=m+1=2p+2, L=m+5=2p+6 and M=L/2=p+3. Given λ in (9), define its six
strict particle coordinates z_i=λ_i+6−i. Equation (8) says that one of them
is fixed at M. The other five are exactly the particle coordinates

    y_i=μ_i+5−i.

The hook-content formula gives the following exact insertion identity:

    dim S_(λ') C^m
      = [m!/(M!)²] dim S_(μ') C^h · product_(i=1)^5 |y_i−M|. (10)

For clarity, in strict particle coordinates the dual Schur dimension is

    dim S_(λ') C^m
      = Δ(z) product_(i=1)^6(m+i−1)!
                    / product_(i=1)^6[z_i!(L−z_i)!].

The analogous formula for μ uses five particles, ambient dimension h=m+1,
and the same L. Cancelling the two expressions leaves m!, the fixed
particle denominator (M!)², and the five Vandermonde factors |y_i−M|.
This proves (10) directly, including every normalization factor.

Let β=(h−μ_5,...,h−μ_1), the rectangle complement of μ. Complementation
preserves both Schur dimensions and the absolute product in (10). Moreover

    ell(β)=#{i:β_i<p+i−2}=j,

and equality to a threshold is excluded. After dividing (9) by d2^(5m),
we obtain

    H_j/(d2^(5m))
      =C_p sum_(β⊂h^5, nonsingular, ell(β)=j)
           dim S_β C^5 dim S_(β') C^h
                    product_i |β_i−(p+i−2)|,
    C_p=(p+1)/[2^(10p+5)((p+1)(p+2)(p+3))²].              (11)

This is exactly the finite correction already evaluated in
`../../second_pass/young_and_stacked/plateau_joint_regimes.md`, equations
(11)–(13). It is an identity of dimension formulas, not an inference from
matching numerical samples.

Writing Corr_p=(-H_0+H_1−H_2)/(d2^(5m)), equation (7) becomes

    D_p=10−5p/(p+2)+p(p−1)/((p+2)(p+3))+Corr_p.            (12)

## 8. Why the cohomology correction is O(p^(−5/2))

Here are the finite determinant and estimate needed from the earlier note.
Under the probability weights

    Prob(β)=dim S_β C^5 dim S_(β') C^h / 2^(5h),

the five distinct y_i=β_i+5−i in [0,L] have weights proportional to
Δ(y)² product_i binom(L,y_i). Put x_i=y_i−M. Then

    Corr_p=−32(p+1) E[product_i x_i · 1_(#{i:x_i<0}<=2)]
                         /[((p+1)(p+2)(p+3))²].           (13)

The expectation is O(p^(5/2)). A short rigorous way to see this uses fixed
moment determinants. Let A_r=sum_(y>M)binom(L,y)(y−M)^r and
M_ab=sum_y binom(L,y)(y−M)^(a+b), a,b=0,...,4. The normalizer is det M,
and the signed restricted moment is the sum of the first three coefficients
of det[A_(a+b+1)(1+(-1)^(a+b+1)z)], divided by det M.

Centered binomial moments, normalized by 2^L L^(r/2), are bounded for each
r<=9. The full standardized moments converge to the Gaussian moments;
the resulting 5×5 Gram determinant has a positive limit. Hence the
normalizer is asymptotic to a positive constant times 2^(5L)L^10, while
all numerator coefficients are O(2^(5L)L^(25/2)). Their quotient is
O(L^(5/2)), proving Corr_p=O(p^(−5/2)).

The elementary part of (12) is 6+4/p+O(p^(−2)). Thus D_p−6=4/p+O(p^(−2)).
Together with ε_p~1/sqrt(πp), this proves (1) and (2).

## 9. Choosing finite parameters and scope

Fix any c>=0. Choose p large enough that c(D_p−6)<2ε_p. Then choose a
finite odd q such that [(p+1)/(2p+1)]2^(−q)<ε_p/4. Finally choose a large
enough for the two free-module error terms in (4), for s=m and s=5m, to
contribute less than ε_p to the joint margin. Equations (1) then give a
strictly negative value of

    [4γ+cτ−(4+6c)N]/N.

All three parameters are finite. The construction works over algebraic
closures in every characteristic. Over a finite field, actual scalar and padding ranks are at most the
algebraic generic upper bounds used here, so attaining the generic ranks
over that finite field is unnecessary. If the field has more elements
than the curve degree, its curve evaluations span the coefficient space
by the Vandermonde argument. No claim that one fixed finite field supports
arbitrarily large curve degrees is intended; `finite_amplifier_bounds.md`
checks explicit degree-admissible examples at the 256-bit scale.

`character_probe.py` computes (9) directly for p=1,...,6 and compares the
result with the independent 5×5 moment determinant. The p=2,...,6 comparisons
are exact. The 8019 character terms in total take approximately 0.03 seconds.
The retained JSON separates these exact arithmetic checks from the proof of
the differential identification. No large tester matrix was constructed.

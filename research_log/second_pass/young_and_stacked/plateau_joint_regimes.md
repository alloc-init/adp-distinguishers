# Exact growing-dimension plateau response and the reverse iterated limit

2 November 2026. Characteristic zero. This extends the plateau geometric
complex to an exact finite sum for every k>=5 and p>=2. It also computes
its k→infinity limit and proves that subsequently sending p→infinity
again gives quadratic coefficient 4π. Independent review pending.

Notation is that of `higher_plateau_asymptotic.md`:

    λ=((2p+1)^k,p,0^k),  ν=λ+e_(k+1),  dim V=2k+1,
    B=ψ, ε=1−ρ/B, τ=ρ(K_{2;5} tensor T).

The two iterated limits agree, but no uniform assertion for arbitrary
simultaneous k,p growth is inferred from that fact. Finite examples can
have (τ/B−6)/ε² below 4π: at p=2,k=10 the ratio is approximately 12.1174.
Their ε is bounded away from zero, so this is consistent with the earlier
fixed-k asymptotic.

## Exact scalar rank for all k and p

Marked-vector branching, with w=p+1−v, reduces the variable part of the
scalar-corank sum to

    sum_(w=1)^(p+1) w product_(j=2)^k [(p+j)²−w²]
       = (p+1)_k (p+2)_k/(2k),                              (1)

where (x)_r=x(x+1)...(x+r−1). To prove (1), put

    F(w)=(p+2−w)_k (p+1+w)_k.

Then F(w)−F(w+1)=2kw product_(j=2)^k[(p+j)²−w²], and the sum
telescopes from F(1) to F(p+2)=0. The remaining Weyl factors cancel to give

    ε_(k,p) = [k binom(2k,k)/2^k]
                product_(j=2)^k(p+j)/product_(j=1)^k(2p+2j+1)
            = [k binom(2k,k)/4^k]
                Γ(p+k+1)Γ(p+3/2)/[Γ(p+k+3/2)Γ(p+2)].        (2)

In particular

    ε_(infinity,p)=Γ(p+3/2)/(sqrt(π)Γ(p+2))
                  =binom(2p+2,p+1)/4^(p+1).                (3)

This is asymptotic to 1/sqrt(πp) as p grows.

## Exact cohomology correction

Put h=2p+2, d=2k−4 and t=p+3−k. In the previous geometric proof, the
zero locus Z is the relative Grassmannian Gr(k,V/ℓ) over P(W), where
W is the common kernel of five generic forms and dim W=d. Write
V=C^5 direct-sum W. Then

    V/ℓ = C^5 tensor O direct-sum Q_W,
    B_5|_Z = O_(P(W))(t) tensor (det R*)^h,

where R is the tautological rank-k bundle of the relative Grassmannian.
Relative Borel–Weil and vanishing give the pushforward

    O(t) tensor S_(h^k)(C^5 direct-sum Q_W*).                (4)

The rectangle branching rule is multiplicity free. Its summands are
indexed by partitions β=(β_1,...,β_5) contained in h^5, with

    α(β)=(h^(k−5),h−β_5,...,h−β_1),
    S_β C^5 tensor [O(t) tensor S_α Q_W*].                   (5)

Apply projective-space Borel–Weil–Bott to the weight (t,α,0,...,0) of
length d. The first shifted coordinate crosses k−5 fixed coordinates,
and then exactly

    ell(β)=#{j=1,...,5 : β_j < p+j−2}

additional coordinates. If β_j=p+j−2 for some j, the weight is singular
and contributes zero. Otherwise the unique cohomology degree is
k−5+ell(β). Let D_(k,p)(β) be the dimension of this cohomology. The
homology h_j of the five-direction Pieri complex is therefore exactly

    h_j = sum_(β nonsingular, ell(β)=j)
                  dim S_β C^5 · D_(k,p)(β).                 (6)

Writing R_a=product_(i=1)^k[1−a/((p+i)(p+i+1))], we obtain

    τ = B(10−5R_2+R_6)−h_0+h_1−h_2.                        (7)

The map identification is already established for the plateau complex,
so (7) is the actual tester rank, not a character upper bound.

For a direct exact calculation of D, sorting (t,α)+ρ and applying Weyl
is sufficient. A faster equivalent expression is

    D_(k,p)(β) = dim S_α C^(2k−5)
       · [(p+4)_(k−5)]²/(2k−5)!
       · product_(j=1)^5 |β_j−(p+j−2)|.                    (8)

Indeed the first-row Weyl factors are t−α_i+i. The fixed top and bottom
blocks each give (p+4)_(k−5), and the remaining five factors give the
last product. The sign of the unsorted Weyl product is exactly the Bott
cohomology parity.

The k=3 and k=4 cases use the same rectangle complement rule with the
rank restrictions on α and β retained. The implementation includes them;
for k=3 it reproduces the earlier explicit GL_7 correction.

## The limit k→infinity with p fixed

Let R_(k,p)=dim S_(h^k) C^(2k−5), and define

    C_(k,p) = (R_(k,p)/B)
                    [(p+4)_(k−5)]²/(2k−5)!.

For each fixed β⊂h^5, direct Weyl cancellation gives

    dim S_α C^(2k−5)/R_(k,p)
      = dim S_β C^5 · product_(l=0)^4
          [(k−l)_(β_(l+1)) (h−β_(l+1)+l+1)_(β_(l+1))]
          /[(5−l)_(β_(l+1)) (h−β_(l+1)+k−4+l)_(β_(l+1))]. (9)

As k→infinity this tends to dim S_(β') C^h by the hook-content formula.
The rectangular hook products and the source-size identity

    B = dim S_((2p+1)^k) C^(2k+1)
          · binom(2p+1,p) (k+p)!(k+p+1)!/[k!(k+2p+1)!]

also give

    C_(k,p) → C_p
      = (p+1)/[2^(10p+5)((p+1)(p+2)(p+3))²].               (10)

For example, (10) follows by expressing each rectangular hook product as
products of factorials; the powers of k cancel, leaving the power
2^(-5(h−1)) and the constant
(h−1)!/[binom(2p+1,p)(p+3)!²]. The latter equals
(p+1)/[((p+1)(p+2)(p+3))²].

Consequently the exact limiting correction is

    Corr_p = −C_p sum_(β nonsingular, ell(β)<=2)
         (-1)^ell(β) dim S_β C^5 dim S_(β') C^h
            product_j |β_j−(p+j−2)|.                      (11)

The infinite Euler products telescope:

    R_2→p/(p+2),       R_6→p(p−1)/((p+2)(p+3)).             (12)

Equations (3), (11) and (12) are an exact finite formula for the reverse
limit at every integer p>=2.

## A 5×5 determinant instead of enumerating partitions

The dual Cauchy identity says

    sum_(β⊂h^5) dim S_β C^5 dim S_(β') C^h = 2^(5h).

After normalization, these dimensions define a probability distribution.
Put N=h+4=2p+6, m=N/2=p+3 and y_j=β_j+5−j. The five y_j are distinct
integers in [0,N]. Weyl and hook-content formulas identify the distribution
as proportional to

    Δ(y)² product_j binom(N,y_j).

This is the five-particle symmetric Krawtchouk distribution, but no external
random-matrix theorem is needed for the following computation. Put x=y−m,

    A_r=sum_(y=m+1)^N binom(N,y)(y−m)^r,       r=0,...,9,
    M_ab=sum_(y=0)^N binom(N,y)(y−m)^(a+b),   a,b=0,...,4,
    P(z)=det[ A_(a+b+1)(1+(-1)^(a+b+1) z) ]_(a,b=0)^4.

Cauchy–Binet expands the moment determinant as a sum over five-point
subsets. Thus, if [z^ell] denotes a coefficient,

    E_p := sum_(ell=0)^2 [z^ell]P(z)/det M
         = E[ product_j x_j · 1_(#{j:x_j<0}<=2) ].

The zero-particle terms vanish automatically because of the product x_j.
Since 2^(5h) C_p=32(p+1)/[((p+1)(p+2)(p+3))²], (11) becomes

    Corr_p = −32(p+1) E_p/[((p+1)(p+2)(p+3))²].             (13)

This needs only moments of a single binomial distribution and a fixed
5×5 polynomial determinant. It avoids an O(p^5) partition enumeration.

## The reverse iterated quadratic limit is also 4π

For fixed r<=9, the centered binomial moments and positive-half moments
satisfy

    2^(-N) A_r = O(N^(r/2)).

Moreover the full standardized moments converge to those of a normal
variable of variance 1/4. These are elementary fixed-moment consequences
of writing the centered binomial variable as a sum of independent
Rademacher variables; higher fixed moments give uniform integrability for
the positive-half moments.

Factoring the row and column powers of N from the two 5×5 determinants
shows det M is asymptotic to a positive constant times
2^(5N) N^10. The constant is a Gaussian moment determinant and is strictly
positive because the functions 1,x,...,x^4 are linearly independent in
Gaussian L². Every coefficient of P is O(2^(5N) N^(25/2)). Therefore

    E_p=O(p^(5/2)),       Corr_p=O(p^(-5/2)).                (14)

The limiting Euler surplus in (12) is 4/p+O(p^(-2)), while
ε_(infinity,p)²=1/(πp)+O(p^(-2)). Thus

    lim_(p→∞) lim_(k→∞) (τ/B−6)/ε² = 4π.                 (15)

This proves the reverse iterated limit without assuming any uniformity
in the original fixed-k cohomology estimate. It still does not exchange
the limits or bound every simultaneous path k=k(p).

## Calibration and reproducibility

`plateau_exact_joint.py` implements (6)–(9) in exact arithmetic. Initial
p=2 cases k=3,...,20 took less than 0.003 seconds each. The optimized
five-row Weyl ratio was checked against the direct factor product in
3132 cases (k=5,...,10 and p=2,3); the k=3 result equals the independently
derived GL_7 formula. At p=5,k=100 the run took 0.04 seconds; k=1000 took
2.3 seconds. At p=10,k=1000 exact large-integer arithmetic took 65.6 seconds.

Two early large-integer result writes exceeded Python's default decimal
conversion limit after the computations completed. The script now explicitly
allows its internally generated integers to be serialized. This is a
recording failure, not a mathematical test failure; those initial partial
outputs are marked as such in the corresponding log files.

`plateau_reverse_limit.py` implements (13) and the exact scalar/Euler limits.
Its determinant was checked against explicit β sums at p=2,3,5. The table
p=2,3,5,10,20,50,100,200,500,1000 takes approximately 0.1 seconds in total.
The exact rational results are saved in `plateau_reverse_limit.json`.
At p=1000 the ratio is approximately 12.5920 and tends to 4π as proved.
The finite-rank computations are supplementary checks; (15) follows from
the cohomological formulas and moment bounds above.

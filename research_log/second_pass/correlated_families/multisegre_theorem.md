# Higher tensor gradings: an exact new family with the old limiting threshold

2 November 2026. Characteristic zero. The canonical representation lemma
below was independently checked by the Young-families agent.

This family extends the parent's two-factor Sylvester construction to
arbitrarily many tensor factors. Its actual response can be calculated
exactly. All regular dimension shares are bounded by the existing padding
threshold; increasingly many small shares approach that threshold.

## Construction, nc rank, and actual curve

Let V_i,S_i have dimensions n_i,s_i>0, i=1,...,d, and assume

    sum_i s_i/n_i=1.

Set Z=tensor_i V_i, B=dim Z, and

    U=direct-sum_i [ S_i tensor (tensor_(j!=i) V_j) ].

Thus dim U=B. For coefficient vectors x_(i,a) in V_i, T(x):U->Z inserts
x_(i,a) into factor i and sums over i,a. The coefficient groups are
independent, but the tensor target couples their images; this is not a
block-triangular sum of the old one-grading spaces.

The space has full nc rank B. One proof uses the action of
G=product_i(GL(V_i) times GL(S_i)). The source is a multiplicity-free sum
of d distinct irreducible G-modules. If a shrunk subspace existed, the
unique smallest subspace of maximal shrinkage would be G-invariant
(the usual intersection/submodularity argument). It would therefore be
a sum of whole source summands. The coefficient images of every nonzero
source summand span all of Z, so no such sum is shrunk. This proves the
claim. The proof is a semistability argument, not a sampled nc-rank guess.

For generic coefficients, L_i=span_a x_(i,a) has dimension s_i. The image
quotient is tensor_i(V_i/L_i), so

    rho=B-Delta,     Delta=product_i(n_i-s_i).              (1)

Choose nondegenerate rational-normal vectors v_i(t) in V_i and put
x_(i,a)(t)=t^(N_(i,a)) v_i(t), with sufficiently separated exponent
intervals. The resulting curve spans every coefficient direction and
has all vectors within a group collinear. Its exact generic rank is

    r=B-product_i(n_i-1).                                 (2)

The actual gate satisfies rho<=gamma<=rho+r. Scaling all n_i,s_i by a
common integer keeps their ratios fixed and makes r/B tend to zero.
Thus gamma/B tends to rho/B, without needing a separate gate formula.

## The regular regime and the canonical active map

Assume n_i>=5s_i for every i, and write lambda_i=s_i/n_i<=1/5.
Five generic coefficient selections give5s_i independent vectors in each
V_i. Equivariance identifies their span with E* tensor S_i, dim E=5,
and leaves a complement of dimension n_i-5s_i.

Expanding the target over active factors and complements reduces the
actual K_{2;5} map to copies of

    D_m: Lambda^2 E tensor direct-sum_(i=1)^m (E*)^(tensor(m-1))
          -> Lambda^3 E tensor (E*)^(tensor m).

The i-th summand inserts sum_a(e_a wedge -) tensor e_a* into slot i.
Define H_m=dim coker D_m. Then

    H_m=sum_(j=0)^floor(m/2)
        [binom(m,j)-binom(m,j-1)]
        dim S_(m-j+1,j+1)(C^5),                           (3)

where binom(m,-1)=0. In particular

    H_0,...,H_5 = 10,40,155,574,2030,6880,
    rank D_1,...,rank D_5 = 10,95,676,4220,24370.

These are actual ranks. The proof of(3) is given next.

## Actual-image proof by antisymmetrizers

Use a compact invariant Hermitian product. The orthogonal cokernel of
D_m is the intersection of the kernels of its adjoint contractions.
Under Hodge duality Lambda^3 E=det(E) tensor Lambda^2 E*, these become
wedging the distinguished two exterior slots with each tensor slot.
Equivalently, they are the three-slot antisymmetrizers P_j on slots
{1,2,j}, j=3,...,m+2, restricted to tensors alternating in slots1,2.

Let Omega_r be the sum of all transpositions on r tensor slots. Direct
expansion of the six-term antisymmetrizer gives

    sum_j P_j = [m-1-Omega_(m+2)+Omega_m]/3.

This is a positive operator, so its kernel is the intersection of the
individual kernels. Decompose the last m tensor slots by Schur-Weyl
duality. On a Specht_lambda component, the exterior Pieri rule decomposes
Lambda^2 E* tensor S_lambda E* multiplicity-freely into S_nu E*, where
nu/lambda is a vertical two-strip. The displayed operator has eigenvalue

    [m-1-(content(nu)-content(lambda))]/3.

If the added cells lie in rows i<j, their content sum is
lambda_i+lambda_j+2-i-j<=m-1. Equality holds precisely for i=1,j=2 and
lambda supported on at most two rows. Therefore the kernel is exactly

    direct-sum_(lambda partitions m, length<=2)
        S_(lambda_1+1,lambda_2+1) E* tensor Specht_lambda,

up to the determinant twist. The Specht multiplicity is
binom(m,j)-binom(m,j-1), proving(3). This rules out a hidden rank drop in
representation multiplicities.

## Exact response for arbitrary regular shares

Let W(z)=product_i(1-5lambda_i+lambda_i z), and write W(z)=sum_m w_m z^m.
The active/complement decomposition gives

    tau/B=10-sum_m w_m H_m,
    Delta/B=product_i(1-lambda_i).                         (4)

For equal shares lambda_i=1/d, d>=5,

    tau/B=10-d^(-d) sum_m binom(d,m)H_m(d-5)^(d-m).         (5)

There is a short generating-function form. Put

    Q(z)=10+20z+(35/2)z^2+(22/3)z^3
              +(19/12)z^4+z^5/6+z^6/144.

Then

    sum_m H_m z^m/m! = exp(2z)Q(z).                       (6)

For completeness, the Weyl and hook formulas, with a>=b>=0, give
f_(a,b)/(a+b)!=(a-b+1)/[(a+1)!b!] and

    dim S_(a+1,b+1) C^5
      =(a-b+1)(a+3)(a+4)(a+5)(b+2)(b+3)(b+4)/144.

Set u=a+1, v=b and A(u)=(u+2)(u+3)(u+4). Symmetrizing the sum over u>v
expresses its generating function as

    [M_2(z)M_0(z)-M_1(z)^2]/(144z),
    M_j(z)=sum_(u>=0) u^j A(u) z^u/u!.

The three M_j are exp(z) times

    24+36z+12z^2+z^3,
    60z+60z^2+15z^3+z^4,
    60z+180z^2+105z^3+19z^4+z^5,

respectively. Their difference gives exactly(6).

Writing Q(z)=sum_j Q_j z^j, formula(5) becomes the finite six-term formula

    tau/B=10-d^(-d) sum_(j=0)^6 Q_j(d)_j(d-3)^(d-j),       (7)

with falling factorial(d)_j, understood as zero for j>d.
For general shares an equivalent expression is

    tau/B=10-sum_(j=0)^6 Q_j W^(j)(2).                    (8)

## Unequal shares cannot improve the known threshold

The sufficient padding ratio based only on gamma>=rho is

    C(lambda)=4 product_i(1-lambda_i)
                 /[4-sum_m w_m H_m].                    (9)

Splitting a share lambda into two positive shares a+b=lambda replaces
its factor in W by the old factor plus ab(z-5)^2. All coefficients of
the remaining factors are nonnegative because every share is<=1/5.
Moreover, every coefficient of the exponential generating function of
H_(m+2)-10H_(m+1)+25H_m is positive:

    exp(2z)[Q''-6Q'+9Q],
    Q''-6Q'+9Q =
      5+14z+(89/2)z^2+(94/3)z^3+(227/24)z^4+(5/4)z^5+z^6/16.

Thus splitting increases the K_{2;5} corank sum in(4). It also increases
the scalar-deficit product, since(1-a)(1-b)=1-lambda+ab.
Repeatedly split all shares until the maximum tends to zero. Then
W(z) tends to exp(z-5), and its first six derivatives at2 tend to exp(-3).
Consequently

    tau/B -> 10-8149/(144 exp(3)),
    Delta/B -> exp(-1).

The limiting corank8149/(144 exp(3)) is below4; monotonicity therefore
also verifies the positivity of every denominator in(9). It follows that

    C(lambda) < (4/exp(1))/(4-8149/(144 exp(3)))
               = 1.244374632461704... .                  (10)

The limit is approached by taking d large, then scaling the dimensions
so that the actual curve rank becomes negligible. This is exactly the
known stacked threshold. No regular mixed-tensor profile improves it.
The result does not treat a share lambda_i>1/5, where the five selections
have unavoidable linear relations within that factor.

## Calibrated exact checks

`multisegre.py` computes the canonical maps by torus-weight blocks,
using exact arithmetic modulo65521. Its m=3 calibration took0.016sec.
The full checks m=1,...,5 took about1.1sec; the largest block was570x750.
Every rank equalled(3), giving an independent finite-field check of the
actual-image proof. It also evaluated balanced d through100 and91 random
rational regular profiles. Exact values and timings are preserved in
`multisegre_results.json`.

For orientation, the limiting-in-size ratios at d=5,10,20,100 are
0.72883,0.95198,1.08747,1.21102. These are candidate-family evaluations;
they do not establish the unrestricted ADP inequality.

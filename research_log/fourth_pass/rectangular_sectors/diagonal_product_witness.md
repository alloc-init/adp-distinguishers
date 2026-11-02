# Diagonal coefficient products give explicit finite rank witnesses

2 November 2026. These are exact algebraic lower witnesses for products of
rectangular-sector coefficients. They yield rigorous scalar and padding
upper bounds, without constructing the enormous tester matrices.
The finite scan below does not improve the supplied padding ratio.

Use odd Q, n=2a+1, and the invariant algebra

    M=(Lambda(V tensor W))^SL(W),     dim W=Q.

Its sector k is S_(Q^k)V. Work in characteristic zero or ell>nQ.
Let e_1,...,e_n be a basis of V and write theta_r=alpha(e_r), the full
exterior volume of row e_r tensor W. The theta_r anticommute and square
to zero. Choose s coefficient forms

    phi_i=sum_(r=1)^n c_(i,r) theta_r,    i=1,...,s,

where every s-column minor of C=(c_(i,r)) is nonzero. Over the requested
large field, the Vandermonde matrix c_(i,r)=r^(i-1) is an explicit choice.
Then every restriction to t active rows has coefficient rank min(s,t).

## 1. Decompose the row algebra

As a GL(W) representation, one row splits into

    Lambda W = [F direct_sum det W] direct_sum H,
    H=direct_sum_(r=1)^(Q-1) Lambda^r W.

Fix ell inactive rows carrying H and let the other t=n-ell rows carry
only their empty and full occupancies. The latter factor is an exterior
algebra on t generators theta_r, each with GL(W) weight det W.
On the inactive rows theta_r acts as zero. Thus the product
phi_1...phi_s acts, on this summand, as multiplication by s independent
linear generators of the active exterior algebra if t>=s, and as zero
otherwise.

Let h_(ell,d) be the multiplicity of det(W)^d in H^tensor ell.
At sector k, a multiplicity vector of determinant degree d is paired
with active exterior degree k-d. The exact rank of the product on the
active factor is binom(t-s,k-d). Consequently

    R_s(n,k,Q)
      =sum_(ell=0)^(n-s) binom(n,ell)
                     sum_d h_(ell,d) binom(n-ell-s,k-d).       (1)

Binomial coefficients outside their ordinary range are zero. This is an
exact rank for the displayed coefficient specialization, hence a lower
bound on the rank for generic independent Sym^Q V coefficients.

The row decomposition is compatible with SL(W). Taking invariants is
exact in the stated semisimple degree range, so determinant multiplicities
may be counted summand by summand. Super tensor signs from inactive rows
only rescale the active coefficient columns by signs and do not change
the independence or rank calculation.

## 2. Compute the multiplicities by exact binomial inversion

Put D_(u,k)=dim S_(Q^k) F^u. Exterior Cauchy and the same row splitting give

    D_(u,k)=sum_(ell=0)^u binom(u,ell)
                       sum_d h_(ell,d) binom(u-ell,k-d).       (2)

Starting with h_(0,0)=1, solve (2) recursively for h_(u,k). All quantities
are nonnegative integers. The support satisfies

    ell <= Qd <= ell(Q-1),

since each inactive row has ordinary exterior degree between 1 and Q-1.
Thus (1) is computed from short character tables and rectangle dimensions.
No numerical approximation or sampled-rank upper bound enters.

As an independent check, `diagonal_witness_check.py` constructs the
coefficient sector Sym^Q V directly inside Lambda^Q(V tensor W), using
its exterior monomial expansion. It applies the displayed diagonal forms
and evaluates sparse column ranks modulo 65521. Fifteen cases, including
Q=3 and Q=5 and products through four coefficients, match (1) exactly.
The run takes about 0.01 seconds. These modular calculations check the
implementation; the arbitrary-characteristic-range statement follows
from the algebraic decomposition above.

## 3. Scalar and marked gate bounds

Write B=D_(n,a), r=D_(n-1,a). Since every coefficient has odd degree,
its square is zero. The preceding map from sector a-1 has generic rank
at least

    L=max(floor(D_(n,a-1)/2)+1, R_1(n,a-1,Q)).

The first term is the strict scalar/nc comparison, using the full possible
nc rank of the preceding stage. The second is the explicit witness (1).
On the generic coefficient, the image of that preceding map lies in the
kernel of the central map. Therefore

    rho <= B-L,
    gamma <= B-L+r.                                        (3)

The second inequality retains the pure-power actual curve and uses the
universal marked-gate bound gamma<=rho+r.

## 4. Padding bound from five coefficient products

For j=3,4,5, generic multiplication by phi_1...phi_5 beginning in sector
a-j has rank at least R_5(n,a-j,Q). These lower bounds hold simultaneously
on a nonempty open set of coefficient tuples. They therefore give the
same independent free-exterior-module embeddings as in the original
odd-form proof.

Let H_j be the larger of this witness and the existing Sylvester-product
bound. The canonical K_(2;5) operator has dimension-forced kernel counts
50,40,10 in internal degrees j=3,4,5. Hence

    tau <= U=10B-50H_3-40H_4-10H_5.                         (4)

Combining (3) and (4), every c with

    c < 4(L-r)/(U-6B)

is excluded when L>r and U>6B. This is a sufficient finite obstruction
from our upper bounds, not the exact necessary ratio of the family.

## 5. Exhaustive finite scan of this bound

`finite_diagonal_bounds.py` uses exact integer dimensions and rational
ratios. Calibration at (a,Q)=(3,3),(5,3) took about 0.003 seconds.
It then checked all 96 pairs with a>=3, odd Q>=3, and B<=2^64 in about
0.12 seconds. The relevant range is finite: Q>=3 excludes a>=13,
and a>=3 excludes Q>=125. These exclusions follow by monotonicity of the
positive Weyl dimension factors; the script's loop bounds exceed them.

The best certified ratio is

    a=12, Q=3, n=25,
    B=738012266260200000 < 2^60,
    r=114801908084920000,
    L=323931972277234604,
    upper gamma=528882202067885396,
    upper tau=6190740964988088000,
    c_lower=52282516048078651/110166710464180500
           =0.4745763563946818... .

For comparison, the strict scalar/nc term alone gives only
floor(D_(25,11)/2)+1=239853986534565001, so the diagonal scalar witness
is materially stronger. It still does not make the padding bound strong
enough to improve the supplied approximately 1.2443746 obstruction.

The cases a<3 have H_3=H_4=H_5=0, so U=10B and this particular bound can
certify a ratio at most one even with an ideal scalar/gate upper bound.
The Q=1 family is the ordinary central vector-Koszul family and is not a
new candidate in this search.

The scan excludes no actual tester or exact rank behavior. A stronger
kernel argument could improve these upper-response bounds; this is a
precise limitation of the present witness mechanism.

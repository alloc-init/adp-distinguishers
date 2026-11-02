# Padding bounds from fewer independent coefficient directions

2 November 2026. Proved by a direct generalization of the audited
cross-Casimir calculation. The formula proposed by the root agent is
verified below without assuming that an absent representation alone
determines the rank.

## General canonical map and its actual cokernel

Let `E=F^r`, `S=F^s`, and `F=E* tensor S`, with basis `x_(i,j)`.
For `1<=k<=r`, use the integer matrix

    D: Lambda^(k-1)E tensor S tensor Lambda^(d-1)F
       -> Lambda^k E tensor Lambda^d F,
    D(eta tensor s_j tensor w)=sum_i e_i wedge eta tensor x_(i,j) wedge w.

In orthonormal exterior bases, multiplication gives

    DD^t=-sum_(i,l) rho_(Lambda^k E)(E_(i,l)) tensor rho_(Lambda F)(E_(l,i)).

This is minus the cross-Casimir, because `E` acts dually on `F`.
Exterior Cauchy decomposes `Lambda F` into
`S_lambda E* tensor S_(lambda^T)S`, for `lambda` in the `r by s` box.
The Pieri summands after tensoring by `Lambda^k E` have `E*` highest
weights `nu=lambda-1_I`, where `I` has cardinality `k` and `nu` is
dominant. With

    c(lambda)=sum_i lambda_i(lambda_i+r+1-2i),

the eigenvalue of the displayed actual operator is

    [k(r+1-k)+c(lambda)-c(nu)]/2
      =sum_(i in I)lambda_i
         +sum_(i=r-k+1)^r i-sum_(i in I)i.             (1)

Both terms on the last line are nonnegative. The second is zero only
for the last `k` indices, and then the first is zero exactly when those
rows of `lambda` vanish. Put `h=r-k`. The zero eigenspaces therefore have
`lambda` of length at most `h`, and their `E*` dimensions are
`dim S_(lambda+(1^h)) F^r` after a determinant twist. Hence the actual
cokernel Hilbert polynomial is

    kappa_(r,h)(z)=sum_(lambda subset (s^h))
       dim S_(lambda+(1^h))F^r dim S_(lambda^T)F^s z^|lambda|.  (2)

Over the reals `D` and `DD^t` have the same rank, so (2) computes the
actual cokernel. The integer eigenvalues in (1) are at most
`ks+k(r-k)`. For all maps used here (`r<=5,k<=3`) they lie in
`0,...,3s+12`. The same square-free integer annihilating polynomial
argument as in the [five-color proof](../../fifth_pass/new_group_families/row_casimir_exact.md)
transfers the actual rank to every prime characteristic above `3s+12`.

## Decomposing the restricted padding

Restrict the five padding coefficient directions to a fixed `r`-space
inside `F^5`. Splitting the exterior powers along its complement gives:

    r=4: K_(2;4) plus K_(1;4),
    r=3: K_(2;3) plus 2K_(1;3) plus K_(0;3),
    r=2: 3K_(1;2) plus 3K_(0;2),
         together with a zero target block and a zero source block.

The target dimension of the first two displayed active sums is ten;
the active two-color target dimension is nine, with one additional
identically zero target summand.

Only `h=0,1,2` are needed in (2). Write

    L_r(z)=sum_(u=0)^s binom(u+r,r-1)binom(s,u)z^u,

    Q_r(z)=sum_(s>=a>=b>=0) e_r(a,b)
         [binom(s,a)binom(s,b)-binom(s,a+1)binom(s,b-1)]z^(a+b),

where

    e_3(a,b)=(a-b+1)(a+3)(b+2)/2,
    e_4(a,b)=(a-b+1)(a+3)(a+4)(b+2)(b+3)/12.

The active cokernel polynomials are

    K_4=Q_4+L_4,
    K_3=Q_3+2L_3+1,
    K_2=3(L_2+1).                                    (3)

For example, when `r=3,s=1`, `L_3=3+6z`, `Q_3=3+8z+6z^2`,
and `K_3=10+20z+6z^2`, providing a small direct consistency check.
The free zero-target summand for two colors is not included in `K_2`.

## Spectators and the primitive quotient

When `N>=rs`, the `rs` generic coefficient vectors are independent.
The active ordinary-exterior cokernel has Hilbert series

    H_r(z)=K_r(z)(1+z)^(N-rs).

Quotienting by the symplectic relation replaces this by `C_r/omega C_r`.
Consequently, with `d_r=10` for `r=3,4` and `d_2=9`,

    tau_restricted >= d_r P(N,a+1)-[z^(a+1)]H_r(z).    (4)

The two-color zero-target summand becomes a free copy of the primitive
algebra `A`; its cokernel is exactly `A_(a+1)` and contributes no rank.
Thus using `d_2=9` and the active cokernel is stronger than bounding that
summand by a whole ordinary-exterior homogeneous component.

When `2a<=N-rs`, a symplectic form supported on the spectator space is
injective on every relevant homogeneous summand below the middle
exterior degree. Openness and the same nondegenerate-form argument as
in the five-color case make the restricted rank exact:

    tau_restricted = d_r P(N,a+1)
       -[z^(a+1)](1-z^2)H_r(z).                       (5)

Each restricted color map is a specialization of the full five-color
padding, so its rank is a lower bound for the latter. Additional row
specialization permits using (4) at
`u=min(s,floor(N/r))`, and (5) at
`t=min(s,floor((N-2a)/r))`; a zero row count is omitted. All comparisons
retain the original full-space value of `b`.

These formulas are implemented in
[restricted_color_padding.py](restricted_color_padding.py). The main
[coefficient scan](coefficient_cap_scan.py) evaluates them only on tuples
not already excluded by its earlier lower bounds. The targeted check of
the 16,412 former survivors took 0.081 seconds and removed 11,009 more
tuples. The final authoritative counts are in the main README and JSON.
No numerical matrix rank experiment or conjectural maximal-rank property
of a generic linear quotient is used.

# Independent audit of the row-stack cross-Casimir proof

2 November 2026. Reviewed `../new_group_families/row_casimir_exact.md`
and the primitive quotient step in `primitive_vector_result.md`.
The actual-rank argument, its sign and indexing, and its characteristic
transfer check out. No sampled upper rank is required.

On the target Lambda^3 E tensor Lambda^h(E* tensor S), direct multiplication
of the integer matrix and its transpose gives

    DD^t=sum_(i,k,j) (e_i wedge iota_k) tensor (x_ij wedge iota_kj).

Since E_(ki) acts on E* as -x_i iota_k, this is **minus** the cross-Casimir.
For the Pieri calculation,

    Lambda^3 E = det(E*)^(-1) tensor Lambda^2 E*.

Adding a vertical two-strip to lambda and then subtracting one from all
five rows is exactly nu=lambda-1_I, where I is its complementary
three-row set and nu remains dominant. Negative final entries are allowed
determinant twists; excluding them would incorrectly remove the cokernel.

With c(mu)=sum_i mu_i(mu_i+6-2i), one has c(Lambda^3 E)=9 and

    (9+c(lambda)-c(nu))/2 = sum_(i in I) lambda_i +12-sum_(i in I)i.

This is nonnegative because sum I<=12. It vanishes precisely at
I={3,4,5}, lambda_3=lambda_4=lambda_5=0. The resulting
nu=(a,b,-1,-1,-1) has dimension dim S_(a+1,b+1) E*, giving the stated
kappa_s polynomial, including its multiplicity S_(2^b,1^(a-b)) S.

Over the reals, rank(DD^t)=rank(D). The displayed integer eigenvalues
therefore compute the actual cokernel, rather than just missing
representation constituents.

The characteristic argument is also valid. The square-free polynomial
product_(j=0)^(3s+12)(X-j) annihilates the integer matrix M=DD^t over Q,
and hence over Z. Its characteristic polynomial has the same integer
linear factors with their characteristic-zero multiplicities. Reduction
modulo a prime ell>3s+12 preserves distinctness of the factors. Thus M
is still diagonalizable and has exactly the same zero-eigenvalue
multiplicity. This remains true even if a multiplicity exceeds ell:
uniqueness of factorization of the characteristic polynomial retains
the exponents. Finally

    rank(D mod ell)>=rank(M mod ell)=rank(D over Q),

while vanishing of all larger integer minors gives the reverse
inequality. This proves exact rank transfer without invoking modular
Schur semisimplicity.

For the primitive quotient, multiplication by the even omega preserves
the ordinary padding image. Right exactness gives

    coker(D_A)=C/omega C.

At target degree h=a+1 its dimension is at least dim C_h-dim C_(h-2).
Using the exact ordinary cokernel dimensions gives

    tau_A<=tau_E(a)-tau_E(a-2),

with the separate domain/target size upper bound applied as in the note.
The subtraction would be unjustified using only an ordinary padding
upper bound; the Casimir calculation supplies the exact second term.

The primitive Sp-module and symplectic Lefschetz statements retain their
own large-characteristic hypotheses. The bound ell>3s+12 concerns the
canonical row-padding rank and does not replace those assumptions. All
are harmless in the user's stipulated field range and the finite scan.

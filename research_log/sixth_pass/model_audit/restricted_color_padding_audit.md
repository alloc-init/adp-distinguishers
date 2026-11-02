# Independent audit of restricted-color primitive padding

2 November 2026. Reviewed `restricted_color_padding.py` in the sibling
`small_coefficient_families` directory and independently derived its
generalized cross-Casimir formula. The spectral sign, cokernel dimensions,
color multiplicities, two-color free summand, characteristic transfer,
and lower-bound implementation are valid. No large finite screen was
repeated.

## Generalized ordinary cokernel

Let E have dimension r, S dimension s, and `F=E* tensor S`. At target
padding degree k and exterior degree d, the canonical map is

\[
D:\Lambda^{k-1}E\otimes S\otimes\Lambda^{d-1}F
 \longrightarrow\Lambda^k E\otimes\Lambda^d F,
\qquad
D=\sum_{i,j}(e_i\wedge-)\otimes(x_{ij}\wedge-)
\]

on the j-th source row. In the standard orthonormal subset bases,

\[
DD^t=\sum_{i,l,j}(e_i\wedge\iota_l)
 \otimes(x_{ij}\wedge\iota_{lj}).
\]

The E action on F is dual: `E_{li}` acts by
`-sum_j x_{ij} wedge iota_{lj}`. Hence this is **minus** the cross-Casimir,
with the same sign as in the five-color proof.

Write

\[
c(\mu)=\sum_{i=1}^r\mu_i(\mu_i+r+1-2i).
\]

The exterior Cauchy constituents are `S_lambda E* tensor S_(lambda^T)S`,
with `lambda subset (s^r)`. Since
`Lambda^k E=det(E*)^(-1) tensor Lambda^{r-k}E*`, the Pieri constituents
have dominant weights `nu=lambda-1_I`, where `|I|=k`. The eigenvalue is

\[
\frac{c(\Lambda^kE)+c(\lambda)-c(\lambda-1_I)}2
=\sum_{i\in I}\lambda_i+
 \frac{k(2r+1-k)}2-\sum_{i\in I}i.
\tag{1}
\]

Here `c(Lambda^k E)=k(r+1-k)`. The middle constant equals the sum of the
last k indices. Thus (1) is nonnegative and vanishes exactly when I is
that last k-set and all corresponding lambda entries vanish. Put h=r-k.
The zero eigenvalues therefore have `length(lambda)<=h`; their determinant
twist has the same dimension as `S_(lambda+(1^h)) E*`. The exact active
cokernel polynomial is

\[
\kappa_{r,h}(z)=\sum_{\substack{\ell(\lambda)\le h\\\lambda_1\le s}}
 \dim S_{\lambda+(1^h)}F^r\,
 \dim S_{\lambda^T}F^s\,z^{|\lambda|}.
\tag{2}
\]

As before, `rank(DD^t)=rank(D)` over the reals turns the zero-eigenspace
count into the actual cokernel dimension. Negative final entries in nu
are legitimate determinant twists and have been retained.

Every eigenvalue is an integer between zero and
`ks+k(r-k)`. For the uses here `r<=5,k<=3`, so the common bound `3s+12`
is sufficient. The integer matrix `DD^t` is annihilated by the product
of `(X-j)` over this interval. Its integer characteristic polynomial
has the same factors with their characteristic-zero multiplicities.
For primes above `3s+12`, the roots remain distinct; the exact zero
multiplicity and then the rank of D transfer exactly by the same argument
as in the fifth pass. No modular Schur semisimplicity assumption is needed.

## Multiplicities after restricting the five colors

Decompose the five-dimensional padding space as `E_r direct-sum Z`, where
`dim Z=5-r`, and set the last `5-r` coefficient masks to zero. A target
component of E-degree k has multiplicity `binom(5-r,3-k)`. For k>=1 its
cokernel is (2) with h=r-k. The k=0 target component is free, since the
differential always increases the E degree. It has multiplicity
`binom(5-r,3)`.

This yields the following active cokernel polynomials, before adding
`N-rs` spectator exterior variables:

| Colors | Active cokernel | Free full-exterior copies |
|---:|:---|---:|
| 4 | `kappa_(4,2)+kappa_(4,1)` | 0 |
| 3 | `kappa_(3,2)+2kappa_(3,1)+1` | 0 |
| 2 | `3kappa_(2,1)+3` | 1 |

Here `kappa_(r,0)=1`. The free two-color copy is `Lambda(V)` itself,
including all N exterior coordinates, not just the spectator coordinates.

The code's one-row term
`binom(u+r,r-1)binom(s,u)` is exactly the h=1 contribution. The two-row
Schur dimensions used for h=2 are, respectively,

\[
\dim S_{(a+1,b+1)}F^3
 =\frac{(a-b+1)(a+3)(b+2)}2,
\]

\[
\dim S_{(a+1,b+1)}F^4
 =\frac{(a-b+1)(a+3)(a+4)(b+2)(b+3)}{12}.
\]

Their multiplicity is
`binom(s,a)binom(s,b)-binom(s,a+1)binom(s,b-1)`.
The implementation matches these formulas and correctly imposes a<=s.

## Primitive quotient, especially the free copy

Multiplication by omega acts only in V. It preserves the displayed
padding-degree direct sum, including the free summand. Therefore in the
two-color case its quotient is exactly one copy of
`A=Lambda(V)/(omega)`, plus the quotient of the active cokernel C by omega.
At target degree a+1 this gives

\[
\tau_{\text{two colors}}
 =9P(N,a+1)-\dim(C/\omega C)_{a+1}.
\]

Using `dim(C/omega C)<=dim C` proves the implemented lower bound with
coefficient **9**, rather than subtracting an unnecessarily large free
ordinary-exterior dimension from coefficient 10. For three and four
colors there is no free copy, and the target coefficient remains 10.

For every color count, specialize omega to a maximal-rank spectator form.
When `2a<=N-rs`, its action from degree a-1 to a+1 is injective on every
active-cokernel spectator summand. The same nonempty-open argument as in
the five-color proof then gives exactness for generic coefficients and
the fixed nondegenerate omega. Thus replacing the spectator binomial
function by `P(N-rs,j)` in this region is valid. All of these ranks are
absolute ranks and remain lower bounds for the full five-color, full-row
padding map by setting unused coefficients or rows to zero.

## Small independent consistency checks

At s=1 the code gives active polynomials

\[
r=2:\ 9+9z,\qquad
r=3:\ 10+20z+6z^2,\qquad
r=4:\ 10+30z+20z^2.
\]

These reproduce the ordinary local rank profiles
`[9,9,0]`, `[10,24,10,0]`, and `[10,40,40,10,0]` after restoring the
two-color free copy.

An independent dense Kronecker construction at `r=2,s=2,N=4,a=1`
gave ordinary rank 42 modulo 65521, agreeing with (2) and the free-copy
count. Projecting by an explicit symplectic form gave primitive rank 39,
consistent with the new rigorous lower certificate 33. This small modular
check audits the map and units; the field-uniform theorem is the spectral
and quotient proof above. No new dependency was installed.

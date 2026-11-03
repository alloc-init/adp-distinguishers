# Primitive vector stacks: exact responses in a finite-size region

2 November 2026. This is the q=1 subfamily of primitive symplectic
multiplication. Unlike the higher-odd-degree cases, its padding bound can
be computed without a free-module product estimate.

Let N=2n, A=Lambda(k^N)/(omega), and

    P(N,j)=binom(N,j)-binom(N,j-2), 0<=j<=n.

For 1<=a<n and s>=2, take the coefficient space of row maps

    (A_a)^s -> A_(a+1), (w_j) maps to sum_j v_j wedge w_j.

Set source=sP(N,a), target=P(N,a+1), and b=min(source,target). The
Sp_N times GL_s irreducibility argument gives psi=b. The actual spanning
curve of row covectors times symplectic isotropic vectors has rank

    r=P(N-1,a).

If a square presentation is needed, pad the smaller matrix side with
zero rows or columns to size max(source,target). This preserves psi,
the actual curve rank, the gate rank, and the padding rank exactly.
No generic compression to a b-by-b matrix is used in the exact statements.

The curve construction and rank formula are audited in
`../new_graded_families/primitive_symplectic_audit.md`.

## Exact scalar rank and actual gate

For generic independent coefficient vectors spanning U_s, the scalar
cokernel is degree a+1 of

    Lambda(V/U_s)/(projected omega).

The projected alternating form has maximal possible rank. Hence this
quotient has Hilbert series the positive truncation of
(1-z^2)(1+z)^(N-s), including when N-s is odd. In particular,

    rho=target-max(0,P(N-s,a+1)),
    gamma=rho+r.                                        (1)

For the gate equality, place the actual mark at u in the first row. The
marked-rank formula and Pascal's identity give

    dim ker(L_u:A_a->A_(a+1))
      =P(N,a)-P(N-1,a)=P(N-1,a-1)
      =rank(L_u:A_(a-1)->A_a).

Because u^2=0, this proves ker L_u=u A_(a-1) in the relevant degrees.
The first masked row sends this kernel into u A_a, so it vanishes in the
gate residual. The other s-1 rows, modulo u A_a, have cokernel the degree
a+1 part of A/(u,v_2,...,v_s). These s vectors span a generic subspace
of dimension s, just as for the scalar response. The residual rank is
target-r-Q_s, where Q_s=max(0,P(N-s,a+1)), and hence the gate rank is
2r+target-r-Q_s=rho+r. This retains the actual curve throughout.

## A rigorous primitive padding upper bound

Assume N>=5s. The exact ordinary exterior cokernel C of the padding map
has Hilbert series

    C(z)=kappa_s(z)(1+z)^(N-5s),                         (2)

by the actual cross-Casimir calculation in `row_casimir_exact.md`. This
equality holds in every prime characteristic greater than 3s+12.

Passing to the primitive quotient replaces C by C/omega C. Therefore

    dim(C/omega C)_(a+1) >= dim C_(a+1)-dim C_(a-1),

and gives

    tau <= min(10b,
       10 target-[z^(a+1)] kappa_s(z)(1-z^2)(1+z)^(N-5s)).          (3)

Equivalently, the upper bound is the ordinary exterior padding rank at
source degree a minus its exact rank at source degree a-2. The exactness
in the second term matters: subtracting an upper-rank bound would not
prove (3). The cross-Casimir proof resolves that issue.

## An exactness region for the padding bound

The root agent supplied a useful additional specialization. Write
W for the N-5s spectator space in (2), so C=C_0 tensor Lambda W. Specialize
omega to a maximal-rank alternating form supported entirely on W. If

    2a<=N-5s,                                          (4)

then multiplication by this form is injective on every summand of
C_(a-1): on the exterior spectator degree a-1-j it is below the middle
Lefschetz degree. This remains valid when dim W is odd, by splitting
off its one-dimensional radical.

Injectivity is open in omega. Its nonempty open locus intersects the
open locus of nondegenerate forms on all of V. GL(V) transitivity on
those nondegenerate forms then proves that, for the fixed symplectic form
defining A and generic padding coefficients, omega:C_(a-1)->C_(a+1) is
injective whenever (4) holds. Consequently (3) is an **equality** in this
region. No possible extra omega-kernel remains there.

## Finite screen under the matrix-size cap

`primitive_vector_scan.py` evaluated even N<=20000, every degree a with
target<=2^64, and the four row counts

    floor(target/P(N,a)) + {-1,0,1,2}.

It enforced N>=5s and max(source,target)<=2^64. There were 177232 candidate
checks and 46726 retained gate-deficit cases; 31794 of those are in the
exact padding region (4). The complete screen took
less than one second; only binomial coefficients and rational arithmetic
were used. This is a specified near-balanced screen, not an exhaustion
of every possible unbalanced row count.

The best retained ratio is

    684675818209724076/773550717230364425
      =0.885107857777...,
    N=566, a=8, s=62,
    source=15407949889565365374,
    target=b=15407149518161824500,
    r=245002579639456430,
    gamma=10272080881588893930,
    tau=115649418625881879750.

Here N-5s=256>=2a=16, so both displayed responses are exact and the
ratio is the exact leading local threshold of this tester. It does not
improve 1.24437. Among the 14932 screened cases outside (4), the best
retained upper-response certificate is only0.728228647, at
N=18574,a=4,s=3714. Their padding bounds may be loose; the family itself
is not excluded there. The next mathematical improvement would be to
determine the remaining Lefschetz maps on C, or find a stronger higher-q
primitive syzygy estimate.

The matrix dimensions obey the size cap separately from the characteristic
condition. Throughout this screen the spanning curve bound
(N+1)(sN-1) is below2^42, and the canonical characteristic bound3s+12 is
tiny by comparison. Both fit the user's field regime.

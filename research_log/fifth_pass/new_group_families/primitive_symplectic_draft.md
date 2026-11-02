# Primitive symplectic multiplication: candidate under investigation

2 November 2026. The marked-rank formula, full nc rank, and spanning curve
have passed the independent audit in
`../new_graded_families/primitive_symplectic_audit.md`. No adverse threshold
is certified in this setup note; `primitive_gate_deficit.md` gives a proved
small finite gate deficit. This family differs from the earlier full exterior and
GL rectangular modules because its coefficient action is on a quotient
by a fixed symplectic form.

Let V have dimension 2n with symplectic form omega, and let

    A=Lambda(V)/(omega),
    P(n,k)=dim A_k=binom(2n,k)-binom(2n,k-2), 0<=k<=n.

Set P(n,k)=0 outside 0<=k<=n. In characteristic zero, or sufficiently
large characteristic, A_k is the irreducible Sp_(2n) module of highest
weight omega_k. For q odd and a+q<=n, define

    T_(n,a,q): A_q -> Hom(A_a,A_(a+q)),  phi maps to multiplication.

The map is nonzero. Source and target are irreducible, so the invariant
matrix-space lemma gives

    psi(T)=min(P(n,a),P(n,a+q)).                          (1)

## Audited marked-rank formula

Take an isotropic q-volume phi=u_1 wedge ... wedge u_q. Its orbit spans
the irreducible coefficient space A_q. The exact rank is

    r(n,a,q)=binom(2n-q,a)-binom(2n-q,a-2).              (2)

Here is the combinatorial derivation. In a symplectic pair basis
(u_i,v_i), fix all singly occupied pairs. On the remaining k pairs,
multiplication by omega is the unsigned Boolean up operator on the
empty/doubly occupied states. Quotienting by omega retains the primitive
Boolean pieces of dimensions binom(k,j)-binom(k,j-1) at double degree j.

In the first q pairs, phi kills a source already containing u_i. If r of
these pairs contain v_i, those r become doubly occupied and the remaining
q-r empty pairs become singly occupied by u_i. Fix l singly occupied
pairs among the n-q outside pairs, and write k=n-q-l. A source has degree
a=r+l+2j. Its map factors through the primitive Boolean quotient on those
k outside pairs in double degree j: the q-r extra source double variables
are set to zero, then the r new target double variables are all multiplied
in. The first map is surjective. The second map is injective on
the primitive quotient when 2j+r<=k. This follows from the usual sl2
tensor-product primitive projection, proved in the independent audit.
The inequality is automatic from a+q<=n.

Thus the rank is

    sum_(r=0)^q binom(q,r) P(n-q,a-r),

which simplifies to (2), since a<=n-q means no truncated P term is
encountered. This derivation predicts, for q=1,n=3,a=2, rank9 between
two primitive spaces of dimension14, and for q=3,n=10,a=7, rank13260
between spaces of dimensions62016 and58786.

## An actual polynomial curve

The isotropic q-plane orbit spans A_q. The symplectic Cayley chart
g(Z)=(I-Z)(I+Z)^(-1), Z symplectic-skew-adjoint, is dense. Choose M=dim A_q
chart points giving a coefficient basis, interpolate the entries of Z(t),
and clear det(I+Z(t))^q. This gives a polynomial isotropic q-volume curve
with generic rank (2), coefficient span A_q, and degree at most
2nq(M-1). This is the symplectic analogue of the fully written construction
in `clifford_forms.md`; the rank computation is independent of curve
parameterization.

## New stacked variant

For s>=1, the row stack of independent coefficient forms is

    T_(n,a,q,s): A_q tensor (k^s)* -> Hom(A_a tensor k^s,A_(a+q)).

The acting group Sp_(2n) times GL_s has irreducible source and target,
so psi(T)=min(s P(n,a),P(n,a+q)). An actual curve consisting of a row
covector times the isotropic form retains marked rank (2), independent
of s, and can be made spanning by the interpolation construction using
sM points. Its degree is at most (2nq+1)(sM-1).

One small candidate is

    n=12, a=6, q=3, s=7,
    source=7*123970=867790, target=961400,
    psi=867790, marked rank=48279.

The first formal odd-Koszul syzygies have parameter dimension
binom(s+1,2) P(n,a-q)=28*2000=56000. Their next formal relation has
dimension binom(s+2,3) P(n,a-2q)=84. If the expected rank held, the
scalar kernel would exceed the marked rank, providing a gate deficit.
This is **a candidate, not a proof**: the syzygy image rank must be
established, and the K_(2;5) padding must then be bounded from above.
No dense matrix of order 10^6 has been constructed.

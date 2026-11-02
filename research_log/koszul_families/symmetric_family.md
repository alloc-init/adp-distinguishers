# Stacked symmetric powers: an alternative family, without a stronger obstruction

2 November 2026. This is a secondary research direction. It produces the
same limiting necessary ratio as the supplied stacked exterior family,
approximately 1.24437. It does **not** improve that obstruction. The response
estimate below is an upper bound, not an asserted exact generic rank. Small
active-degree ranks agree with equality, but a general equality proof is not
needed for the stated necessary ratio and is not claimed here.

All algebraic statements are in characteristic zero.

## Construction, noncommutative rank and actual curve gate

Fix s>=2 and d>=1, put m=(s-1)d+s, and let V have dimension m. Define

    T_(s,d)(x_1,...,x_s) : (Sym^d V)^s -> Sym^(d+1) V,
                         (f_i) -> sum_i x_i f_i.

It is square, of size

    B=binom(m+d,d+1)=s binom(m+d-1,d).

Its coefficient representation is V tensor (C^s)*. Source and target are
irreducible for U(m) times U(s), with U(s) acting trivially on the target.
The orthonormal coefficient matrices therefore satisfy both balance sums
with scalar identity right-hand sides; equal source and target dimensions
make those scalars equal. The same trace proof as in gl3_pieri_theorem.md
proves full noncommutative rank ψ=B.

For independent x_i, the scalar cokernel is the degree-(d+1) part of the
polynomial quotient by s independent linear forms. Thus

    Δ=B-ρ=binom(m-s+d,d+1).

There is an explicit spanning polynomial curve: let

    v(t)=(1,t,...,t^(m-1)),  x_i(t)=t^((i-1)m) v(t).

All sm coefficient positions have different exponents. The curve rank is

    r=binom(m+d-1,d)=B/s.

To compute the actual gate, send a generic marked point by GL(V) times GL_s
to x_1=v, x_2=...=x_s=0. Its kernel is the last s-1 copies of Sym^d V and
its cokernel is Sym^(d+1)(V/<v>). The mask residual is multiplication by
s-1 generic linear forms in this quotient, with cokernel dimension Δ.
Consequently its exact triangular response is

    G=2r+(B-r-Δ)=ρ+r.

For fixed s as d tends to infinity,

    Δ/B -> (1-1/s)^s,      G/B -> 1+1/s-(1-1/s)^s.          (3)

These are actual curve marks, not substituted maximum-rank marks.

## A representation-theoretic response upper bound

Suppose m>=5s. Five generic coefficient selections give 5s independent
vectors, so by GL(V) they can be chosen as 5s distinct coordinate variables.
Write V=V_active direct_sum V_spectator, with dimensions 5s and M=m-5s.
The K_{2;5} response is the degree-(d+1) part of the matrix

    R(-1) tensor Λ^2 E tensor C^s -> R tensor Λ^3 E,
    (f_i tensor w_i) -> sum_i x_i wedge w_i f_i,

where dim E=5 and R is the polynomial ring in the 5s active variables.
Let H_s(j) be

    H_s(j)=sum_(a>=b>=0, a+b=j)
             dim S_(a+1,b+1) C^5 * dim S_(a,b) C^s.          (4)

The degree-j cokernel has dimension **at least** H_s(j).

Here is a proof that needs no claim about nonzero Pieri composites. Use
Λ^3 E=det(E) tensor Λ^2 E* and
Λ^2 E=det(E) tensor Λ^3 E*, and cancel the common determinant factor.
For the column-label representation F=C^s, take polynomial coordinates as
E* tensor F; the source has one additional F factor. Cauchy and exterior Pieri
show that the target contains, with multiplicity one, each pair

    S_(a+1,b+1) E* tensor S_(a,b) F.

In the source, its C^s partition would have to come from (a,b) with one
removable box deleted. To obtain (a+1,b+1) from that partition would add
three boxes in just two rows, so it cannot be a vertical 3-strip. Therefore
this target irreducible does not occur in the source and survives in the
cokernel. Summing these inequivalent summands proves (4) as a lower bound.

Including spectator monomials gives the rigorous upper bound

    τ <= 10B - sum_(j=0)^(d+1) H_s(j)
                      binom(M+d-j,d+1-j).                  (5)

When M=0, the spectator factor is interpreted as 1 for j=d+1 and 0 otherwise.

## Exact generating function for the certified cokernel portion

Define H_s(z)=sum_j H_s(j) z^j. For s>=2,

    H_s(z)=N_s(z)/(1-z)^(2s+6),

where the coefficients of N_s, in increasing order, are

    10,
    20(s-3),
    (5/2)(s-3)(7s-20),
    (2/3)(s-3)(s-4)(11s-25),
    (1/12)(s-2)(s-3)(s-4)(19s-75),
    (1/6)(s-2)(s-3)^2(s-4)(s-5),
    (1/144)(s-2)(s-3)^2(s-4)^2(s-5).

This identity concerns the explicit sum (4), regardless of whether the
entire cokernel equals that sum. One derivation follows. Put h_k=dim Sym^k C^s
(with h_-1=0), D=z d/dz and F(q)=(q+2)(q+3)(q+4). Jacobi–Trudi gives

    dim S_(a,b) C^s=h_a h_b-h_(a+1) h_(b-1),
    dim S_(a+1,b+1) C^5
      =(a-b+1)(a+3)(a+4)(a+5)(b+2)(b+3)(b+4)/144.

The involution (a,b)->(b-1,a+1) changes the signs of both factors, and the
fixed diagonal contributes zero. Extend to a>=-1,b>=0, pair the two halves,
and then swap the two summation indices in the second Jacobi–Trudi term.
The resulting Wronskian identity is

    H_s(z)=[(DA)B-A(DB)]/(144z),
    A=z(D+3)(D+4)(D+5)(1-z)^(-s),
    B= (D+2)(D+3)(D+4)(1-z)^(-s).

Write A=zP/(1-z)^(s+3), B=Q/(1-z)^(s+3). The numerator is
[P Q+z(P'Q-P Q')]/144, which expands to N_s above. This also explains why
the denominator exponent is 2s+6.

## Limiting obstruction and result of the search

For fixed s, the normalized certified cokernel portion in (5) tends to

    D_s=(1-1/s)^(5s) H_s(1/s)
       =(1-1/s)^(3s-6) N_s(1/s).

The coefficientwise limit follows either from the rational generating
function or from the binomial ratios with a dominated geometric series.
Thus (3) and (5) yield the necessary lower bound

    c >= 4[(1-1/s)^s-1/s]/(4-D_s)                          (6)

for a uniform leading inequality 4G+cτ >=(4+6c)B, whenever the numerator
is positive. This is a one-sided necessary bound: a smaller actual τ could
strengthen it.

The sum of the highest-degree coefficients of N_s is

    10+20+35/2+22/3+19/12+1/6+1/144 =8149/144.

Taking s to infinity therefore gives

    D_s -> 8149/(144e^3),
    c >= (4/e)/(4-8149/(144e^3)) approximately 1.24437.

This is exactly the supplied exterior-stacking limiting constant. The
finite scan (s up to 100, d up to 100) produced weaker necessary bounds,
not an improvement. There is no proof here that the true symmetric-family
response could never yield a larger obstruction. What is settled is the
explicit bound (5), its limit, and its failure to improve the known ratio.

## Computational audit and files

No new packages were required. The first sparse finite-field check took
less than 0.001 second, so the audit was extended only to inexpensive sizes.
`symmetric_verify.py` constructs the canonical integer graded maps and
checks their ranks modulo 65521 and 65519. It verifies equality with (4)
for (s,j)=(1,1),(1,2),(1,3),(2,1),(2,2),(3,1),(3,2),(3,3),(3,4),(4,3),(5,3).
The largest is 30,600 by 20,400 and its sparse elimination took about
0.06 seconds per prime. Both primes agree in every case. In these finite
cases, the modular lower bound on rank equals the characteristic-zero
upper bound (4), so the characteristic-zero ranks are certified exactly.

`symmetric_scan.py` computes dimensions and the exact rational expression
for D_s, with decimals only at display time. `hilbert_numerator.py` retains
the interpolation used to discover the numerator; its output by itself is
not the proof of the generating identity. `symmetric_finite_scan.py` uses
integer arithmetic in (5). Results are in the neighboring JSON files.

This direction uses only standard Cauchy, Pieri and Jacobi–Trudi formulas.
The retrieved Wu paper provides the relevant representation-theoretic
background and is saved in literature. An attempted download of Akin,
Buchsbaum and Weyman's 1982 Schur-complexes paper returned HTTP 404; it was
not used as a premise and no missing PDF is presented as retrieved.

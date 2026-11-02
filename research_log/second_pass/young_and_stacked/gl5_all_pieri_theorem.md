# No K_{2;5} deficit for any GL_5 single-cell Pieri space

2 November 2026. Characteristic zero. This is a finite exact polynomial
certificate covering all partitions, not an inference from a bounded scan.

Let V be five-dimensional, let lambda be any partition with at most five
parts, and let nu be obtained by adding one legal cell. For the nonzero
Pieri matrix space

    T: V -> Hom(S_lambda V, S_nu V),

write m=dim S_lambda V, n=dim S_nu V, b=psi(T), and
`tau=rho(K_{2;5} tensor T)`. Then

    b=min(m,n),                   tau >= 6b.

If the added cell is in row two, three, or four, the proof gives the
stronger uniform bound

    tau >= 6b+5.                                             (1)

The additive constant five is a convenient certified bound; optimality is
not asserted. Determinant twists, transposes, repetitions, and finite direct
sums retain the nondeficit conclusion. Shared coefficient parameters in a
direct sum are allowed when each block still has its full Pieri coefficient
space: generic ranks add on the simultaneous intersection of finitely many
nonempty open conditions.

## Representation input and the end rows

The irreducible source and target admit invariant Hermitian metrics.
The two sums of coefficient-square matrices are scalar identities with
scalar ratio n/m. The trace inequality for a shrunk subspace gives full
possible nc rank b=min(m,n), just as in the GL_3 and plateau notes.

Wu's Theorem 1 identifies the paired image as the direct sum of the modules
S_pi V where pi is obtained from nu by adding a vertical two-strip avoiding
the row of the original added cell. Its transpose convention is harmless:
K_{2;5} is equivalent to its transpose by exterior duality.

For the first row, every nonzero coefficient matrix is injective by the
marked branching rule, so scalar rank is m=b. The last row is the dual
surjective case. Specializing all five paired matrices to multiples of one
maximum-rank matrix gives tau>=6b. It therefore suffices to handle the three
inner rows.

## Exact polynomial reduction

Remove lambda's final part by a determinant twist, and let

    g_i=lambda_i-lambda_(i+1),       1<=i<=4.

If the added cell lies in row j, legality means g_(j-1)>=1. Write

    g_i=x_i+1_{i=j-1},             x_i>=0.

For each of the 24 permutations sigma of four coordinates, consider the
closed chamber

    x_(sigma(1))<=x_(sigma(2))<=x_(sigma(3))<=x_(sigma(4)).

Parameterize it without inequalities by

    x_(sigma(k))=y_0+...+y_(k-1),  y_i>=0.

These chambers cover all legal partitions, including ties. Weyl's dimension
formula has constant denominator

    product_(1<=i<j<=5)(j-i)=288.

Consequently

    f(y)=288(tau-6m),             g(y)=288(tau-6n)

are explicit integer polynomials of degree at most ten. To obtain tau, sum
the dimension products for all six pairs of rows different from j. If a
pair does not give a partition, one adjacent difference is exactly minus
one; its Weyl numerator has a zero factor. Thus the uniform six-term
polynomial is valid also at gap boundaries, without a hidden case split.

The code multiplies the ten linear Weyl factors exactly in a dictionary of
integer monomials. There is no floating-point computation, interpolation,
truncation, or numerical rank estimate in this reduction.

## The 72 positive-polynomial certificates

For each of three rows and 24 chambers, one of these five expressions has
nonnegative coefficients after the indicated subtraction:

| Name | Expression h | Weight sum w |
| --- | --- | --- |
| source | f | 1 |
| target | g | 1 |
| equal | f+g | 2 |
| source_weighted | (1+y_1)f+y_1 g | 1+2y_1 |
| target_weighted | y_1 f+(1+y_1)g | 1+2y_1 |

Specifically, the exact check is

    every coefficient of h-5*288*w is nonnegative.          (2)

The five choices cover respectively 19,19,30,2,2 chambers. Their weights
are nonnegative and their sum w is strictly positive for every y>=0.
Writing h=a f+b g, equation (2) proves

    tau >= 6(am+bn)/(a+b)+5 >= 6min(m,n)+5.

This is (1). It proves the result for every point in every chamber,
regardless of the size of the partition.

The complete list of chambers, selected expressions, degrees, numbers of
monomials, least nonzero coefficients, and polynomial SHA-256 hashes is in
`gl5_all_pieri_certificate.json`. The reconstruction script is
`gl5_all_pieri_certificate.py`, using `gl5_positive_probe.py` for integer
polynomial arithmetic. Code hashes for all three dependencies are included.
Run from the repository root:

    python research_log/second_pass/young_and_stacked/gl5_all_pieri_certificate.py

The entire certificate takes approximately 1.2 seconds. As a separate
implementation check, 288 evaluations compare the polynomials against the
original exact dimension-product routine. Those checks validate the code
paths; the proof for unbounded partitions is coefficientwise positivity,
not the finite evaluations. Each displayed polynomial can be reconstructed
from its ten-factor formula and selected weights.

## Consequences and limits

The earlier finite width-30 scan is now superseded by a universal theorem
for this class. Together with the four-coefficient theorem, all single-cell
Pieri spaces in ambient dimension at most five have no K_{2;5} deficit.

Every nonzero coefficient matrix in a fixed Pieri space has constant scalar
rank rho. Thus an actual spanning curve has rank rho and gate response
`gamma=2rho`. The usual `psi<=2rho` inequality implies `gamma>=b`, so the
joint leading inequality holds for every c>=0 in this class. For an inner
cell, c>0 supplies at least 5c additive padding margin per tester block.
The extra finite determinant coordinate must still be subtracted from the
aggregate margin, as in the main summary.

This does not prove the five-coefficient inequality for arbitrary spaces.
It also does not prove a global quadratic envelope over all GL_5 partitions.
The plateau family remains the explicit comparison approaching 128/9.
For ambient dimension greater than five the fixed tester sees five active
coefficient directions, so the full-dimensional Wu image formula is no
longer the formula used here.

The representation-theoretic input is in characteristic zero. Each fixed
integral model transfers outside finitely many exceptional primes, but no
uniform exceptional-prime bound for unbounded partitions is claimed.

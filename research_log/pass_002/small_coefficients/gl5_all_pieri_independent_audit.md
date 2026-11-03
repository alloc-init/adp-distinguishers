# Independent audit of the all-GL5 Pieri positivity certificate

2 November 2026. No flaw found. This reviews both the representation
formula and the exact polynomial proof, including the additive $+5$
for inner-cell pairs.

For a legal one-cell addition $\nu=\lambda+e_j$, Wu's Theorem 1 gives
the $K_{2;5}$ image by adding a vertical two-strip to $\nu$ without
adding to row $j$. The theorem is stated in the transpose orientation;
in dimension five the middle exterior pairing is self-transpose up to
constant exterior-duality basis changes. Thus the rank used in the
certificate is the intended tester response.

The code sums the Weyl dimension polynomial over all six pairs of rows
other than $j$. This remains correct on boundaries where a candidate
tuple is not a partition: the only possible violation is an adjacent
difference of $-1$, and the corresponding Weyl numerator factor is zero.
No negative or spurious dimension is counted.

The GL5 Weyl denominator is
$\prod_{i<j}(j-i)=288$. The code expands the numerator exactly as a
product of ten integral affine linear forms. All additions,
multiplications, cancellations, and sign checks use Python integers.
There is no interpolation, degree truncation, floating-point computation,
or numerical rank sampling in the proof.

After removing the determinant twist, the four partition gaps are
nonnegative. A legal addition in inner row $j$ requires the gap just above
it to be at least one. Subtracting that mandatory one leaves four
nonnegative shifted gaps. Their 24 weak orderings cover the entire
nonnegative domain, including ties. In each ordering, the four new
variables are the smallest shifted gap and successive nonnegative
differences. This is exactly the substitution implemented by the code.

Writing
$f=288(\tau-6m)$ and $g=288(\tau-6n)$, the retained certificate selects
one of five combinations:
$f$, $g$, $f+g$, $(1+y)f+yg$, or $yf+(1+y)g$.
Here $y$ is the second chamber-difference coordinate in the current
zero-indexed implementation. Its value is always nonnegative.
The weights are nonnegative and their sum is strictly positive.

For each of the 72 chambers, the code subtracts $5\cdot288$ times that
weight sum and obtains a polynomial with all coefficients nonnegative.
Consequently

\[
\tau\ge6\frac{am+bn}{a+b}+5
\ge6\min(m,n)+5.
\]

This proves the assertion for every integral partition in the chamber,
not just the four arithmetic evaluation points used as cross-checks.
Outer-row additions have full scalar rank on one side and are treated
separately by the one-direction specialization; the additive $+5$ is
only asserted for the inner rows.

As an independent reproducibility check, this audit reconstructed all
72 retained positive residual polynomials using the recorded weight
choices, verified their coefficient signs, and matched every polynomial
hash. It also verified all three recorded source-code hashes. This
reconstruction took less than one second and did not repeat any large
matrix calculation.

The source and target Schur modules are irreducible, so the invariant
Hermitian-metric argument gives nc rank $\min(m,n)$, including
rectangular pairs. Combined with the exact image formula and positive
polynomial certificate, the claimed no-deficit theorem is valid for
the entire characteristic-zero GL5 one-cell Pieri class.

This audit does not promote the representation calculation to a uniform
positive-characteristic statement. No such assertion is needed for the
characteristic-zero theorem.

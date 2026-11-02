# Independent audit of the all-size stacked (3,2) to (3,3) family

2 November 2026. Reviewed the full note, construction code, decomposition
code, certificate metadata, and exact formulas in the parallel
young_and_stacked investigation. No mathematical flaw was found in the
all-size inference. This audit does not rerun the 48-second certificate.

## Formula checks

The hook-content formula gives

\[
\dim S_{(3,3)}F^n
=n^2(n+1)^2(n+2)(n-1)/144.
\]

At $n=6s-1$ this equals the displayed square size $B$, and the source
dimension ratio $(n+1)/6=s$ agrees. The compact-group balance argument
proves full nc rank in characteristic zero: the source is irreducible
for $U(n)\times U(s)$, the target for $U(n)$, and equal total dimensions
make the two scalar coefficient-square sums equal.

The unique removable corner of the target partition justifies the
quotient-image formula for the span of the vector parameters. Applying
it to an $s$-dimensional span gives the scalar rank. At a marked
one-dimensional span, the first source copy has zero Flanders residual;
the other $s-1$ projected vectors give the stated quotient image.
Thus the formula $G=\rho+r$ uses the actual curve mark correctly.

The two displayed positivity polynomial identities were independently
checked with exact rational arithmetic at seven distinct values. All
terms have degree at most six, so this proves those identities, not
merely positivity on a finite sample. Their leading coefficients also
give the claimed limits

\[
(B-G)/B\longrightarrow15625/46656,\qquad
\tau/B-6\longrightarrow39197/23328.
\]

## Why the finite map certificate proves the infinite-family statement

The map after the five-direction specialization is a natural polynomial
map in $W,H$, with $E$ fixed of dimension five. In characteristic zero,
Schur--Weyl decomposition separates the fixed natural multiplicity maps
from the factors $S_\pi E^*\otimes S_\alpha W\otimes S_\beta H$.
The matrices of those natural multiplicity maps do not depend on
$\dim W,\dim H$. Reducing the dimensions may kill a Schur factor with
too many rows, but does not change a surviving multiplicity map.

For any tested highest-weight label, the torus-weight rank upper bound
is a sum of nonnegative terms, one for each contributing multiplicity
map. The tested label itself contributes its entire allowed
multiplicity, since its highest weight has weight multiplicity one.
Saturation of the sum forces saturation of that map in particular.
Therefore the 223 successful blocks certify every common multiplicity
map, even though they are evaluated at different minimal $W,H$ sizes.
This is a valid dimension-independent inference.

The standard-monomial source and target bases, incidence-to-Pluecker
relation, and the implemented straightening signs agree with the stated
Pieri map. The external $W$ factor is covariant, as required: it is
inserted as $e_i^*\otimes w$ in the target Schur functor. The exterior
contraction and insertion preserve the tested torus weights.

The JSON has 223 rows and every recorded rank equals its representation
upper bound. All three recorded source-code SHA-256 hashes match the
current reconstruction files. Since an integer matrix's rank modulo
65521 is a lower bound on its characteristic-zero rank, saturation of
the characteristic-zero upper bound is enough. No characteristic-positive
semisimplicity assumption is being used to justify that inference.

## Scope and one documentation correction

The conclusion is a characteristic-zero theorem for every positive
integer $s$. It does not establish the same ranks at all other primes;
the note correctly retains this limitation.

The JSON retains block labels, shapes, ranks, upper bounds, timings, and
code hashes. It does not store every matrix entry. The integer matrices
are reconstructed by the retained, hash-identified code. The originating
agent was notified to correct the sentence claiming that the matrices
themselves were stored in the JSON.

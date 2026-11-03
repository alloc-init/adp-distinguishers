# Symmetric-source Hankel compressions with an actual gate deficit

2 November 2026. New structured candidate construction. The curve,
scalar-rank, and gate formulas below are proved. Full nc rank is
certified at the tested parameters by retained size-two blowups.
The later full_nc_recoupling.md supplies a characteristic-zero proof
for the infinite family, prepared for independent audit.

For an integer $a\ge2$, put $m=2a-1$ and $N=am=\binom{m+1}{2}$.
Let $H(z)$ be the $a\times m$ Hankel matrix $H_{ij}=z_{i+j}$,
indexed from zero. Define a square $N\times N$ matrix space

\[
\mathcal T_a(z):\operatorname{Sym}^2F^m
\longrightarrow F^a\otimes F^m,\qquad A\longmapsto H(z)A,
\]

where symmetric matrices model the source. This is a constant source
compression of $H_{a,m}\otimes I_m$.
Its coefficient dimension is $a+m-1=3a-2$.

## Exact scalar rank and actual gate

On the spanning curve $z_i=t^i$, $H(t)$ has rank one. Restricting a
symmetric matrix to one row covector is surjective onto $F^m$, so

\[
r=m.
\]

For generic $z$, $H(z)$ has rank $a$. Its kernel has dimension
$m-a=a-1$. The kernel on symmetric matrices is precisely the symmetric
square of that kernel, and therefore

\[
\rho=N-\binom a2.
\tag{1}
\]

At the mark $t=0$, the image is the first output row $F^m$ and the
source kernel is $\operatorname{Sym}^2F^{m-1}$, supported on the last
$m-1$ coordinates. Its passive mask is multiplication by the
$(a-1)\times(m-1)$ Hankel submatrix with rows and columns numbered
at least one. This submatrix has generic rank $a-1$ and kernel
dimension $a-1$. Consequently

\[
s=\binom m2-\binom a2=\frac{(a-1)(3a-2)}2,
\qquad
\boxed{\gamma=2m+s=\frac{3a^2+3a-2}{2}.}
\tag{2}
\]

The zero mark is representative of the actual generic gate here.
Indeed, translation of the polynomial parameter acts by invertible
triangular changes on the two monomial-vector factors of the Hankel
curve. The induced congruence action preserves the symmetric source
compression. Thus all finite curve marks give equivalent passive
spaces after constant source and target changes.

If $\psi=N$, then

\[
N-\gamma=\frac{a^2-5a+2}{2}>0
\quad\text{for every }a\ge5,
\qquad
\gamma/N\longrightarrow3/4.
\]

This is an actual curve-gate deficit, unlike a scalar rank deficit
in a constant-rank equivariant space.

## Calibrated modular certificates

The script probe.py uses the existing isolated NumPy environment in
research_log/pass_001/audit_extensions/.venv and the modular rank implementation
from verify_chain.py. The first $a=2,3$ cases, including padding
matrices of sizes $60,150$, took less than $0.04$ seconds in total.
On that calibration, $a=4,5,6$ took approximately $1.3$ seconds.
The adverse cases were repeated with a second prime and independent
substitutions, taking less than one second.

| $a$ | $N$ | $r$ | $\rho$ | $\gamma$ | size-two blowup rank | sampled $\tau$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 3 | 5 | 8 | 12 | 45 |
| 3 | 15 | 5 | 12 | 17 | 30 | 120 |
| 4 | 28 | 7 | 22 | 29 | 56 | 230 |
| 5 | 45 | 9 | 35 | 44 | 90 | 375 |
| 6 | 66 | 11 | 51 | 62 | 132 | 555 |

All coefficient substitutions are retained in calibration.json,
first_adverse.json, and second_prime.json. The first runs use prime
65521; the repeated adverse cases use prime 65519. An invertible
blowup certifies full nc rank in that field and over characteristic
zero for the integral coefficient model. It does not establish full
nc rank at every prime or every value of $a$.

The padding samples are lower bounds, not upper-bound certificates.
They already rule out strong required padding ratios at these
parameters. Using the exact gate and full nc rank, they certify
that $c=4(N-\gamma)/(\tau_{\rm sample}-6N)$ suffices:
$c=4/105$ at $a=5$, and $c=16/159$ at $a=6$.
Both are far below the current comparison target $1.24437$.

The values fit the unproved expression
$\tau=5a(7a-5)/2$, which would give limiting threshold $4/11$.
This pattern is a search observation only.

## Higher symmetric powers

The same construction has a systematic extension. For $q\ge2$, put
$m=qa-q+1$, and use contraction

\[
\operatorname{Sym}^qF^m\longrightarrow
F^a\otimes\operatorname{Sym}^{q-1}F^m
\]

by the rows of $H_{a,m}(z)$. The source and target dimensions coincide:

\[
N=\binom{qa}{q},\qquad
r=\binom{qa-1}{q-1}=N/a.
\]

In characteristic zero, or characteristic greater than $q$, the same
kernel argument gives

\[
\rho=N-\binom{(q-1)a}{q},\qquad
\gamma=N+r-\binom{(q-1)a}{q}.
\]

The characteristic restriction avoids inseparable derivative effects
in the symmetric-power contraction model. No full-nc-rank or padding
claim is presently made for this extension.

For fixed $q$ and large $a$, the conditional gate ratio tends to
$1-((q-1)/q)^q$, approaching $1-e^{-1}$ as $q$ grows.
Whether the padding response also improves enough is unresolved.

## Representation-module projection search

The script sl2_projection_probe.py decomposes the source and target
into their multiplicity-free $SL_2$ modules using highest-weight kernels
and lowering chains. It verifies both Lie-algebra equivariance
identities before projecting. It then tests every pair of nonempty
sums of irreducible source and target components.

At $a=3,4,5,6$, it examined $49,225,961,3969$ pairs, respectively.
Only projections with a sampled gate below a certified nc-rank lower
bound were retained, and padding was tested only on those candidates.
There were no such candidates at $a=3,4$, four at $a=5$, and seven
at $a=6$. No projection improved the unprojected padding threshold;
the largest observed sufficient ratio at $a=6$ was $16/159$.
The complete scan took approximately twelve seconds, after the
$a=3$ calibration took about $0.02$ seconds.

These are calibrated modular screening results, not a universal
exclusion theorem for representation projections. Lower rank
witnesses for both the gate and padding suffice to rule out a stronger
required ratio at the tested parameters. Data and substitutions are
saved in sl2_a4.json, sl2_a5.json, sl2_a6.json, and the calibration file.

# Cubic osculating wedge maps have no common kernel in the smaller-source range

2 November 2026. Proved over fields of characteristic different from
two and three. This is a common-kernel result, not a proof of full
nc rank.

Let $V=F^n$, $v(t)=(1,t,\ldots,t^{n-1})$, and

\[
\phi(t)=v(t)\wedge v^{[1]}(t)\wedge v^{[2]}(t).
\]

For every $k$ with $2k\le n-3$, the coefficient space of
$\phi(t)\wedge-:\Lambda^kV\to\Lambda^{k+3}V$ has zero common
kernel. By exterior duality, in the opposite dimension range it
has zero common cokernel.

## Proof

Suppose $\eta\in\Lambda^kV$ lies in the common kernel. Put $N=n-k$.
As in common_kernel_obstruction.md, its dual alternating polynomial
has a unique factorization

\[
\Psi(x_1,\ldots,x_N)=\Delta_N(x_1,\ldots,x_N)S(x_1,\ldots,x_N),
\]

where $S$ is symmetric and has degree at most $k$ in each variable.
The cubic osculating contraction is the lowest confluent coefficient
at $x_1=x_2=x_3=t$. Its vanishing implies

\[
S(t,t,t,x_4,\ldots,x_N)=0.
\tag{1}
\]

Indeed the other factors in that confluent coefficient are
$\Delta_{N-3}(x_4,\ldots,x_N)$ and
$\prod_{i=4}^N(x_i-t)^3$, which are nonzero polynomials.

Now specialize only the first pair, setting
$F(t,x_3,\ldots,x_N)=S(t,t,x_3,\ldots,x_N)$.
For each $i\ge3$, (1) gives a root at $x_i=t$.
Differentiating the identity with all three coincident coordinates
moving together gives
$\partial_1S+\partial_2S+\partial_iS=0$ on that diagonal.
Symmetry makes those three partial derivatives equal, so
$\partial_iS=0$ there because characteristic is not three.
Thus

\[
\prod_{i=3}^N(t-x_i)^2\ \mid\ F(t,x_3,\ldots,x_N).
\tag{2}
\]

But $\deg_tF\le2k$, whereas the divisor in (2) has $t$-degree
$2(N-2)$. The hypothesis $2k\le n-3$ is equivalent to
$k\le N-3$, making the latter degree strictly larger.
Therefore $F=0$.

By symmetry, $S$ vanishes on every pairwise diagonal.
For each pair, divide out one factor $x_i-x_j$.
The quotient is antisymmetric under exchanging that pair, so its
restriction to the diagonal vanishes in characteristic different
from two. Hence $(x_i-x_j)^2$ divides $S$.
All these distinct linear factors are relatively prime, so
$\Delta_N^2$ divides $S$.
This is impossible for a nonzero $S$, because its individual-variable
degree would be at least $2(N-1)>k$.
Thus $S=0$, $\Psi=0$, and $\eta=0$.

## What remains

This removes a fixed common kernel or cokernel as a possible
obstruction for all cubic product-neighbor stages in the appropriate
dimension orientation.
An nc-rank defect could still come from a higher-dimensional shrunk
subspace. Neither this proof nor the small blowup witnesses below
exclude that possibility universally.

For the balanced central maps $n=2a+3$, retained size-two modular
blowups are invertible at $n=9,11,13$, of respective sizes
$168,660,2574$. Their curve degrees are only $18,24,30$.
The largest check took approximately 138 seconds in total after
the smaller checks took about $0.05$ and $1.14$ seconds.
No larger central rank calculation was run.

# A concrete degree-three passive space with a scalar/nc gap

2 November 2026. This validates the proposed passive model for the
degree-five investigation; the space itself has a favorable actual gate.

Let

\[
H(z)=\begin{pmatrix}z_0&z_1&z_2\\z_1&z_2&z_3\end{pmatrix}.
\]

Identify $\operatorname{Sym}^2F^3$ with symmetric $3\times3$ matrices,
using diagonal matrix units and $E_{ij}+E_{ji}$ for $i<j$. Define

\[
E(z):\operatorname{Sym}^2F^3\longrightarrow
\operatorname{Mat}_{2\times3}(F),\qquad A\longmapsto H(z)A.
\]

This is a square $6\times6$ matrix space with four independent
coefficient directions. Independence follows because $E(z)=0$ implies
$H(z)=E(z)(I_3)=0$.

## Exact ranks

Generically $H(z)$ has rank two and kernel $Fv$. If $H(z)A=0$ and
$A$ is symmetric, every column of $A$ lies in $Fv$. Symmetry then forces
$A$ to be a scalar multiple of $vv^{\mathsf T}$. Therefore

\[
\rho(E)=5.
\]

On the spanning polynomial curve $z_i=t^i$,

\[
H(t)=(1,t)^{\mathsf T}(1,t,t^2).
\]

The map from symmetric matrices to the row $v(t)^{\mathsf T}A$ is
surjective onto $F^3$, so the actual curve rank is three.

The four $2\times2$ coefficient substitutions

\[
Z_0=I_2,\quad
Z_1=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
Z_2=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\quad
Z_3=\begin{pmatrix}0&1\\-1&0\end{pmatrix}
\]

give a $12\times12$ blowup of determinant $-64$. The exact
fraction-free computation is retained in symmetric_hankel_certificate.py
and its JSON output. Consequently

\[
\boxed{\psi(E)=6,\quad \rho(E)=5,\quad r(E(t))=3}
\]

in characteristic zero and every odd characteristic. No inference about
characteristic two is made from this blowup witness.

The actual gate response is exactly eight. At a generic rank-one Hankel
mark, its source kernel is $\operatorname{Sym}^2(v^\perp)$, of dimension
three. A passive coefficient mask is contraction by a row covector
on this symmetric square, with image in the two-dimensional $v^\perp$.
Its generic rank is two. Thus $\gamma=2\cdot3+2=8$.
At $t=0$ this is directly the map

\[
\begin{pmatrix}a&b\\b&c\end{pmatrix}
\longmapsto(z_2a+z_3b,\ z_2b+z_3c),
\]

and the same argument holds at every generic mark.

Two direct copies have nc rank twelve, scalar rank ten, and actual
curve rank six. They provide a small passive space whose nc/scalar gap
is two, as needed by one possible degree-five gate-deficit construction.
No completion to a full-nc-rank degree-five tester with a gate deficit
has been constructed.

For a graph completion with constant active block,
$P(t)=\begin{pmatrix}I&B(t)\\C(t)&C(t)B(t)\end{pmatrix}$,
one must retain the actual generic mark. At a mark $t$, the mask from
the curve point $s$ induces
$(C(s)-C(t))(B(s)-B(t))$ on the passive quotient. Its rank at $t=0$
need not equal its generic rank. Also a degree split $2+3$ for $B,C$
gives divided-flank degrees one and two, a stronger asymmetric
constraint than the general degree-five argument. These prevent
treating an arbitrary padded passive space as an automatically valid
full-rank completion.

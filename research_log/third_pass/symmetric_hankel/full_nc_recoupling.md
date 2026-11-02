# Full nc rank of the symmetric Hankel family

2 November 2026. Complete argument prepared for independent audit;
the recoupling identification is the main representation-theoretic input.

Put $u=a-1$. Restrict the family in family.md to $SL_2$.
Writing $L_d=\operatorname{Sym}^dF^2$, its coefficient, source, and
target modules are

\[
C=L_{3u},\qquad
U=\operatorname{Sym}^2 L_{2u}
=\bigoplus_{h=0}^{u}L_{4h},\qquad
Z=L_u\otimes L_{2u}
=\bigoplus_{k=0}^{u}L_{3u-2k}.
\]

Self-duality removes the dual conventions in the symmetric-matrix
model. These decompositions and the following argument hold in
characteristic zero.

The coefficient map is obtained by coupling
$C\otimes L_{2u}\to L_u$ and leaving the second $L_{2u}$ factor
unchanged. In spin notation, its component
$C\otimes L_{4h}\to L_{3u-2k}$ is nonzero precisely when the
recoupling coefficient

\[
\left\{\begin{matrix}
3u/2&u&u/2\\
u&3u/2-k&2h
\end{matrix}\right\}
\]

is nonzero. This is the usual change between coupling
$(C\otimes L_{2u})\otimes L_{2u}$ and
$C\otimes(L_{2u}\otimes L_{2u})$, with the intermediate
first coupling fixed to $L_u$.

The triangle constraints are equivalent to $0\le k\le u$,
$0\le h\le u$, and $k\le2h$. The Racah finite-sum formula
[NIST DLMF 34.4.2](https://dlmf.nist.gov/34.4.E2)
then has lower summation bound

\[
\max\{3u,\;3u-k+2h,\;2u+2h,\;3u-k\}
=3u-k+2h
\]

and upper bound

\[
\min\{5u-k,\;3u-k+2h,\;3u+2h\}
=3u-k+2h.
\]

It has exactly one nonzero term. Thus the component graph is

\[
L_{4h}\ \longrightarrow\ L_{3u-2k}
\quad\Longleftrightarrow\quad k\le2h.
\tag{1}
\]

To prove full nc rank, suppose a shrunk source subspace existed.
The unique largest maximizer of
$\dim A-\dim\mathcal T(A)$ is $SL_2$ invariant.
Since the source decomposition is multiplicity free, it is a sum
of the source components above. If $h$ is the largest selected index,
its dimension is at most

\[
\sum_{i=0}^{h}(4i+1)=(h+1)(2h+1).
\]

By (1), its image contains all target components
$0\le k\le K=\min(2h,u)$, of total dimension

\[
(K+1)(3u+1-K).
\]

If $K=u$, this is the entire target, of dimension
$N=(u+1)(2u+1)$, at least the source-subspace dimension.
If $K=2h$, it is at least $(2h+1)(h+1)$ because $h\le u$.
Both cases contradict shrinking. Therefore

\[
\boxed{\psi(\mathcal T_a)=a(2a-1)\qquad(a\ge2)}
\]

in characteristic zero.
Combined with the exact gate formula, this gives an infinite
structured family with $\gamma<\psi$ for $a\ge5$.

A conservative positive-characteristic extension should hold for
$\ell>7u$: every tensor representation used in recoupling has
polynomial degree at most $7u$, and every factorial in the single
Racah summand has argument at most $5u+1$. This field extension is
recorded for audit, rather than promoted to the proved scope here.

The modular decomposition script also checked (1) for $a=2,\ldots,7$
at prime 65521. That finite check supports the indexing but is not the
proof of (1).

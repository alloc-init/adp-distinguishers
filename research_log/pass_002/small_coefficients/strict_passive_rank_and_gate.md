# Strict passive nc-rank inequality and a strict degree-four gate margin

2 November 2026. Proved, independently audited by the parent and the
quantitative-interface investigation. All statements below hold in
every characteristic, using algebraic generic ranks.

For a square coefficient space of full nc rank $b>0$ and an actual
spanning polynomial curve of rank $r$, let $\mathcal D_t$ be the
coefficient-mask space from the kernel to the cokernel at a generic
curve mark. Write $\delta=\psi(\mathcal D_t)$ over the generic
parameter field. Then

\[
\boxed{b<2r+\delta.}
\tag{1}
\]

The ordinary restriction inequality only gives $b\le2r+\delta$.
The strict improvement uses the spanning actual curve.

## 1. A spanning curve for a full scalar blowup

Choose a finite blowup size $q$ for which
$\mathcal T\otimes\operatorname{Mat}_q$ contains an invertible
$bq\times bq$ scalar matrix. Let $E_1,\ldots,E_{q^2}$ be the matrix
units and set

\[
R(z)=I_q+\sum_{j=1}^{q^2}z^j E_j.
\]

This polynomial curve spans all of $\operatorname{Mat}_q$, and is
generically invertible because $R(0)=I_q$. If $L>\deg P$, then

\[
Q(t)=P(t)\otimes R(t^L)
\]

has coefficient span exactly
$\mathcal T\otimes\operatorname{Mat}_q$. Indeed, the exponent intervals
$Lj+\{0,\ldots,\deg P\}$ are disjoint. Its actual curve rank is $rq$.

At a generic mark, invertibility of $R(t^L)$ gives

\[
\ker Q(t)=\ker P(t)\otimes F^q,\qquad
\operatorname{im}Q(t)=\operatorname{im}P(t)\otimes F^q.
\]

The passive mask space for the full blowup is therefore equivalent to
$\mathcal D_t\otimes\operatorname{Mat}_q$. Its scalar rank is at most
$q\delta$, whether or not this $q$ attains the nc rank of $\mathcal D_t$.
Consequently the actual gate response of $Q$ is at most
$q(2r+\delta)$.

On the other hand, the blown-up coefficient space has full scalar rank
$bq$ and $Q$ spans it. The determinant-translation theorem in
research_log/pass_001/curve_degree/scalar_full_gate_any_characteristic.md gives
its actual gate response at least $bq+1$. Thus

\[
q(2r+\delta)\ge bq+1,
\]

which proves (1). The degree of $Q$ may be large; the scalar-full
determinant-translation theorem has no degree or characteristic bound.

## 2. Equality in the degree-four gate theorem is impossible

Suppose a nonzero degree-at-most-four curve had $\gamma=b$. Use the
generic marked coordinates and notation from degree_four_gate_theorem.md:

\[
D(t)=t^2\overline D(t),\quad\deg\overline D\le2,\quad
v=\operatorname{rank}D(t),\quad s=\rho(\mathcal D).
\]

The chain of bounds in that proof forces equality throughout:

\[
b=2r+v,\qquad s=v,\qquad a+c=4v.
\tag{2}
\]

If $v=0$, then $\delta=0$, already contradicting (1). Assume $v>0$.
Take a degree-controlled rank factorization

\[
\overline D(t)=\sum_{j=1}^v u_j(t)v_j(t),\qquad
\alpha_j+\beta_j\le2.
\]

The conciseness proof gives

\[
a\le\sum_j(\alpha_j+1),\qquad
c\le\sum_j(\beta_j+1),\qquad
a+c\le4v.
\]

Equality $a+c=4v$ forces every $\alpha_j+\beta_j=2$ and forces
both coefficient-vector lists to be linearly independent globally.
After constant source and target changes, the entire coefficient
space of $\overline D$ is therefore exactly the direct sum of
rectangular Hankel atoms of shapes

\[
1\times3,\qquad2\times2,\qquad3\times1,
\]

with their common three coefficient variables. Each atom has actual
curve rank one. Its scalar coefficient rank is one, two, or one,
respectively, and these ranks are simultaneously attained generically.
Since $s=v$, no $2\times2$ atom can occur.

Every remaining atom has nc rank one. Direct-sum additivity, valid
also with the shared coefficient variables, therefore gives
$\delta=v$. Together with $b=2r+v$, this contradicts (1).

Hence the degree-four theorem has the strict form

\[
\boxed{\deg P\le4,\quad\psi(\mathcal T)=b>0
\quad\Longrightarrow\quad\gamma\ge b+1.}
\tag{3}
\]

For rectangular spaces, apply the result to a square full-nc-rank
coordinate submatrix. Its degree does not increase and its gate
response cannot exceed that of the original curve.

## 3. Five coefficient directions and the finite margin

Retaining the gate upper bound in the affine replacement gives, in
characteristic zero or characteristic greater than the original curve
degree,

\[
\boxed{\dim\mathcal T\le5,\quad b>0
\quad\Longrightarrow\quad\gamma\ge b+1.}
\tag{4}
\]

For $\dim\mathcal T\le4$, combine this with the all-characteristic
$K_{2;5}$ bound $\tau\ge6b$ to obtain

\[
4\gamma+c\tau-(4+6c)b\ge4
\qquad\text{for every }c\ge0.
\]

For $k$ gates and $g=ck$ padding gadgets, the extra finite-construction
coordinate leaves the certified margin $4k-b$. The general
five-coefficient padding response remains a separate unresolved issue.

## 4. A useful general lower bound including an integer margin

Let $s=\rho(\mathcal D_t)$. If $b\ge2r$, (1) gives
$\delta\ge b-2r+1>0$. The strict nc/scalar inequality
$\delta<2s$ then implies

\[
\gamma=2r+s\ge r+\left\lceil b/2\right\rceil+1.
\]

If $b<2r$, the marked diagonal blocks already give $\gamma\ge b+1$.
Thus, for any actual spanning curve in a square full-nc-rank space,

\[
\boxed{\gamma\ge
\min\{b+1,\ r+\lceil b/2\rceil+1\}.}
\tag{5}
\]

For polynomial degree at most $D$, put
$k=\lfloor(D+2)/2\rfloor$. The polynomial-degree nc-rank bound gives
$r\ge\lceil b/k\rceil$, and therefore

\[
\boxed{\gamma\ge
\min\{b+1,\ \lceil b/k\rceil+\lceil b/2\rceil+1\}.}
\tag{6}
\]

The same degree-only conclusion holds for rectangular spaces by square
compression and reapplying the degree bound there. A
coefficient-dimension version replaces $k$ by
$\lfloor(m+1)/2\rfloor$ under the affine replacement hypotheses.
These bounds can be maximized with general_degree_gate_bound.md;
their leading fraction is $\min\{1,1/2+1/k\}$.

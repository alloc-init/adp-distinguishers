# Gate bounds for general degree-four polynomial curves

2 November 2026. Proved. This includes mixed factor degrees and works in
every characteristic for curves whose actual polynomial degree is at
most four. The extension from five coefficient directions uses the
separate affine replacement and its characteristic/degree hypotheses.

**Superseded as a limitation:** the later
degree_four_gate_theorem.md proves $\gamma\ge b$ for every degree-four
curve, with no restriction on $r$. The bounds below remain valid, but
their stated first unresolved pair records an intermediate stopping
point that the later theorem removes.

Let $P(t)$ be a square polynomial matrix of degree at most four, of
generic rank $r$, with coefficient space of full nc rank $b$. Write
$\gamma$ for its actual ordinary triangular-gate response. Then

\[
\boxed{\gamma\ge\max\{2r,\;3b-5r\}.}
\tag{1}
\]

There is also a degree-independent refinement. If $d=b-2r>0$, then

\[
\boxed{\gamma\ge2r+\left\lfloor\frac d2\right\rfloor+1.}
\tag{2}
\]

Together these imply $\gamma\ge b$ for every degree-four curve with
$r\le6$. The first integral pair not settled by these bounds is
$(r,b)=(7,17)$.

## 1. Mixed-degree factorization and passive compression

Take a degree-controlled polynomial rank factorization

\[
P(t)=\sum_{j=1}^r u_j(t)v_j(t),\qquad
\alpha_j=\deg u_j,\quad\beta_j=\deg v_j,\quad
\alpha_j+\beta_j\le4.
\]

The column factor has rank $r$ and the row factor has rank $r$. Thus,
after translating to a generic scalar parameter, their values at zero
still have these ranks, and $P(0)$ has rank $r$.

The coefficient tuple is a constant compression of the direct sum of
rectangular Hankel coefficient spaces of shapes
$(\alpha_j+1)\times(\beta_j+1)$. The ambient curve is the direct sum
of the rank-one outer products

\[
(1,t,\ldots,t^{\alpha_j})^{\mathsf T}
(1,t,\ldots,t^{\beta_j}),
\]

so it also has rank $r$ at the chosen mark. Let

\[
A=\sum_j\alpha_j,\qquad B=\sum_j\beta_j,\qquad
M=\sum_j\min(\alpha_j,\beta_j),\qquad
H=\sum_j\max(\alpha_j,\beta_j).
\]

The ambient total target and source dimensions are $A+r$ and $B+r$.
Full nc rank of the square compression forces its left map to have row
rank $b$ and its right map to have column rank $b$.

Because the mark retains its full ambient rank $r$, the same induced
kernel/cokernel argument as in the balanced compression note applies:
the compressed passive source has dimension $q=b-r$ inside an ambient
passive source of dimension $B$, and the target is a $q$-dimensional
quotient of an ambient passive target of dimension $A$.

At this mark the ambient passive mask is a direct sum of rectangular
Hankel blocks of shapes $\alpha_j\times\beta_j$, using coefficient
variables shifted by two. A zero dimension gives a zero block. Its
generic scalar rank is $M$. Sharing the three available variables does
not change this: each block has a nonzero full-rank minor, and finitely
many such nonempty open conditions intersect.

Restricting and projecting therefore gives passive rank at least

\[
M-(B-q)-(A-q)=2q-H.
\]

The exact gate formula now yields

\[
\gamma\ge2r+2q-H=2b-H.
\tag{3}
\]

The ambient nc rank is at most $r+M$, so $b\le r+M$. Also
$A+B\le4r$. Consequently

\[
H=A+B-M\le4r-(b-r)=5r-b.
\]

Substitute into (3), and combine with $\gamma\ge2r$, to prove (1).
No balanced $2+2$ factorization assumption has been used.

## 2. The degree-independent passive-rank refinement

At any rank-$r$ mark, the passive coefficient space $D$ is obtained by
deleting $r$ rows and $r$ columns in suitable constant bases. Thus

\[
\psi(D)\ge b-2r=d.
\]

When $d>0$, the strict scalar/nc inequality from the supplied context
gives $2\rho(D)>\psi(D)\ge d$. Therefore
$\rho(D)\ge\lfloor d/2\rfloor+1$. Since
$\gamma=2r+\rho(D)$, this proves (2).

In particular, any tester, regardless of its curve degree, has no gate
deficit when $b\le2r+2$. The cases $b\le2r$ follow directly from the
two marked diagonal blocks.

## 3. Where a degree-four gate deficit could first occur

Equation (1) excludes $b\ge5r/2$, while the preceding refinement excludes
$b\le2r+2$. Therefore a possible deficit requires

\[
2r+2<b<\frac52r.
\]

There is no integer $b$ in this interval for $1\le r\le6$.
At $r=7$, the only integer is $b=17$. Both lower bounds then give
$\gamma\ge16$, so they do not decide whether a deficit exists.

For this first unresolved pair, a hypothetical deficit would force
$\gamma=16$ and passive scalar rank $2$. The passive nc rank would then
be exactly $3$, by its lower bound $b-2r=3$ and the strict factor-two
upper bound. Furthermore equality in the mixed-degree estimates forces

\[
M=10,\quad H=18,\quad A+B=28,\quad b=r+M.
\]

Thus every factor degree sum is four. The numbers of factors having
minimum degree $2,1,0$ must be respectively one of

\[
(3,4,0),\qquad(4,2,1),\qquad(5,0,2).
\]

These are necessary conditions, not an existence statement. The
factor-count reduction may help organize a future exact search.

## 4. Consequence for five coefficient directions

Under the hypotheses of the affine coefficient-dimension theorem
(characteristic zero, or characteristic larger than the original curve
degree), a five-coefficient tester has a degree-at-most-four replacement
retaining nc rank and not increasing curve or gate rank. Hence the
no-gate-deficit conclusion for curve rank at most six passes back to
the original tester. It does not alone prove the joint budget, since
the $K_{2;5}$ response of a general five-coefficient tester remains
uncontrolled at the exact $6b$ threshold.

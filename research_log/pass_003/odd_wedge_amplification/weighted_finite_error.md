# Weighted finite-error bounds for odd-form amplification

2 November 2026. Proved and independently audited. These bounds improve
the uniform almost-free error by retaining the distribution of the
canonical kernel over exterior degrees.

Use the multigraded parameters of multigraded_family.md and put

\[
A=\sum_\ell\frac{q_\ell^2}{a_\ell},\qquad
B=\prod_\ell\binom{2a_\ell+q_\ell}{a_\ell}.
\]

For a product of $s$ independent coefficient forms, assume
$a_\ell\ge s q_\ell$ for every $\ell$.
Let $h_j$ be the rank of the top product beginning in multidegree
$(a_\ell-jq_\ell)_\ell$, for $0\le j\le s$.

## 1. Keep the starting-degree dependence

Define

\[
D_j=\prod_\ell\binom{2a_\ell+q_\ell}{a_\ell-jq_\ell}
\quad(j\ge0),\qquad D_{-1}=B.
\]

The dimensions of every stage sequence are unimodal with aligned
maximum $B$. The exact Sylvester numerator telescopes to

\[
F_j=D_j+D_{s-j-1}-B.
\tag{1}
\]

For each factor,

\[
\frac{\binom{2a+q}{a-jq}}{\binom{2a+q}{a}}
=\prod_{i=0}^{jq-1}
\left(1-\frac{q+2i+1}{a+q+i+1}\right)
\ge1-\frac{j(j+1)q^2}{a}.
\]

Apply the product bound across all factors to obtain
$D_j/B\ge1-Aj(j+1)$. This remains a valid lower bound when its
right side is negative. Consequently

\[
h_j\ge\frac{B}{2^s}\bigl(1-Af_s(j)\bigr),
\qquad
f_s(j)=j(j+1)+(s-j-1)(s-j).
\tag{2}
\]

The formula includes $j=s$, with $f_s(s)=s(s+1)$.
It also immediately improves the uniform error to
$\epsilon_s\le A s(s+1)$, removing the earlier factor two.

## 2. Weight by the actual canonical kernel

Suppose the auxiliary domain dimension is $u$, and let
$\kappa_j$ be the characteristic-zero rank of the canonical
operator on one shifted free summand. Set

\[
w_j=\binom sj,\qquad K_j=uw_j-\kappa_j,\qquad
\overline K=2^{-s}\sum_jK_j.
\]

The integral canonical matrices have rank no larger after
specialization to another characteristic. Thus the true rank $T$
satisfies

\[
\frac TB\le
u-\overline K+
A\,2^{-s}\sum_jK_jf_s(j).
\tag{3}
\]

Now

\[
f_s(j)=\frac{s^2-1}{2}
+2\left(j-\frac{s-1}{2}\right)^2,
\qquad0\le K_j\le u\binom sj.
\]

For $J\sim\operatorname{Bin}(s,1/2)$,
$\mathbb E[(J-(s-1)/2)^2]=(s+1)/4$.
Therefore

\[
2^{-s}\sum_jK_jf_s(j)
\le\frac{s^2-1}{2}\overline K+\frac{u(s+1)}2.
\tag{4}
\]

No knowledge of the individual canonical ranks is needed for (4);
only their total rank and the dimension bounds enter.

## 3. Padding and an exact scalar moment

Write $m=2p+1$, $d=\binom mp$, $\delta_p=d/2^m$, and let
$\theta_p$ be the exact characteristic-zero canonical padding ratio.
For padding, $s=5m$, $u=10d$, and
$\overline K=d(10-\theta_p)$. Dividing (3)--(4) by $d$ gives

\[
\boxed{\frac{\tau}{N}\le\theta_p+
A\left[
\frac{s^2-1}{2}(10-\theta_p)+5(s+1)
\right],\qquad s=5m.}
\tag{5}
\]

The scalar response admits a slightly sharper exact weighted moment.
Its dimension-forced kernel at internal degree $j$ is

\[
K_j=d\left(\binom mj-\binom m{j+1}\right)
\quad(j\ge p+1),
\]

and zero below that range. With $w_j=\binom mj$, summation by parts
gives

\[
\begin{aligned}
\sum_{j=p+1}^{m}(w_j-w_{j+1})f_m(j)
&=d f_m(p+1)
+\sum_{j=p+2}^{m}w_j(4j-2m)\\
&=d f_m(p+1)+2m\binom{m-1}{p+1}\\
&=d\frac{(m+1)^2}{2}.
\end{aligned}
\]

Here $w_{m+1}=0$. Thus

\[
\boxed{\frac{\rho}{N}\le
1-\delta_p+A\,\delta_p\frac{(m+1)^2}{2}.}
\tag{6}
\]

This uses only dimension-forced kernel vectors, so it needs no
positive-characteristic Lefschetz theorem.
If $R$ is the exact actual-curve-rank ratio, the actual gate obeys

\[
\boxed{\frac{\gamma}{N}\le
1-\delta_p+A\,\delta_p\frac{(m+1)^2}{2}+R.}
\tag{7}
\]

Equations (5) and (7) are exact finite upper bounds. All quantities
are rational when the construction parameters are integers.
For a proposed padding ratio $c$, the normalized joint response
is at most

\[
-4\delta_p+4R+c(\theta_p-6)
+A\left[
2\delta_p(m+1)^2+
c\left(\frac{s^2-1}{2}(10-\theta_p)+5(s+1)\right)
\right].
\tag{8}
\]

The same formulas apply to any other graded family with irreducible
full-nc neighboring stages and the ratio bound used in Section 1.
In particular the rectangular Schur-sector family has $A=Q/a$.

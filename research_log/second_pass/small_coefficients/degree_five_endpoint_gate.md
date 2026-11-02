# The maximal degree-five rank ratio has a strictly favorable gate

2 November 2026. Status: proved, independently audited by the
quantitative-interface investigation.
The argument is algebraic and applies in every characteristic.

Let $P(t)$ be a polynomial matrix of degree at most five, with
coefficient space $\mathcal T$, actual generic curve rank $r$, nc rank
$b=\psi(\mathcal T)$, and actual generic gate response

\[
\gamma=\operatorname{rank}_{\rm gen}
\begin{pmatrix}P(t)&Y\\0&P(t)\end{pmatrix},
\qquad Y\in\mathcal T.
\]

The degree bound gives $b\le3r$. At its upper endpoint,

\[
\boxed{b=3r>0\quad\Longrightarrow\quad\gamma\ge b+1.}
\tag{1}
\]

This includes mixed degree splits, arbitrary constant compressions, and
rectangular original matrices. It leaves the interior $2r<b<3r$ open.

## 1. The three possible factorization atoms

Restrict first to a square $b\times b$ coordinate submatrix with full nc
rank. Its curve rank $r'$ satisfies $b\le3r'\le3r=b$, so $r'=r$.
It suffices to treat this square restriction.

A degree-controlled polynomial rank factorization writes

\[
P(t)=\sum_{j=1}^{r}u_j(t)v_j(t),\qquad
\alpha_j=\deg u_j,\quad\beta_j=\deg v_j,\quad
\alpha_j+\beta_j\le5.
\]

Consequently its coefficient matrix pencil is a constant compression
$L M(z)R$ of a direct sum of rectangular Hankel atoms
$H_{\alpha_j+1,\beta_j+1}(z)$, where
$H_{a,c}(z)_{i,j}=z_{i+j}$ for $0\le i<a$, $0\le j<c$.
All atoms use the same coefficient variables.
Because

\[
3r=b\le\sum_j\min(\alpha_j+1,\beta_j+1)\le3r,
\]

each atom is one of

\[
H_{3,3},\qquad H_{3,4},\qquad H_{4,3}.
\]

Write their respective multiplicities as $r_0,w,t$, with
$r_0+w+t=r$. The ambient target and source dimensions are $3r+t$
and $3r+w$. Full nc rank implies that $L$ is surjective and $R$
is injective.

## 2. The passive rank bound and its equality conditions

Choose an actual generic mark and translate it to zero. Translation
preserves every factor degree and the three atom sizes. At zero the
ambient Hankel curve has rank $r$, and so does its compression.
It follows that $L$ is injective on its mark image and that the
physical source kernel maps under $R$ into the ambient source kernel.

After taking the mark kernel and quotient by the mark image, the
ambient coefficient pencil is

\[
M_{\rm pas}(z)=
(H_{2,2}(z)\otimes I_{r_0})
\oplus(H_{2,3}(z)\otimes I_w)
\oplus(H_{3,2}(z)\otimes I_t),
\tag{2}
\]

where the passive coefficient variables are the original
$z_2,z_3,z_4,z_5$.
The physical passive source and target have dimension $2r$.
The ambient passive source and target have dimensions $2r+w$ and
$2r+t$. Its generic scalar rank is $2r$.

Let $U$ be the $2r$-dimensional image of the physical passive source
inside the ambient passive source. Restriction to $U$ loses at most
$w$ ranks, and the passive target quotient loses at most $t$ ranks.
Hence the scalar rank $s$ of the physical passive space satisfies

\[
s\ge2r-w-t=r+r_0,\qquad
\gamma=2r+s\ge3r+r_0.
\tag{3}
\]

If $r_0>0$, (1) follows. Suppose instead that $\gamma=3r$.
Then $r_0=0$ and equality holds in both rank losses in (3).
In particular, since $\dim U=2r$,

\[
\ker M_{\rm pas}(z)\subseteq U
\quad\text{for generic }z.
\tag{4}
\]

The kernel in (4) is supported entirely in the wide atoms:

\[
\ker M_{\rm pas}(z)=\ell(z)\otimes F^w,
\qquad
\ell(z)=\ker H_{2,3}(z).
\]

The generic kernel lines $\ell(z)$ span $F^3$ in every characteristic.
More explicitly, for $v=(a,b,c)$ with $ac\ne0$, the Hankel matrix
with coefficient tuple $(-c/a,0,1,-b/c)$ has rank two and kills $v$.
Therefore (4) implies that $U$ contains the entire wide passive
source space $F^3\otimes F^w$, of dimension $3w$.

## 3. A tight square block forced by equality

If $w=0$, transpose the original pencil and repeat the equality
argument: its wide multiplicity is $r$, so a $2r$-dimensional passive
source would contain a $3r$-dimensional space. This is impossible.
We may thus assume $w>0$.

Pull the wide passive space back through the injective map $R$.
This gives a fixed source subspace $W$ of dimension $3w$.
All coefficient matrices map $W$ into $L(V_{\rm wide})$, where
$V_{\rm wide}$ is the entire wide ambient target, of dimension $3w$.
The full-nc-rank property forbids a shrunk subspace, so
$\dim L(V_{\rm wide})=3w$ and $L$ is injective on $V_{\rm wide}$.
Thus $W$ and $L(V_{\rm wide})$ determine a tight square diagonal
block in a constant block-triangular form.

This first diagonal block is constant-equivalent to

\[
H_{3,4}(z)|_{\text{last three columns}}\otimes I_w
=H_{3,3}(z_1,z_2,z_3,z_4,z_5)\otimes I_w.
\tag{5}
\]

Its actual curve is the usual $3\times3$ rank-one Hankel curve,
multiplied by the scalar parameter. Its gate response is $4w$:
each copy has actual rank one and generic passive rank two.
This response is evaluated at a generic curve point, not at the
distinguished zero mark, where the scalar factor vanishes.

## 4. The quotient and the contradiction

The second diagonal block has size $3t$. Both diagonal blocks have
full nc rank because the original free-field matrix is invertible
and block triangular.

Projection of the source quotient to the tall ambient source is
well-defined, since $W$ lies wholly in the wide source. Its kernel
would be a common kernel of the quotient coefficient space: any
vector with zero tall coordinate maps entirely into the removed
wide target. Full nc rank excludes such a common kernel.
The source quotient and the tall ambient source both have dimension
$3t$, so the projection is an isomorphism.
The target quotient is a surjective image of the tall ambient target.
Thus the quotient pencil is a left compression of
$H_{4,3}(z)\otimes I_t$.

Its curve rank is at most $t$ by this factorization and at least $t$
by the degree-five bound $3t\le3r_{\rm quot}$. Applying the
non-strict bound (3) to this pure-tall compression gives quotient gate
response at least $3t$. The same assertion is vacuous if $t=0$.

The gate pencil of a block-triangular curve is itself block triangular
after reordering blocks, with the two diagonal gate pencils on its
diagonal. Their generic rank lower bounds hold simultaneously even
though their coefficient variables are shared. Consequently

\[
\gamma\ge4w+3t=3r+w>3r,
\]

contradicting the assumed equality. This proves (1).

The structural subspaces above were obtained after extending the
base field by a generic marked parameter if necessary. Generic ranks
are unchanged by this extension and by translation. Re-evaluating
the resulting diagonal gate blocks at a generic curve parameter is
therefore legitimate; no special-point gate is substituted for the
actual generic response.

## 5. Consequence for six coefficient directions

Under the affine-replacement hypotheses (characteristic zero, or
characteristic greater than the original polynomial degree), a
tester with coefficient dimension at most six has a degree-at-most-five
replacement preserving nc rank and not increasing curve rank or gate.
If its original ranks obey $b=3r>0$, the replacement still has curve
rank exactly $r$, by the degree bound. Hence it too satisfies (1).

This rules out a gate deficit at the maximal coefficient-dimension-six
rank ratio. It does not establish a $K_{2;5}$ response bound for
six coefficient directions or settle the degree-five interior.

## 6. The same endpoint result in every odd degree

The proof works without change for every odd degree bound $2k-1$,
$k\ge2$:

\[
\boxed{\deg P\le2k-1,\quad b=kr>0
\quad\Longrightarrow\quad\gamma\ge b+1.}
\tag{6}
\]

Indeed, equality in the degree-factorization capacity forces atom
shapes $k\times k$, $k\times(k+1)$, $(k+1)\times k$, of multiplicities
$r_0,w,t$. The passive ambient rank is $(k-1)r$; restricting and
quotienting lose at most $w+t$, so
$\gamma\ge kr+r_0$. Equality forces the physical passive source to
contain every generic kernel of the wide atoms.
The kernel lines of $H_{k-1,k}$ span $F^k$: set its coefficients
$z_{k-2}=-u$, $z_{k-1}=1$, with the others zero. The resulting
rank-$(k-1)$ matrix has kernel vector
$(1,u,\ldots,u^{k-1})$, whose values span $F^k$ over the algebraic
closure.

Thus the entire $kw$-dimensional wide passive source lies in the
physical source. Full nc rank again makes it a tight square block,
now a shifted $H_{k,k}\otimes I_w$, with gate $(k+1)w$.
The quotient is a full-nc pure-tall compression of size $kt$,
actual curve rank $t$, and gate at least $kt$ by the same non-strict
passive bound. If $w>0$ this contradicts equality $\gamma=kr$.
If $w=0$, transpose: the physical passive source has dimension
$(k-1)r$ but would contain all $kr$ wide passive coordinates.
This proves (6) in every characteristic.

For an even degree bound $2k-2$, maximal ratio $b=kr$ forces only
the square $k\times k$ atoms. Their total source and target dimensions
both equal $b$, so full nc rank makes both coefficient maps
injective/surjective onto their effective supports. The entire space
is equivalent, up to zero rows and columns, to $H_{k,k}\otimes I_r$,
and one has the sharper exact identity

\[
\boxed{\deg P\le2k-2,\quad b=kr>0
\quad\Longrightarrow\quad\gamma=(k+1)r.}
\tag{7}
\]

For $k=1$, the degree-zero/one statements follow directly:
$b=r$ and $\gamma=2b$.

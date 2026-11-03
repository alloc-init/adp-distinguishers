# Improved chain transfer bounds and characteristic-independent coupled wedges

Research note, 2 November 2026. These are local coefficient-mode rank
statements, with generic ranks understood over an algebraic closure of the
base field. They do not assert a rank for an assembled structured tensor.

## 1. A stronger chain theorem under full scalar flank ranks

Use the independent passive-bridge chain of the supplied
`research/coupled_rank_bounds/theorem.txt`: there are $m\ge2$ square bases
with full noncommutative ranks $b_j$, common positive scalar corank $d$,
and invertible passive bridge masks $J_j$. Write

\[
b=\sum_jb_j,\qquad \rho=b-d,\qquad
T_j(Y)=\begin{pmatrix}A_j(Y)&B_j(Y)\\C_j(Y)&0\end{pmatrix}.
\]

Suppose additionally that every $B_j$ has scalar column rank $d$, and
every $C_j$ has scalar row rank $d$. Then, over **every characteristic**,

\[
\boxed{\rho(K_{2;5}\otimes\mathcal T)\ \ge\ 6b+2(m-1)d.}
\tag{1}
\]

No freedom to vary the bridge beyond a fixed invertible matrix, and no
irreducibility hypothesis, is needed. Independence of the diagonal base
coefficient groups is retained.

### Proof

Let $E=F^4$. At the chain mask the Schur-rank decomposition from the
supplied theorem gives

\[
\tau\ge6(b-d)+\operatorname{rank}B_2+
\operatorname{rank}C_1+
\sum_{j=1}^{m-1}\operatorname{rank}
 \bigl(B^{j+1}_2(I_{\Lambda^2E}\otimes J_j^{-1})C^j_1\bigr).
\tag{2}
\]

The endpoint blocks are the first base's $B$ and last base's $C$.
One nonzero exterior coefficient gives ranks at least $3d$ for both:
wedge multiplication by a nonzero vector has rank three in both degrees
$1\to2$ and $2\to3$ of a four-dimensional exterior algebra.

Fix an interface. Since its two base coefficient groups are independent,
choose all $B^{j+1}$ directions zero except direction $e_1$, with its
remaining matrix $B$ of column rank $d$; choose all $C^j$ directions
zero except direction $e_2$, with its remaining matrix $C$ of row rank
$d$. The product in (2) becomes, up to sign,

\[
(e_1\wedge e_2\wedge -):\Lambda^1E\longrightarrow\Lambda^3E
\quad\otimes\quad BJ_j^{-1}C.
\]

The exterior factor has rank two. The second factor has rank $d$, since
$C$ is surjective, $J_j^{-1}$ is invertible, and $B$ is injective.
Thus each interface's generic transfer rank is at least $2d$.

The specializations for different interfaces need not coincide. Each
establishes the nonvanishing of a rank-$2d$ minor, so the corresponding
condition is a nonempty Zariski-open set in the full independent coefficient
parameter space. These finitely many sets, and the two endpoint rank
conditions, intersect. Substitution in (2) proves (1).

All steps are ordinary rank operations and exterior-algebra identities,
valid also in characteristic two. No division by two or averaging is used.

### Gate budget

For any actual spanning polynomial curve, its gate response satisfies
$\gamma\ge\rho=b-d$, since the generic mask is an off-diagonal submatrix.
Consequently

\[
4\gamma+c\tau-(4+6c)b\ge(2c(m-1)-4)d.
\tag{3}
\]

For two bases the leading threshold supplied by this theorem is $c=2$,
improving the archive's (8/3). Any fixed $c>2$ gives positive margin for
every $m\ge2$; for example $c=5/2$ gives at least $d$. At $c=2$
the two-base leading margin may be zero, so (3) alone does not pay for the
extra finite-construction determinant coordinate.

The old (3(m-1)d/2) surplus was a valid but weaker consequence of unitary
averaging. This improvement is not a new adverse tester family.

## 1a. A stronger universal bound: one exterior direction against three

For arbitrary independent square bases as in the archive's chain theorem,
with no scalar-rank assumptions on their flanks, one has, in characteristic
different from two,

\[
\boxed{\tau\ge6b+\frac{33m-40}{36}d.}
\tag{6}
\]

This improves the archive's coefficient ((18m-25)/36). It requires no
passive symmetry and no extra bridge freedom.

To prove it, abbreviate one interface's maps by $B:U\to V_2$ and
$C:V_1\to U$, with $\dim U=d$ and $\psi(B)=\psi(C)=d$. Put
$\beta=\rho(B)$, $\chi=\rho(C)$, so both are at least (d/2).
Choose a fixed scalar matrix $B_0$ of rank $\beta$, and specialize the
four $B$ exterior directions to $B_0,0,0,0$. Specialize the $C$
directions to $0,C_2,C_3,C_4$, which remain independent generic choices.
Let $F=\langle e_2,e_3,e_4\rangle$. The resulting transfer vanishes on
$e_1\otimes V_1$; its nonzero part, from $F\otimes V_1$ to
$e_1\wedge\Lambda^2F\otimes V_2$, is precisely

\[
K_{1;3}\otimes\mathcal D,\qquad
\mathcal D=\{B_0J^{-1}C:C\in\mathcal C\}.
\]

The fixed map $B_0J^{-1}$ has rank $\beta$. Taking this quotient of the
output of $C$ loses at most $d-\beta$ in noncommutative rank, so
$\psi(\mathcal D)\ge d-(d-\beta)=\beta$. Its image lies in a fixed
$\beta$-space, giving equality. The supplied child bound
$\rho(K_{1;3}\otimes\mathcal D)\ge(11/6)\psi(\mathcal D)$ gives

\[
\operatorname{rank}\bigl(B_2(I\otimes J^{-1})C_1\bigr)
\ge\frac{11}{6}\max(\beta,\chi)\ge\frac{11}{12}d.
\tag{7}
\]

The symmetric choice fixes a rank-$\chi$ matrix $C_0$ in one exterior
direction and uses the other three for $B$. Restricting $B$ to
$J^{-1}\operatorname{im}C_0$ loses at most $d-\chi$ in nc rank,
which proves the other half of the maximum in (7).

Combining the transfer bound with the archive's endpoint child estimates
$\operatorname{rank}B_2+\operatorname{rank}C_1\ge(209/36)d$ proves (6).
As before, different endpoint and interface witnesses give nonempty open
sets in the same irreducible parameter space, hence can be attained
simultaneously. The base coefficient independence is essential here.

The gate budget becomes

\[
4\gamma+c\tau-(4+6c)b
\ge\left(c\frac{33m-40}{36}-4\right)d.
\tag{8}
\]

For two bases the leading threshold is $c=72/13\approx5.5385$. The
convenient uniform choice $c=6$ gives margin at least (d/3) for all
$m\ge2$, improving the archive's choice $c=14$.

**Characteristic check for the input constants.** The supplied (11/6)
child proof uses the exterior product $C_1B_0-C_0B_1=2C_1B_0$, so it
requires characteristic different from two. Its other inputs are rank
restriction, $\psi\le2\rho$, stacking, and independent-group
noncommutative Sylvester; these hold over an algebraic closure in arbitrary
characteristic. The (209/72) child bound uses the same ingredients.
Thus (6)--(8) apply to every odd prime characteristic, including the
intended field. Statement (1) and the torus argument below require none
of these constants and include characteristic two.

## 2. A useful scalar-rank refinement

Set $\beta_j=\rho(B_j)$, $\chi_j=\rho(C_j)$. The same specialization
and ordinary Sylvester inequality give

\[
\operatorname{rank}
 \bigl(B^{j+1}_2(I\otimes J_j^{-1})C^j_1\bigr)
\ge2(\beta_{j+1}+\chi_j-d)_+.
\]

Together with the one-direction endpoint estimates this proves

\[
\tau\ge6(b-d)+3\beta_1+3\chi_m+
 2\sum_{j=1}^{m-1}(\beta_{j+1}+\chi_j-d)_+.
\tag{4}
\]

In characteristics where the supplied universal child/product estimates
apply, their separate lower bounds can be maximized term-by-term with
these bounds. Formula (4) itself has no characteristic restriction.

## 3. Full noncommutative rank from a torus and support expansion

The archive proves full noncommutative rank of coupled wedges by an exact
balance argument over $\mathbb C$. Here is an algebraic replacement.

**Support lemma.** Let $\mathcal S\subset\operatorname{Hom}(U,V)$, with
$\dim U=\dim V=N$, be preserved by a one-parameter diagonal torus acting
on source and target. Suppose the torus weights on a fixed source basis are
distinct. Suppose also that, for every source coordinate subspace $U_I$,
the image span $\mathcal S(U_I)$ contains at least
(|I|) distinct target basis vectors. Then $\psi(\mathcal S)=N$.

**Proof.** If there were a shrunk pair $U'\subset U,V'\subset V$, with
$\mathcal S(U')\subset V'$ and $\dim U'>\dim V'$, apply the torus to
both subspaces and take the limit in the product of Grassmannians as its
parameter tends to zero. The incidence condition is closed and the torus
preserves $\mathcal S$, so the limiting pair is still shrunk. The limiting
source subspace is torus invariant; distinct source weights force it to
be a coordinate subspace. This contradicts the assumed image-span bound.
The absence of shrunk subspaces is equivalent to full noncommutative rank.
This argument works over an algebraic closure in arbitrary characteristic.

**Application.** For $s\ge1,p\ge0$, put

\[
n=s(p+1)+p,\qquad
\mathcal T_{s,p}(x_1,\ldots,x_s):
(\Lambda^pF^n)^s\longrightarrow\Lambda^{p+1}F^n,
\quad(\eta_i)\longmapsto\sum_i x_i\wedge\eta_i.
\]

The source and target dimensions agree:

\[
N=s\binom np=\binom n{p+1}.
\]

Use source coordinates ((i,I)), $|I|=p$, and target coordinates $J$,
$|J|=p+1$. A coefficient matrix is indexed by ((i,k)); it sends
((i,I)) to $I\cup\{k\}$ with coefficient $\pm1$ if $k\notin I$,
and to zero otherwise. In particular the image of a source coordinate
subspace spans exactly its neighbors in this bipartite support graph.

Every source vertex has degree $n-p=s(p+1)$. Every target vertex has
degree (s(p+1)): choose $i$ and the omitted element $k\in J$.
Thus this graph is regular and, by counting edges incident to a source
subset, every source subset has at least as many target neighbors.

Finally assign weights $a_i+\sum_{k\in I}w_k$ to source ((i,I)), and
$\sum_{k\in J}w_k$ to target $J$. Choose integers $a_i,w_k$ making
all source weights distinct. The coefficient indexed by ((i,k)) is then
rescaled by the single weight $w_k-a_i$; hence the matrix space is
preserved by this diagonal torus. The support lemma applies and proves

\[
\boxed{\psi(\mathcal T_{s,p})=s\binom np\quad
       \text{in every characteristic}.}
\tag{5}
\]

The support lemma's coordinate-image hypothesis matters: a regular union
of supports alone would not suffice for arbitrary matrix spaces.

## 4. The $p=1$ chain theorem applies over the intended field

For $p=1$, $n=2s+1$, the scalar maximum occurs when the $x_i$ are
independent. Let $L=\langle e_1,\ldots,e_s\rangle$, choose a complement
$W$ of dimension $s+1$, and use the mask $x_i=e_i$. The scalar image
is $L\wedge F^{2s+1}$, so

\[
b_0=s(2s+1),\qquad d=\binom{s+1}{2},\qquad\rho_0=b_0-d.
\]

The kernel consists of tuples $v_i=\sum_j a_{ij}e_j$ with a symmetric
matrix $(a_{ij})$. This description is valid in characteristic two as
well. Choose a perturbation $y_i\in W$ with the $y_i$ independent.
On the kernel the $B$ projection is

\[
(a_{ij})\longmapsto\sum_{i,j}a_{ij}y_i\wedge e_j.
\]

It is injective, since the $y_i\wedge e_j$ are independent; thus
$\rho(B)=d$. The active source contains $W^s$, whose mask image is
$L\wedge W$. On this source portion, the $C$ projection to
$\Lambda^2W$ is

\[
(w_i)\longmapsto\sum_i y_i\wedge w_i.
\]

Its image is $\langle y_1,\ldots,y_s\rangle\wedge W=\Lambda^2W$,
because the first factor has codimension one in $W$. Hence
$\rho(C)=d$. Combining this with (5) proves all hypotheses of (1) for
the archive's $p=1$ coupled-wedge chains over arbitrary characteristic.

The low-rank spanning polynomial curves and passive Hankel bridges from
the archive are defined by integral coefficients. Their coefficient-span
and rank arguments use distinct monomial degrees and wedge identities,
so the same chain construction, its gate deficit, and arbitrary Schur-jet
delay also persist over these fields. Generic algebraic ranks are meant;
an arbitrary finite collection of evaluations over a small field is not
being asserted to attain every generic rank.

## Reference checked and saved

Fortin and Reutenauer, *Commutative/noncommutative rank of linear matrices
and subspaces of matrices of low rank*, SLC 52 (2004), Article B52f,
Theorem 1 (PDF p. 4), gives the decomposition characterization of
noncommutative rank over an arbitrary field used in the support lemma.
Source: <https://www.mat.univie.ac.at/~slc/wpapers/s52reut.pdf>.
The PDF is saved as `literature/fortin_reutenauer_ncrank.pdf`; searchable
text is in `research_log/pass_001/audit_extensions/fortin_reutenauer_source.txt`.

## Small exact modular audit

`verify_chain.py` constructs the $p=1$ bases, normalizes their masks,
checks the explicit scalar-full flank witnesses and rank-$2d$ transfers,
and evaluates full $K_{2;5}$ responses for two- and three-base chains.
The retained `verification_results.json` has 18 cases over primes
(2,101,65521), with two seeds for each shape and field. Every observed
rank exceeded (1), including the characteristic-two samples. These are
sampled lower certificates, not estimates of an exact generic rank.
The complete audit ran in under one second after a 0.0134-second
calibration. `setup.txt` records the isolated NumPy installation and
reproduction commands. The proofs, rather than the samples, establish
the universal statements.

This note claims new progress relative to the supplied checkpoint, not
priority over the literature.

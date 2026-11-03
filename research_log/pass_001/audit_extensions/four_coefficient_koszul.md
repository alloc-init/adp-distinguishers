# No Koszul deficit for coefficient spaces of dimension at most four

2 November 2026. Status: proved. All statements hold over an arbitrary
field, with generic scalar ranks interpreted algebraically. Write
$\psi(\mathcal T)$ for noncommutative rank and $\rho(\mathcal T)$ for
maximum generic scalar rank. No assumption on a spanning curve is needed.

The main conclusion is

\[
\boxed{\dim\mathcal T\le4
\quad\Longrightarrow\quad
\rho(K_{2;5}\otimes\mathcal T)\ge6\psi(\mathcal T).}
\tag{1}
\]

Thus a tester with a $K_{2;5}$ deficit, if one exists, needs at least five
independent coefficient directions. This is not a bound on the number of
directions in a particular specialization of a larger coefficient space:
the dimension restriction applies to the **entire** tester space.

In fact there is a strict refinement:

\[
\boxed{\dim\mathcal T\le4,\quad\rho(\mathcal T)<\psi(\mathcal T)
\quad\Longrightarrow\quad
\rho(K_{2;5}\otimes\mathcal T)\ge6\psi(\mathcal T)+2.}
\tag{1a}
\]

This additive surplus is qualitative; it is not proportional to the
scalar/noncommutative-rank gap.

## The first exterior degree controls noncommutative rank

Let $T_1,\ldots,T_m:V\to U$ be any finite list of matrices, not
necessarily independent, and put
$b=\psi(\operatorname{span}\{T_i\})$. For $E=F^m$, define the single
matrix

\[
D_1=\sum_{i=1}^m(e_i\wedge-)\otimes T_i:
E\otimes V\longrightarrow\Lambda^2E\otimes U.
\]

Then

\[
\boxed{\operatorname{rank}D_1\ge(m-1)b.}
\tag{2}
\]

This estimates the displayed matrix itself, not only the maximum rank of
the ambient tensor-product matrix space.

### Reduction to a square full-rank matrix over the free field

Over the free skew field $\mathbb D=F\langle(x_1,\ldots,x_m)\rangle$,
the formal linear matrix $T(x)=\sum_iT_i x_i$ has rank $b$. Gaussian
elimination over a division ring supplies a $b\times b$ coordinate
submatrix invertible over $\mathbb D$. Restrict every $T_i$ to those
same scalar row and column coordinates. Restricting and projecting $D_1$
accordingly cannot increase its scalar rank. Therefore it is enough to
prove (2) when $U=V=F^b$ and (T(x)) is invertible over $\mathbb D$.

The case $b=0$ is immediate, so assume $b>0$.

### Kernel argument

Let $W=\ker D_1$, and let $X_i:W\to F^b$ be the coordinate
projections of its inclusion into $E\otimes F^b$. The stacked map
$(X_1,\ldots,X_m)$ is injective. The coefficient of $e_i\wedge e_j$
in $D_1$ gives the identities

\[
T_iX_j=T_jX_i\qquad\text{for every }i,j.
\tag{3}
\]

Put $X(x)=\sum_jX_jx_j$, a $b\times\dim W$ matrix over
$\mathbb D$. Since all entries of the constant matrices lie in the
central base field, (3) implies

\[
T_iX(x)=\sum_jT_iX_jx_j
=\sum_jT_jX_i x_j=T(x)X_i.
\tag{4}
\]

If $X(x)v=0$ for a column vector over $\mathbb D$, (4) gives
$T(x)X_i v=0$. Invertibility of (T(x)) yields $X_i v=0$ for every
$i$. The stacked constant map remains injective over $\mathbb D$
(a constant left inverse remains a left inverse), so $v=0$.

Thus (X(x)) has full column rank, and $\dim W\le b$. The domain of
$D_1$ has dimension (mb), proving (2).

Only constant matrices commute with the free variables in this argument.
No commutation between different $x_i$ is asserted or used. The exterior
kernel equations (3), and the argument, remain valid in characteristic two.

## Equality forces full scalar rank

If $\rho(\operatorname{span}\{T_i\})<b$, then (2) improves to

\[
\operatorname{rank}D_1\ge(m-1)b+1.
\tag{2a}
\]

First consider the square full-nc-rank case of the proof above. Equality in
(2) would mean $\dim W=b$. Its proof then shows that the square pencil
(X(x)) also has full nc rank $b$, while (3) still holds. The exact
zero-interface descent theorem from the supplied
`nonhankel_families/rigidity.txt`, section II, implies that some scalar
combination of the $T_i$ is invertible, a contradiction.

For completeness, the needed square version of that descent has the
following characteristic-independent proof. Choose a common finite
blowup size $q$ and coefficient matrices $Z_i$ such that

\[
A=\sum_iT_i\otimes Z_i,\qquad H=\sum_iX_i\otimes Z_i
\]

are both invertible. Such a choice exists: full nc rank gives a full
finite blowup for each pencil; repeat to a common multiple size and
intersect the two nonempty open sets of full-rank evaluations. Work over
the algebraic closure for this argument. Relation (3) gives

\[
(T_i\otimes I)H=A(X_i\otimes I).
\]

Thus, setting

\[
P_i=A^{-1}(T_i\otimes I)=(X_i\otimes I)H^{-1},
\]

one has $T_i\otimes I=AP_i$, $X_i\otimes I=P_iH$. Substituting in
(3) and cancelling the invertible (A,H) yields $P_iP_j=P_jP_i$.
Moreover,

\[
I=\sum_i P_i(I\otimes Z_i),
\]

so the commuting family $P_i$ has no common nonzero left-null vector.
A commuting family of matrices over an algebraically closed field with
this property has an invertible scalar linear combination. To see this,
decompose into joint generalized eigenspaces. The zero joint character
would give a common left-null vector, because commuting nilpotents can
be simultaneously strictly triangularized. All joint characters are
therefore nonzero, and a scalar linear combination avoiding their
finitely many zero hyperplanes is invertible.

Choose such a combination (P(y)). Then
$T(y)\otimes I=AP(y)$ is invertible, so (T(y)) is invertible, the
required contradiction. This descent uses no characteristic-zero
averaging, division by dimensions, or division by factorials.

For rectangular spaces, take the $b\times b$ full-nc-rank coordinate
submatrix used earlier. Its scalar rank is still strictly less than
$b$, so the square result proves $2a$ for that submatrix and hence for
the original pairing.

## Dual degree and endpoint degrees

For the same coefficient list define

\[
D_q=\sum_i(e_i\wedge-)\otimes T_i:
\Lambda^qE\otimes V\longrightarrow\Lambda^{q+1}E\otimes U.
\]

Exterior duality identifies the transpose of $D_{m-2}$, up to constant
signed basis changes, with $D_1$ for the transposed tuple. Transposing a
linear matrix preserves its noncommutative rank. One way to see this
without treating ordinary transpose as a skew-field automorphism is the
rank-decomposition characterization of noncommutative rank: transposing
the constant-coordinate rectangular zero block preserves its bound.
Consequently

\[
\operatorname{rank}D_{m-2}\ge(m-1)b.
\tag{5}
\]

When the scalar rank of the coefficient space is below $b$, the same
transpose argument improves (5) to ((m-1)b+1).

The endpoints satisfy

\[
\operatorname{rank}D_0\ge b,
\qquad\operatorname{rank}D_{m-1}\ge b.
\tag{6}
\]

Indeed, $D_0$ is the vertical stack of the $T_i$, whose common kernel
also bounds their noncommutative rank. The last map is the horizontal
stack up to signs, and its common image similarly bounds that rank.
Alternatively, after the square reduction above, these stacks have full
column and row rank $b$, respectively.

## Proof of the four-coefficient conclusion

Pad a spanning coefficient list for $\mathcal T$ with zero matrices so
it has four entries. Select these as the first four $K_{2;5}$ coefficients
and set its fifth coefficient to zero. Split $F^5=E\oplus F e_5$, with
$\dim E=4$. The displayed specialization is a direct sum of

\[
D_2:\Lambda^2E\otimes V\to\Lambda^3E\otimes U,
\qquad
D_1:E\otimes V\to\Lambda^2E\otimes U.
\]

Both have rank at least $3b$ by (2) and (5). Hence this one explicit
specialization has rank at least $6b$, and the generic rank of the whole
$K_{2;5}\otimes\mathcal T$ space is at least that large. This proves (1).
If the scalar coefficient rank is below $b$, both ranks are at least
(3b+1), proving $1a$.

For three coefficient directions, the analogous split gives $D_2$, two
copies of $D_1$, and $D_0$, with respective lower bounds
(b,2b,2b,b). It gives the same conclusion, but dimension four is the
stronger scope.

## Extension to every exterior gadget with enough coefficient directions

Suppose $1\le d=\dim\mathcal T\le4$, and $n\ge d$. Then for every
$0\le p<n$,

\[
\boxed{\rho(K_{p;n}\otimes\mathcal T)
\ge\binom{n-1}{p}\psi(\mathcal T).}
\tag{7}
\]

To prove this, select a basis of the entire coefficient space in the first
$d$ directions and zero in the remaining (n-d). Every degree
$0\le q<d$ is an endpoint, the first exterior degree, or its dual when
$d\le4$. Equations (2), (5), and (6) therefore say

\[
\operatorname{rank}D_q\ge\binom{d-1}{q}b.
\]

Splitting $F^n=F^d\oplus F^{n-d}$, the selected $K_{p;n}$ matrix is a
direct sum with $\binom{n-d}{p-q}$ copies of $D_q$. Terms for which
the coefficient list gives a zero exterior map contribute zero. With the
usual out-of-range-binomial convention, Vandermonde's identity gives

\[
\sum_q\binom{n-d}{p-q}\binom{d-1}{q}b
=\binom{n-1}{p}b.
\]

The zero coefficient space is trivial. The requirement $n\ge d$ matters:
one must be able to select a spanning list for the whole tester.

If in addition $\rho(\mathcal T)<\psi(\mathcal T)$, the same argument
gives the additive refinement

\[
\rho(K_{p;n}\otimes\mathcal T)
\ge\binom{n-1}{p}\psi(\mathcal T)+\binom{n-3}{p-1}.
\tag{7a}
\]

Indeed, a scalar-deficient space must have at least three coefficient
directions (the first-degree bound for a padded two-direction square
pencil would otherwise exceed its number of rows). If $d=3$, the only
middle degree is $q=1$, with multiplicity $\binom{n-3}{p-1}$. If
$d=4$, degrees $q=1,2$ each gain one, with total multiplicity
$\binom{n-4}{p-1}+\binom{n-4}{p-2}=\binom{n-3}{p-1}$.

## Scope and remaining gap

This result covers arbitrary matrix sizes, rectangular spaces, positive
scalar/nc-rank gaps, arbitrary actual spanning curves, and every
characteristic. It does not require equivariance or a chain structure.

There is also a consequence for the README's interest in a fixed tester
that fails at every padding ratio. **No fixed tester of coefficient
dimension at most four can violate the leading joint budget for every
$c\ge0$.** If $\rho=\psi=b>0$, the determinant-translation theorem in
`research_log/pass_001/curve_degree/scalar_full_gate_any_characteristic.md` gives
$\gamma\ge b+1$, while (1) gives $\tau\ge6b$; the leading budget is
already favorable for every $c\ge0$. If $\rho<b$, $1a$ gives

\[
4\gamma+c\tau-(4+6c)b\ge4(\gamma-b)+2c.
\]

Thus the tester-specific sufficient ratio is

\[
c\ge\max\{0,\,2(b-\gamma)\};
\]

a strict inequality gives positive margin. This ratio depends on the
tester. It does not exclude a growing family whose required ratios are
unbounded, and it does not dispense with the extra coordinate in a
finite assembled construction.

It rules out the $K_{2;5}$ deficit requested in the README's third
priority for all coefficient spaces of dimension at most four, and gives
a strict additive surplus whenever scalar rank is below nc rank. It does
not by itself control the ordinary gate response: if that response is
below $\psi(\mathcal T)$, an additive padding surplus independent of the
gap need not compensate uniformly for it. It also does not prove the
middle exterior-degree bound for five or more coefficient directions.

The proof uses the free-field and constant-coordinate compression
characterizations of noncommutative rank from Fortin--Reutenauer,
*Commutative/noncommutative rank of linear matrices and subspaces of
matrices of low rank*, Theorem 1. The paper is saved as
`literature/fortin_reutenauer_ncrank.pdf` and is available at
<https://www.mat.univie.ac.at/~slc/wpapers/s52reut.pdf>.
The claim here is progress relative to the supplied checkpoint, without
an assertion of literature priority.

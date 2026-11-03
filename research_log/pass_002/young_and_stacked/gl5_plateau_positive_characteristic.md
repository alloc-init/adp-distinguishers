# An explicit characteristic bound for the GL_5 plateau formulas

2 November 2026. Proved; independent audit found no gap. The parameter `p`
below is a nonnegative family index; the characteristic prime is `ell`.

For every integer p>=2 and every prime

    ell > 5p+5,                                                (1)

the nonzero geometric single-cell Pieri space

    V -> Hom(S_(2p+1,2p+1,p,0,0)V,
             S_(2p+1,2p+1,p+1,0,0)V),       dim V=5,

has the same nc rank, scalar rank, and actual K_{2;5} response as in
characteristic zero. In particular, all formulas in `gl5_plateau_family.md`
hold under the explicit condition (1). This replaces an unspecified
finite set of exceptional primes for this particular family.

Ranks are algebraic generic ranks after extension to an algebraic closure.
The statement uses a nonzero Pieri map in the indicated characteristic,
not an arbitrarily scaled integral matrix whose scalar might reduce to zero.
The condition does not claim optimality. The cases p=0,1 are not needed for
the asymptotic family and are not included in this proof.

## 1. Two representation facts with the needed field control

For polynomial degree d<ell, the Schur algebra is semisimple: the symmetric
group algebra on d letters is semisimple by Maschke's theorem, and its
commutant on V^tensor d is a product of full matrix algebras. Over an infinite
field this commutant is the Schur algebra. Thus the usual Schur modules,
Pieri multiplicities, direct-sum branching rules, and Weyl dimensions in
these degrees agree with characteristic zero.

We also use the positive-characteristic Borel--Weil--Bott theorem within
the bottom alcove. For GL_d, if the coordinates of a weight plus
(d-1,d-2,...,0) have spread strictly less than ell, sorting those coordinates
computes its cohomology just as in characteristic zero. Repeated coordinates
give zero; otherwise there is one cohomology degree, equal to the sorting
length, with the usual highest weight and Weyl dimension.

A precise source is David Schwein's 2022 notes, *Reductive groups II:
Borel--Weil--Bott, linkage, translation*, Theorem 2 and Corollary 3, following
Jantzen II.5. The downloaded PDF is
`literature/schwein_2022_bwb_linkage_notes.pdf`; its text is alongside this
note. The explicit spread checks below ensure this restricted theorem is
being used, rather than unrestricted characteristic-zero BWB.

## 2. Irreducible equivariant spaces have full possible nc rank

This useful lemma does not require characteristic zero or invariant
Hermitian metrics. Suppose a group acts irreducibly on source U and target Z,
and preserves a nonzero matrix space T inside Hom(U,Z). Then

    psi(T)=min(dim U,dim Z).

Assume dim U<=dim Z; transpose for the other case. For a source subspace A,
put f(A)=dim A-dim T(A). This function is supermodular. If its maximum delta
were positive, the sum of any two maximizers would again be a maximizer:
supermodularity and maximality force equality for both sum and intersection.
Consequently there is a unique largest maximizer A_max. It is group invariant,
so source irreducibility makes it zero or U. Neither is possible: f(0)=0,
and T(U)=Z by target irreducibility, hence f(U)<=0. There is no shrunk
subspace, which proves the lemma.

The plateau source and target are irreducible under (1), and have equal
Weyl dimension B. Therefore psi=B in the stated characteristic.

## 3. The five-section complex is exact in the permitted characteristic

Reuse the geometry of `higher_plateau_asymptotic.md` with k=2:
G=Gr(3,V), S its tautological bundle, L=det S*, Y=P(S), and q:Y->P(V).
For j=0,...,5 set

    B_j=O_Y(j-p-6) tensor pi*L^(2p+2).

Relative Serre duality gives only one nonzero higher direct image, in
relative degree two. In positive characteristic the raw answer involves
divided powers, which is why a field check is needed. Since
0<=p+3-j<=p+3<ell, divided and ordinary symmetric powers agree here. Thus

    R²pi_* B_j=Sym^(p+3-j) S tensor L^(2p+1),
    H^i(Y,B_j)=0 for i!=2,
    H²(Y,B_j)=S_(2p+1,2p+1,p-2+j,0,0) V*.

The Grassmannian bundle is the dominant Schur functor of S* of shape
(2p+1,2p+1,p-2+j). Dominant-weight vanishing applies; its total degree is
5p+j<=5p+5<ell. The above representation is consequently irreducible and
has its ordinary Weyl dimension.

Multiplication by a linear form induces contraction on the displayed
symmetric power. It is nonzero; global generation lets a nonzero fiber map
be detected by global sections. Equivariance and the multiplicity-one Pieri
rule identify it with the nonzero one-cell map. All relevant polynomial
representation degrees remain below ell.

Five basis forms on P(V) have empty common zero set. Their Koszul complex
on Y is exact in every characteristic. Its hypercohomology has just the
one row displayed above, so the complex of those H² groups is exact too.
If d_t=dim S_(2p+1,2p+1,t,0,0)V, extracting the middle rank gives

    tau=10d_p-5d_(p-1)+d_(p-2).

This is exactly the characteristic-zero formula, without an appeal to
modular sampling or unspecified nonzero multiplicity scalars.

## 4. The marked scalar rank has the same formula

For one nonzero linear form, let Z_1=q^*P(W), where dim W=4. The exact
sequence B_2 -> B_3 -> B_3|Z_1 identifies the kernel of the marked Pieri
map with H¹(Z_1,B_3|Z_1). Over P(W), Z_1 is the relative Grassmannian
of rank-two subspaces of V/ell_line, where ell_line denotes the tautological
line, not the characteristic. Put h=2p+2. Relative dominant vanishing gives

    q_*(B_3|Z_1)=O_(P(W))(p-1) tensor S_(h,h)(Q_W* direct_sum 1),

with no higher direct images. Since 2h=4p+4<ell, branching is the ordinary
semisimple one:

    S_(h,h)(Q_W* direct_sum 1)
       = direct_sum_(j=0)^h S_(h,h-j) Q_W*.

The BWB weight on P(W) is (p-1,h,h-j,0). Adding (3,2,1,0) gives

    (p+2, 2p+4, 2p+3-j, 0).

Every such list has spread 2p+4<ell. The bottom-alcove theorem therefore
applies to every summand. Its H¹ is nonzero exactly for j=p+2,...,2p+2,
and its highest weight is

    (2p+1,p,2p+2-j,0).

The one repeated-coordinate case j=p+1 vanishes. Hence

    B-rho = sum_(v=0)^p dim S_(2p+1,p,v,0) W*,

the same scalar-corank sum as in characteristic zero. The Weyl dimensions
and its exact simplification are unchanged. This completes the field check.

## What this does and does not transfer

For this GL_5 plateau, a prime exceeding 5p+5 is sufficient for the exact
formulas, the comparison below the GL_3 envelope for p>=2, and the gate
response gamma=2rho. It is directly relevant when the application prime is
very large and the chosen family parameter is much smaller.

It does not permit sending p to infinity while keeping a fixed prime and
retaining (1). It does not yet transfer the all-partition GL_5 positivity
theorem, the all-size stacked Schur certificate, or every higher-dimensional
asymptotic family under the same bound. Those require their own field checks.

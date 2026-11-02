# A quantitative interface bound at every fixed curve rank

2 November 2026. Independent review pending.

Let F be algebraically closed, of arbitrary characteristic. Generic ranks
and nc ranks can equivalently be taken after extending an arbitrary base
field to its algebraic closure. Let L be a finite-dimensional coefficient
space with a spanning polynomial curve z(t). Let

    B_Y : U -> V,   C_Y : W -> U,     Y in L,

be linear families, with dim U=Delta and psi(C)=Delta. Put

    r = generic rank B_(z(t)),
    b = psi(B),
    s = max_(Y,Z in L) rank(B_Y C_Z-B_Z C_Y).

B is not required to have full nc rank. The following bound holds:

    b <= [r(r+1)/2](2s+1).                              (1)

In particular, if psi(B)=psi(C)=Delta and one actual curve family has
rank at most two, then

    Delta <= 6s+3.                                     (2)

The same conclusion holds when the rank-two family is C, by transposing
and interchanging the families. This gives a dimension-independent
quantitative result for a new class of correlated interfaces.

For a square full-nc-rank matrix space T of size N, taking B_Y=C_Y=Y
and writing omega for its maximum commutator rank gives

    N <= [r(r+1)/2](2omega+1).

In particular, for a spanning rank-two curve,

    N <= 6omega+3 <= 2r+6omega.                         (3)

This has the desired coefficient 2r in the rank-two subclass; it does not
establish a universal constant independent of r for unrestricted curves.

## Three elementary ingredients

**Minor support.** If a matrix space spanned by a curve has scalar rank at
least l, a weighted sum of l curve points can attain rank at least l.
To see this, choose finitely many curve evaluations spanning the space.
A nonzero l-by-l minor is a nonzero degree-l polynomial in their weights.
One of its monomials uses at most l distinct weights. Restricting to these
weights preserves that monomial, so the restricted minor is nonzero.
Add unused points with zero weights if needed. Nonvanishing then holds
on a nonempty open set of all l points and weights. This argument uses
no polarization or division by a factorial.

**Scalar rank versus nc rank.** Every matrix space has psi<=2rho.
An elementary proof takes a scalar maximum-rank matrix of rank rho,
puts it into constant block normal form, and observes that every member
has zero passive-to-passive block. Each blowup is consequently supported
on rho block rows together with rho block columns, so its rank is at
most 2rho times the blowup size.

**Stacked evaluations.** Suppose linear maps R(t):U0->F^r have common
kernel zero. For any fixed H<=U0 of dimension at least l, l generic
samples stacked vertically have rank at least l on H. Indeed, whenever
the current stack has nonzero kernel in H, some evaluation is nonzero
on that kernel, increasing its rank by at least one. The construction
shows a suitable minor is nonzero; hence generic samples work. A fixed
rational factorization of B(t) may be used on a nonempty open set.

## Direct image planes force a large interface

Let K=intersection_t ker B_(z(t)); it is also the common kernel of the
coefficient space. Write U0=U/K, c=dim U0. Necessarily c>=b. Projecting
C to U0 preserves full row nc rank c because psi(C)=Delta. Thus its
scalar rank is at least c/2.

Fix an integer l with 2l<=b. Suppose 2l generic images

    im B_(z(t_1)),...,im B_(z(t_(2l)))

form a direct sum, each of dimension r. Then s>=l.

Choose l points J and weights such that the projected map
C_Z:W->U0, Z=sum_(j in J) z_j z(t_j), has rank at least l; the minor
support lemma and c>=b>=2l permit this. The first l image planes can be
chosen direct simultaneously. Let H=im C_Z in U0.

Factor the induced B(t):U0->V rationally as U(t)R(t), with U(t) of full
column rank r. The row maps R(t) have common kernel zero. Choose another
l points S so that the stack R(t_i)|_H has rank at least l. At the same
time, all 2l image planes for J and S may be required to be direct.
These are nonempty open conditions: for generic J the direct-sum
condition extends to a nonempty open set of S, and the stack condition
is nonempty open for every fixed H. Choose X=sum_(i in S) z(t_i).

Let pi:V->V/F_J, where F_J=sum_(j in J) im B_(z(t_j)). Then

    pi(B_X C_Z-B_Z C_X)=pi B_X C_Z.

The left factor [pi U(t_i)]_(i in S) has independent columns, because
all image planes are direct. Therefore the right-hand side has the rank
of the stacked R(t_i)C_Z, which is at least l. This proves s>=l.

The only use of irreducibility is that the indicated nonempty open
conditions on sample parameters can be imposed simultaneously. Thus the
same proof works for any spanning irreducible algebraic curve or variety
in place of a polynomial curve.

## Induction on the actual curve rank

For r=0, B vanishes on a spanning curve, so b=0. Suppose r>=1 and the
result is known at smaller ranks. If b<=2s+1, inequality (1) already
holds. Otherwise let l=s+1. The preceding argument says that no 2s+2
image r-planes can form a direct sum.

Choose a largest direct family of image r-planes, of size q. Thus

    q<=2s+1,    F0=sum_(i=1)^q im B_(z(t_i)),
    dim F0=rq.

The quotient family Bbar:U->V/F0 has actual curve rank at most r-1:
otherwise one more generic image plane would be disjoint from F0,
contradicting maximality. Its nc rank bbar is at least b-rq, since a
constant output quotient of dimension rq can decrease any normalized
blowup rank by at most rq. Its interface response is at most s, and C
still has full row nc rank Delta. Induction gives

    b <= rq+bbar
      <= r(2s+1)+[(r-1)r/2](2s+1)
       = [r(r+1)/2](2s+1).

No classification of curves in a Grassmannian is needed. Growth defects
are removed by a fixed quotient, and each quotient lowers the actual
curve rank. The proof never specializes a moving image or kernel.

## Limits and source note

The r^2 dependence is the present limitation. For rank one the stronger
square commutator bound in `rank_one_direct_bound.txt` remains preferable;
for general interfaces (1) agrees with the earlier one-sided estimate.
The exact zero-response classification also improves (1) when s=0.

A preliminary literature search located Geelen and Iwata, *Matroid
matching via mixed skew-symmetric matrices*, Combinatorica 25 (2005),
187-215. The paper is saved as
`../../../literature/geelen_iwata_matroid_matching_mixed_skew_2005.pdf`.
Its Lovasz min-max formulation suggested a decomposition approach, but
no theorem from that paper is needed in the elementary proof above.
Primary URL: https://www.math.uwaterloo.ca/~jfgeelen/Publications/iwata.pdf.

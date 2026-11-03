# Odd-form stacks: a new family and the first finite certificates

2 November 2026. This direction was proposed by the parent investigation
after the derivative-Hankel search. The family is valid; the finite
certificates below do not breach 1.24437. Formal limiting profiles are
being investigated separately by the parent and are not asserted here.

Let q be odd and V have dimension n. For s≥2 define

    T_(n,a,q,s)(phi_1,...,phi_s): (Lambda^a V)^s → Lambda^(a+q) V,
    (eta_i) ↦ sum_i phi_i wedge eta_i.

Write A=s binom(n,a), B=binom(n,a+q), b=min(A,B).

## Full nc rank, a genuine spanning curve, and square compression

The coefficient matrices have a biregular support graph: each source
coordinate has binom(n−a,q) neighbors; each target coordinate has
s binom(a+q,q) neighbors. The coefficient for a row label i and a q-subset
J maps an individual source coordinate to one target coordinate or zero.
The diagonal torus with source weights c_i+sum_(j in I)w_j preserves
the space, and its source and target weights can both be made distinct.
The weighted Hall count, applied from the smaller side, and the torus
degeneration lemma prove full possible nc rank psi=b in every characteristic.

Choose a decomposable polynomial curve phi(t) spanning Lambda^q V.
For example wedge q vectors with entries t^(i n^h), h=0,...,q−1,
i=0,...,n−1. Distinct base-n exponent strings give distinct ordered
monomials and certify coefficient span. Its degree is at most n^q−1.
Set phi_i(t)=t^((i−1)n^q) phi(t). The disjoint degree intervals certify
span of the entire coefficient space, while the actual curve rank is

    r=binom(n−q,a).                                    (1)

Its degree is at most s n^q−1, far below the intended characteristic for
every finite case considered here.

Exact equality A=B is too restrictive: for q=3,s=2,n<100 and both
dimensions≤2^64, the only exact square instance is (n,a)=(8,2).
To use near-balanced shapes, compose with a generic constant row or
column compression to a b-by-b matrix space. Full nc rank survives.
Indeed, a full-rank rectangular matrix over the free skew field has an
invertible b-by-b submatrix. A finite blowup witness for this minor shows
that nc nonsingularity is a nonempty open condition on the compression.
The actual curve still spans the compressed coefficient space, and a
generic compression preserves its rank r. These two nonempty open
conditions may be imposed simultaneously.

Thus a rectangular scalar upper bound R and padding upper bound U give
valid square bounds

    rho≤min(b,R), gamma≤min(2b,min(b,R)+r), tau≤min(10b,U). (2)

## Canonical kernels and finite free-module witnesses

For a product of ell generic q-forms let h_j^(ell) be its multiplication
rank from exterior degree a−jq. The free exterior module/socle argument
from the earlier odd-form investigation supplies h_j^(ell) copies of
the corresponding shifted free module.

The scalar canonical row operator on the ell=s generator exterior
algebra has kernel dimensions

    L_j=s binom(s,j)−binom(s,j+1), j=0,...,s.           (3)

It is onto each positive exterior degree, which proves (3).

For padding, use ell=5s and let

    H_s(k)=sum_(a0≥b0≥0, a0≤s, a0+b0=k)
             dim S_(a0+1,b0+1)(F^5)
             dim S_(2^b0,1^(a0−b0))(F^s).

The canonical kernel at exterior degree j has dimension at least

    K_j=max(0,10s binom(5s,j)−10 binom(5s,j+1)+H_s(j+1)). (4)

This is the exterior Cauchy version of the absent-target-summand proof
in `../../pass_001/koszul_families/symmetric_family.md`. The target contains
S_(a0+1,b0+1)(F^5) tensor S_(2^b0,1^(a0−b0))(F^s). To occur in the
source, exterior Pieri would have to add three boxes to a partition with
one box removed from (a0,b0), while adding all three in just two rows.
That is not a vertical strip. Thus the indicated target summand survives
in the cokernel. Only this lower bound is needed; no claim that it is the
entire cokernel is made. The canonical matrix is integral, so its
characteristic-zero upper-rank bound also holds in positive characteristic.

For s=2, (4) reads

    K_j=[0,5,50,475,1680,2940,3000,1950,800,190,20].

The 5-dimensional kernel already at j=1 is relevant for future universal
syzygy arguments outside the full free modules.

Together, (3) and (4) prove the uncompressed response bounds

    R=A−sum_j L_j h_j^(s),
    U=10A−sum_j K_j h_j^(5s).                          (5)

The script lower-bounds every h_j by the maximum of the pooled-volume,
common-symplectic, and multilinear nc witnesses previously proved in
`../../pass_004/finite_odd_forms/`. For even ell or n−ell odd the
symplectic construction simply leaves one extra unused coordinate and
convolves its degree-zero/one factor. Distinct lower witnesses can be
imposed simultaneously by intersecting their nonempty generic rank opens.

## Finite scan

`stacked_odd_forms_bounds.py` checks the explicit finite grid

    q in {3,5}, s in {2,3,4,5}, n≤100, a≥q,
    max(A,B)≤2^64, max(A,B)≤2 min(A,B).

There are 1,658 shapes. A 24-bit calibration took 0.038 seconds; the
64-bit arithmetic scan took 0.162 seconds. No ambient matrices were
constructed, and no packages were installed. This is not an exhaustive
classification of every rectangular shape or every n.

The strongest certificate from (5) occurs at q=3,s=2,n=67,a=28:

    b=11,728,786,713,088,503,520,
    gamma/b≤0.750553934946135,
    tau/b≤9.904669173744430,
    certified necessary c≥0.255536183942217.

The exact integers and fractions are retained in
`stacked_odd_forms_bounds.json`. None of these free-module certificates
exceeds 1.24437. This is a limitation of (5), especially the 5s-fold
product witnesses, and not an exclusion of the actual family.

The attractive next step is to evaluate explicit universal syzygy maps
on pooled-volume modules even when fewer than 5s active volume directions
remain. Their image always lies in the actual generic kernel, so a
specialized rank of the syzygy map is a valid kernel lower certificate.
A specialized low rank of the tester itself would not supply such a
certificate. The parent is separately developing this direction.

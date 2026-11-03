# Cubic syzygies detect padding kernels in nonfree exterior modules

2 November 2026. This resolves one specific missing step identified at the
fourth-pass checkpoint: the padding kernel has rigorously usable contributions
even when a module has zero five-generator socle product. The resulting
finite bounds improve, but do not breach the supplied ratio near 1.24437.

## Universal relations and the direction of the rank argument

Let E have basis z_1,...,z_5 and let F have basis e_1,...,e_5. In odd
characteristic define

    D = sum_i (e_i wedge -) tensor (z_i wedge -),
    D_j: Lambda^2 F tensor Lambda^j E -> Lambda^3 F tensor Lambda^(j+1) E.

The degree-three kernel U=ker D_3 has dimension 50. Its elements are
universal cubic relations. If five odd elements phi_i act by multiplication
on any graded exterior module M, substitution z_i -> phi_i gives a map

    S_phi: U tensor M_(a-3q) -> Lambda^2 F tensor M_a,

whose image is contained in the actual padding kernel. For multidegrees,
replace a and q by their degree vectors. This follows by substituting in
the polynomial identity D_3 u=0; it does not require a free summand of M.

The entries of S_phi are polynomial in the coefficients of the five forms.
Consequently **a specialized rank of S_phi is a lower bound on its generic
rank, and therefore a lower bound on the generic padding kernel**. This
legitimately gives an upper bound on generic padding rank. A specialized
rank of the padding matrix itself would not give that upper bound.

The exact scripts construct an integral basis of U from its 50-by-100
defining matrix and verify every relation. There is no numerical fitting.

## The small nonfree modules that were previously discarded

Suppose the action on an active exterior algebra has k<=5 independent
directions. After changing coefficient and active bases, this is the
quotient E -> k^k that sets the last 5-k generators to zero. Projection
of U followed by multiplication gives the following image dimensions:

| Active generators k | Degree 3 | Degree 4 | Degree 5 |
| ---: | ---: | ---: | ---: |
| 0,1,2 | 0 | 0 | 0 |
| 3 | 10 | 0 | 0 |
| 4 | 30 | 10 | 0 |
| 5 | 50 | 40 | 10 |

These are exact. In each displayed nonzero degree, the image is the full
kernel of the restricted canonical map. When there are s>5 active
generators, the extra exterior variables are passive, so the image's
Hilbert polynomial is

    K_s(t)=(50t^3+40t^4+10t^5)(1+t)^(s-5).

For s=3 and s=4 use 10t^3 and 30t^3+10t^4, respectively; K_s=0 for s<3.

`canonical_syzygies.py/json` retain an exact rational computation and an
integral basis. The independent
[projection audit](../new_graded_families/canonical_projection_audit.py)
also checks equality with the restricted kernels and records all primes
occurring in its elimination pivots. The only such prime is 2, proving
the table in every odd characteristic. Its output is in the adjacent JSON.
The rank-three and rank-four action modules have zero product of all five
generators, yet have the nonzero images above. Thus the earlier full-product
size barrier does not apply to this method.

## Pooled-volume specialization

For odd q, write n=qb+r. Split the underlying vector space into b blocks
of dimension q and r unused coordinates. Let theta_i be the block volumes
and take phi_j=sum_i c_(j,i)theta_i, where every set of at most five columns
of C has full possible rank. A Vandermonde matrix provides such a choice.

An active block has occupancies empty/full and acts as an exterior
generator of degree q. An inactive block has Hilbert polynomial

    H_q(z)=(1+z)^q-1-z^q.

On a component with ell inactive blocks, the five forms have
min(5,b-ell) independent active directions. The exact image-rank polynomial
of the specialized cubic syzygy map is therefore

    J_(q,b,r)(z)=(1+z)^r sum_(ell=0)^b
                   binom(b,ell) H_q(z)^ell K_(b-ell)(z^q).       (1)

The coefficient of z^a in (1) gives a rigorous generic padding-kernel
lower bound for the tester Lambda^q V acting on Lambda^a V. The old
pooled-volume free-module proof retained only b-ell>=5; (1) also retains
the contributions b-ell=3,4. Different inactive components are direct
summands, so their image dimensions add.

A second witness sets phi_i=v_i omega^((q-1)/2), with five independent
v_i and a symplectic form omega on their complement. Cubic substitution
factors through omega^(3(q-1)/2). Exterior Lefschetz gives the bound

    sum_(j=3)^5 K_5[j]
      min{binom(n-5,a-j-3(q-1)), binom(n-5,a-j)}.               (2)

The characteristic for (2) is additionally assumed greater than n.
Use the maximum of (1), (2), and the earlier kernel bound, never their
sum unless their independence has been proved.

## Exact finite outcome

`finite_bounds.py/json` exhaust all 174 previously specified pairs with
odd q>=3, a>=q, and B=binom(2a+q,a)<=2^64. The scalar and actual-curve
gate bounds are inherited from the proved fourth-pass witnesses. The
best certificate is still q=3,a=32,n=67:

    B = 13,413,576,695,470,557,606,
    gamma <= 9,594,342,834,107,936,640,
    tau <= 119,049,672,292,560,554,220,
    necessary c >= 636538976893770161/1607008838322383691
                 = 0.3961017274542665... .

This improves the previous certificate 0.3853104. It does not determine
the actual threshold, and does not exclude the family at 1.24437.
The canonical verification takes about 0.25 seconds, and the entire finite
scan about 0.14 seconds. No packages or large matrices are needed.

The same cubic relations also improve the new nonrectangular isotypic
sectors; their separate derivation and scans are in
`../new_graded_families/`. The next missing estimate is a strong enough
generic image bound for S_phi, or a stronger explicit specialization than
these pooled-volume and common-symplectic witnesses. Existence of nonfree
kernel contributions is no longer the unresolved point.

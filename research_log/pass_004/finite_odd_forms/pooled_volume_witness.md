# Pooled volume blocks improve the finite product witnesses

2 November 2026. The active/inactive-block decomposition was independently
checked by the rectangular-sector investigation. Its sparse exterior
checks are in `../rectangular_sectors/cross_audit_checks.py/json`.

Write n=qb+r with 0<=r<q, q odd. Split V into b disjoint q-dimensional
blocks and r unused coordinates. Let theta_i be the volume form of block i.
Choose s forms

    phi_j=sum_(i=1)^b c_(j,i)theta_i,

where every s-column minor of C is nonzero when b>=s. Over the intended
field, c_(j,i)=i^(j-1) supplies an explicit Vandermonde choice. The same
argument works over an algebraic closure in every characteristic.

In the exterior algebra of one block, its empty and full occupancies form
an active exterior generator of degree q. All intermediate occupancies
are killed by theta_i and have Hilbert polynomial

    H_q(z)=(1+z)^q−1−z^q.

Fix ell inactive blocks. The remaining b-ell active generators form an
exterior algebra. The s restricted coefficient forms are linearly
independent whenever b-ell>=s. The product of s independent linear forms
on that algebra has rank polynomial (1+z^q)^(b-ell-s). Super tensor signs
from the inactive blocks merely rescale active columns by nonzero signs.
Thus the exact rank polynomial of this product specialization is

    R_s(z)=(1+z)^r sum_(ell=0)^(b-s)
                     binom(b,ell) H_q(z)^ell
                                  (1+z^q)^(b-ell-s).      (1)

For b<s it is zero. Equation (1) supplies a lower witness for a product of
s independent generic q-forms. It lets every form use all volume blocks,
which improves the earlier witness assigning separate blocks to each form.
At s=1 it agrees exactly with the previously derived Kunneth rank polynomial.

Use the coefficient of z^(a-jq) at s=5 as an additional lower bound on h_j.
The existing simultaneous free-module embedding gives

    tau <= 10B−50h_3−40h_4−10h_5.

The scalar and actual-gate bounds remain as in README.md. This yields a
stronger rigorous upper-response certificate; it is not an upper bound
inferred from a specialized matrix rank.

`pooled_volume_bounds.py` keeps the older scan intact and checks all 174
parameter pairs with odd q>=3, a>=q and B=binom(2a+q,a)<=2^64. It also
checks the s=1 polynomial identity for 27 small parameter combinations.
The scan takes about 0.06 seconds. Its strongest certificate remains
at q=3,a=32 and is

    c_lower=2546155907575080644/6608063988503183139
           =0.38531041951242057... .

The padding bound there improves from approximately 9.68958B to 8.95584B.
It still does not exceed the supplied obstruction near 1.24437. The
remaining gap concerns kernels outside those certified free modules and
better product multiplicities, not a missing low-degree canonical kernel.

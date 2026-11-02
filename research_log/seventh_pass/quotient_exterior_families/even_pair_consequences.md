# A singular primitive pair still excludes two odd products

2 November 2026. The exact scalar rank 169 of `T_2 tensor T_2` has a
useful consequence even though the pair has no invertible scalar
coefficient. It excludes the two previously constructed triples
`(d1,d2,d3)=(2,2,2)` and `(2,2,3)` from breaching the supplied barrier,
for every full coefficient-spanning curve. The historical count remains
24 new constructions; **two are now excluded and 22 remain unresolved**.
All ten previously proved gate-deficit cases remain among those 22.

## A product-gate bound with a singular coefficient

Let R be an L-by-L matrix space, let its pure marked coefficient B have
rank r_R, and let A be any coefficient of rank s. Form `T=T_d tensor R`,
where the primitive vector factor has balanced size B_d and vector rank
r_d. The two-free-coordinate degeneration used in the
[mixed-family proof](../primitive_paired/README.md) gives

    gamma(T) >= r_d(s+r_R).                          (1)

Here is the local calculation, which does not require A to be invertible.
Use primitive mark v and mask w, the two free exterior coordinates. On
active exterior degree zero, the triangular gate has rank

    r_R + rank([A; B]) >= r_R+s.

The first input contributes B in the upper v-coordinate; the second
contributes A in the upper w-coordinate and B in the lower v-coordinate.
Those two image spaces intersect trivially. On active degree one, the
rank is

    rank([A B]) + r_R >= s+r_R,

because the upper output is the sum of im A and im B, while the lower
output independently receives im B. The total multiplicity of these two
active degrees is r_d. The quadratic relation degeneration is flat
through the central target degree, since d>=2, so the rank witness
transfers to the original primitive factor.

If `q_d=tau(T_d)` is the exact primitive padding rank, use A as the
R-coefficient in each of the five masks. This gives the separate bound

    tau(T)>=q_d s.                                  (2)

No scalar-fullness assumption on R enters either bound.

## Application to the smallest primitive pair

Take `R=T_2 tensor T_2`. The
[pair obstruction and exact certificate](even_pair_obstruction.md) give

    L=196,       s=rho(R)=169,       r_R=9^2=81.

The original mixed-radix pure curves are unchanged. Their full tester
sizes, exact degrees, and sufficient leading-budget constants are:

| Factors | Size B | Curve degree | Gate lower | Padding lower | Sufficient c |
|---|---:|---:|---:|---:|---:|
| 2,2,2 | 2,744 | 215 | 2,250 | 21,294 | 988/2415 = 0.4091097308... |
| 2,2,3 | 196,196 | 467 | 143,000 | 1,407,770 | 8184/8869 = 0.9227646860... |

The second fraction is also `106392/115297` before reduction. Both
constants are below 1.24437. The constants use
`4(B-gamma_lower)/(tau_lower-6B)` and are sufficient exclusions, not
necessary-ratio certificates. The padding values use the newly exact
`q_2=126` and `q_3=8330`.

For completeness, [even_pair_consequences.py](even_pair_consequences.py)
evaluates all six triples `(2,2,d)`, d=2,...,7, under both caps. These
particular lower bounds exclude exactly the first two. They neither
exclude nor prove a breach for the other four, and make no new exclusion
claim for the remaining odd-product constructions. The original
`balanced_products.json` is preserved as the baseline computation;
[even_pair_consequences.json](even_pair_consequences.json) records this
later improvement.

## Why every full spanning curve is covered

A symplectic torus, after a change of symplectic basis, projects a standard
vector coefficient space onto any chosen highest-weight line in a
projective limit. Applying such projections in the two six-dimensional
factors takes a suitable nonzero coefficient tensor to
`v tensor x tensor y`. For an even-dimensional outer factor, nonzero v
has the required primitive vector rank. For an odd-dimensional outer
factor, choose a generic curve mark whose projection outside the
symplectic support is nonzero, then choose the two projections to retain
that component. Full coefficient-spanning guarantees that this condition
holds generically on the curve.

The product symplectic transformations preserve the tester space, and
scaling a nonzero mark does not change its generic-mask gate rank. Rank
cannot increase in the projective limit, so the pure-mark lower bound
(1) lower-bounds the gate at the original generic mark as well. The
padding lower bound (2) is independent of the curve.

All field claims use the stipulated prime characteristic above 2^250.
The pair's exact rank-169 witness and the primitive padding certificates
are uniform in that range. No numerical upper rank is used.

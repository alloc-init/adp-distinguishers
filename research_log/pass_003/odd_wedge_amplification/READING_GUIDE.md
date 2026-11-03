# A short guide to odd-form amplification

**Large-scale follow-up (3 November):** the
[presentation supplement](../../presentation/plots/large_scale_limits.md)
combines the finite rank sandwiches with $\gamma\ge\rho$ to prove the
actual-threshold growth law $c_*\sim\sqrt{p/\pi}$ on an explicit joint
parameter path. It records both finite bounds and the curve/dimension cost,
assuming characteristic zero or a field growing with scale. This does not
assume the unresolved gate equality at fixed amplifier parameters.

**Later scope clarification:** the original construction has at most about
30,000 dense coefficient slots. The displayed amplifier curves exceed this
bound as well as the practical matrix-size ceiling. The formal theorem
below concerns the unrestricted coefficient model. See the
[sixth-pass audit](../../pass_006/README.md) for the new exclusions and
the distinction between full spaces and coefficient restrictions.

This is a theoretical obstruction to the local rank budget. Its current
finite certificates have matrix dimensions vastly beyond the practical
`2^64` ceiling clarified at the end of this pass. A degree below a 256-bit
characteristic does not make such a matrix feasible.

## The object being constructed

Choose an odd integer q, a large integer a, and a second parameter p. Put
`dim V=2a+q` and `dim F=2p+1`. There are two elementary wedge maps:

    K(f): Λ^p F → Λ^(p+1) F,       u ↦ f wedge u,
    W(φ): Λ^a V → Λ^(a+q) V,       v ↦ φ wedge v.

The amplified tester is their tensor product, with the full coefficient
space `F tensor Λ^q V`:

    T(f tensor φ)=K(f) tensor W(φ).

A general tester coefficient is a sum of such pure tensors. The actual
curve uses only pure tensors, and its q-form factor is decomposable:

    f(t) tensor [v_1(t) wedge ... wedge v_q(t)].

The vectors have carefully separated polynomial exponents so this one
curve still spans the entire coefficient space. This distinction between
the actual curve and a generic coefficient is essential.

## Three ranks with different roles

The matrix size and nc rank are both

    N=binom(2p+1,p) binom(2a+q,a).

Full nc rank follows from symmetry: source and target are irreducible under
the product of two general linear groups, leaving no invariant shrunk
subspace. It does not say that a generic scalar matrix is invertible.

The curve's matrix rank is exactly

    r=binom(2p,p) binom(2a,a),
    r/N → [(p+1)/(2p+1)] 2^(−q).

The marked triangular response obeys `γ<=ρ+r`, where ρ is scalar generic
rank of the whole tester. Thus a sufficiently small actual curve rank lets
a scalar rank deficit survive in the gate response.

## What odd degree supplies

For odd q, wedge multiplication by a q-form squares to zero. Independent
q-forms anticommute, so they act as generators of an exterior algebra.
The proof finds many independent free modules for that algebra inside ΛV.
Their kernels force scalar and padding rank upper bounds.

This is the reusable algebraic step. It uses a multilinear product-rank
bound and a socle argument; it does not assume that a generic higher-form
complex is exact. The first, unamplified odd-form family already uses this
step and gives the simpler formal threshold 16/7.

## Why tensoring with K(f) changes the conclusion

For the amplified family, write

    δ_p=binom(2p+2,p+1)/4^(p+1) ~ 1/sqrt(πp).

After a grows, the proved bounds are

    γ/N <= 1−δ_p + [(p+1)/(2p+1)]2^(−q),
    τ/N <= 6+4/p+O(p^(−2)),       τ=ρ(K_(2;5) tensor T).

Choose q so the actual-curve term is much smaller than δ_p. Then the gate
shortfall has order `1/sqrt(p)`, while the padding surplus has order `1/p`.
The local budget therefore needs

    c=g/k >= approximately sqrt(p/π).

This is why no fixed c works for the unrestricted family. It is a sequence
of increasingly large testers; it is not one tester for which every c fails.

The delicate part is the padding calculation. A fixed exterior-algebra
operator becomes an actual GL6 parabolic cohomology complex after
particle-hole duality. Kostant's theorem and an exact hook-content identity
reduce its rank to a 5×5 moment determinant. The proof checks this actual
map, rather than inferring its rank just from matching representations.

## Suggested reading order

1. Read Sections 1–4 of [amplification_derivation.md](amplification_derivation.md)
   for the construction, actual curve, and free-module reduction.
2. Read [finite_amplifier_bounds.md](finite_amplifier_bounds.md) to see how
   the limits become rigorous finite inequalities. Its enormous parameters
   also explain the present practical limitation.
3. Read Sections 5–8 of the main proof for the padding computation, with
   [quantitative_independent_audit.md](quantitative_independent_audit.md)
   alongside it if the grading or normalization is unclear.
4. The later [multigraded_family.md](multigraded_family.md) simplifies the
   input to a tensor product of ordinary central Koszul testers. It improves
   the curve degree and finite errors but retains the same auxiliary rank
   calculation and the same matrix-size limitation.

For field scope: the auxiliary padding matrix is evaluated in characteristic
zero, but it has integer entries. Reduction modulo a prime cannot increase
its rank, giving an upper bound in the favorable direction. The explicit
curve degree must still be smaller than the field size for coefficient span
to agree with the span of field-valued samples. These field conditions do
not constrain the enormous ambient matrix size enough to ensure feasibility.

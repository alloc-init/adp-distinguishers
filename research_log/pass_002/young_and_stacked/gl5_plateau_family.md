# A GL_5 family with quadratic coefficient 128/9

2 November 2026. Characteristic zero. This gives a smaller normalized
K_{2;5} surplus than the entire GL_3 single-cell Pieri family at the same
small scalar-rank deficit. The asymptotic order remains quadratic; there is
no K_{2;5} deficit and no adverse actual gate response in this family.

Let V=C^5 and p>=0. Consider the equivariant single-cell Pieri matrix space

    T_p : V -> Hom(S_(2p+1,2p+1,p,0,0) V,
                  S_(2p+1,2p+1,p+1,0,0) V).

Set q=p+2. The source and target have the same dimension, and

    ψ = q^4(q^2-1)(4q^2-1)/72,
    1-ρ/ψ = ε = 3q/(4q^2-1),
    τ/ψ-6 = 8(q^2+2)/(q^2(q^2-1)),                       (1)

where τ=ρ(K_{2;5} tensor T_p). In particular,

    (τ/ψ-6)/ε^2 -> 128/9 = 14.222222... .                (2)

The optimal GL_3 constant in the earlier note is 16. This reduces that
constant by 1/9, approximately 11.1%. For every p>=2, this family's surplus
lies strictly below the *whole GL_3 envelope* at the same ε, not merely below
its leading-order approximation. No claim of global optimality over GL_5
Pieri spaces or of literature priority is made.

## Proof of the formulas

The input is Wu's exact Pieri/Koszul image theorem and its marked-vector
branching description (arXiv:2405.05895, Theorem 1 and Section 2.2). The PDF
was saved as literature/wu_2024_border_rank_gl_invariant.pdf. Wu writes the
flattening with the transpose-oriented tester. In dimension five the exterior
duality pairing identifies K_{2;5} with its transpose up to fixed basis changes,
so his rank is exactly the τ used here.

1. Weyl's dimension formula gives equal source and target dimensions

       B=(p+1)(p+2)^4(p+3)(2p+3)(2p+5)/72.

   Both modules are irreducible. U(5)-invariant metrics make both orthogonal
   coefficient sums scalar identities; equality of the dimensions makes
   the scalar values equal. The balanced trace argument used in the GL_3
   note proves ψ=B, independently of any numerical rank calculation.

2. Restriction to GL_4 at a nonzero marked vector is multiplicity-free.
   The source branching summands absent from the image are precisely

       S_(2p+1,p,v,0) C^4,       0<=v<=p.

   Therefore the scalar corank is

       Δ = sum_(v=0)^p dim S_(2p+1,p,v,0) C^4
         = (p+2)^3/6 * sum_(v=0)^p
               (2p-v+3)(p-v+1)(v+1)
         = (p+1)(p+2)^5(p+3)/24.

   The finite sum follows by the standard sums of powers through degree
   three. Dividing by B gives ε in (1).

3. Wu's Theorem 1 says the K_{2;5} image is the direct sum of partitions
   obtained from the target by adding a vertical 2-strip that does not add
   to row three. Exactly three of the six possible pairs are partitions:

       (2p+2,2p+2,p+1,0,0),
       (2p+2,2p+1,p+1,1,0),
       (2p+1,2p+1,p+1,1,1).

   Thus τ is the sum of their GL_5 dimensions. Weyl's formula simplifies to

       τ=q^2(4q^2-1)(3q^4+q^2+8)/36.

   Subtracting 6B and dividing by B proves the last formula in (1).

These formulas remain valid at p=0: ψ=10, ρ=6, τ=100.

## Comparison with the GL_3 envelope

From (1),

    (τ/ψ-6)/ε^2
      =8(q^2+2)(4q^2-1)^2 / [9q^4(q^2-1)]
      =128/9 + 8(40q^4-15q^2+2)/[9q^4(q^2-1)].

So the coefficient tends to 128/9 from above. To compare with
16ε^2/(1-ε^2), put x=q^2. The strict inequality

    8(x+2)/(x(x-1)) < 16ε^2/(1-ε^2)

reduces, after cancelling positive denominators, to

    2x^2-31x+2>0.

This holds for every integer q>=4, equivalently p>=2.

For orientation:

| p | ψ | ε | τ/ψ−6 | (τ/ψ−6)/ε² |
|---|---:|---:|---:|---:|
| 2 | 3360 | 4/21 | 3/5 | 16.5375 |
| 3 | 20625 | 5/33 | 9/25 | 15.6816 |
| 10 | 23680800 | 36/575 | 73/1287 | 14.4702 |
| 100 | 650843674114410 | 306/41615 | 20812/27058203 | 14.2256 |

Although the normalized scalar-rank deficit tends to zero, the raw rank
corank grows. The computation uses dimension formulas, not matrices of the
sizes in this table.

## Actual curve marks and scope

Every nonzero matrix in this equivariant coefficient space has scalar rank
ρ. Thus every spanning polynomial curve has generic rank ρ, and its actual
triangular gate response is G=2ρ by the Flanders block formula. These testers
therefore have a favorable gate. This result addresses the K_{2;5}-only
asymptotic comparison, not a stronger necessary padding ratio.

The proof is in characteristic zero. For each fixed integer model, the
same ranks hold outside finitely many primes, but this note does not bound
those primes uniformly in p. The parameter p in the family is a nonnegative
integer and is unrelated to the characteristic prime of the application.

## Search and independent arithmetic checks

`pieri_scan.py` implements the Weyl dimension formula, the exact Pieri image
sum, and GL_4 branching. A first width-8 scan covered 990 legal middle-row
pairs in approximately 0.015 seconds. On that calibration, a width-30 scan
covered 122760 pairs in approximately 2.4 seconds. Neither scan found τ<6ψ.
Those finite scans are not a proof excluding all GL_5 deficits.

`gl5_plateau_check.py` checks (1) by independent dimension products and
branching sums for 201 integer parameters, including all three individual
image modules and the exact comparison inequality. Results and selected
sample values are in `gl5_plateau_results.json`. No packages were installed.

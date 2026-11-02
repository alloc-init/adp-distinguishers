# Bigraded Sylvester family: a gate deficit but large sampled padding

2 November 2026. This is a separate candidate considered during the renewed
family search. Its nc, scalar and actual gate ranks below have elementary
proofs. The padding values are modular lower witnesses only.

Let V,W have dimension 2s and S,R dimension s. For X:S→V and Y:R→W define

    T_(X,Y):(S tensor W) direct-sum (V tensor R) → V tensor W,
    (A,B) ↦ (X tensor id)A+(id tensor Y)B.

Both sides have dimension b=4s². The coefficient space is the direct sum
Hom(S,V)⊕Hom(R,W).

## Full nc rank and scalar rank

The product GL(V)×GL(W)×GL(S)×GL(R) preserves this matrix space. A largest
subspace of maximum positive shrinkage, if one exists, is invariant under
this group by supermodularity. Its source is the direct sum of two distinct
irreducibles. Each nonzero summand already has total image V⊗W under the
coefficient space, so neither summand, their sum, nor zero is shrunk.
Thus ψ=b. This proof applies in every characteristic over the algebraic
closure and hence gives the formal nc rank over the base field as well.

For generic X,Y, their images have dimension s. The scalar image is

    (im X tensor W)+(V tensor im Y),

whose intersection is im X⊗im Y. Therefore ρ=3s².

## A spanning rank-one-pair curve and its actual gate

Choose nonzero polynomial vectors u(t)∈V, α(t)∈S*, v(t)∈W and β(t)∈R*
so that u(t)⊗α(t) and v(t)⊗β(t) each have distinct monomial coordinate
exponents. Shift all exponents of the second block past those of the first.
This makes the curve (X(t),Y(t))=(u(t)α(t),v(t)β(t)) span the full direct
sum coefficient space, while each X(t),Y(t) has rank one. Its marked
operator P has image u⊗W+V⊗v and actual rank r=4s−1.

For generic X,Y, pass to V/u and W/v. A source pair (A,B) is in ker P
precisely when (α⊗id)A is a multiple of v and (id⊗β)B is its opposite
multiple of u. Thus the induced lower-right map of T_(X,Y) from ker P to
coker P has image

    (X(ker α) mod u) tensor (W/v)
      + (V/u) tensor (Y(ker β) mod v).

The two distinguished subspaces have dimension s−1. Its rank is therefore

    2(s−1)(2s−1)−(s−1)²=3s²−4s+1.

The marked triangular gate has rank 2r plus this rank, yielding exactly

    γ=3s²+4s−1.

Hence there is a genuine gate deficit from s=4 onward. The curve is retained
in this calculation; its marks are not replaced by generic full-rank X,Y.

## Padding probes and why this branch was deprioritized

`probe.py` uses five independent coefficient pairs over F_65521. Calibration
at s=1,2 preceded the s=3,4,5 cases. The largest matrix has size 1000 and
took approximately 2.7 seconds. For s=2,...,5, the sampled padding rank was
35s²; s=1 gave 31. These are lower certificates, not proved generic upper
bounds or an all-s formula. For s=4,5 the sampled responses already require
only about 0.02273 and 0.08727, respectively, to pay their exact gate
deficits. Thus these tested members do not improve the supplied obstruction.

If the pattern τ=35s² were exact for all s, its asymptotic necessary ratio
would be 4/11. That conditional observation is not used as a theorem. The
odd-form amplification is a substantially stronger proved family.

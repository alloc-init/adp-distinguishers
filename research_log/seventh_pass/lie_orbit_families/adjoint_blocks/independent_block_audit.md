# Independent audit of the adjoint two-dimensional block bounds

Audited by the Lie-family agent, independently of the block-screen author.

The decomposition and local profiles are valid lower bounds for the full
adjoint family, for every nonzero marked coefficient tensor. The finite
screen is a sufficient-response test; a surviving row does not establish
a counterexample.

## The block decomposition

Write the defining module as `W_1 + ... + W_k + Z`, with `dim W_i=2`
and `dim Z=e in {0,1}`, so `n=2k+e`. Restrict the mask Lie algebra to
the block diagonal `sl2^k`. The adjoint module decomposes as follows:

- `k` copies of the three-dimensional adjoint module;
- `k(k-1)` ordered off-diagonal modules `Hom(W_i,W_j)`, each of dimension
  four and carrying the full standard `so4=sl2+sl2` coefficient space;
- `2ek` copies of the two-dimensional standard `sl2` module;
- `k+e-1` trivial modules.

Put the marked minimal nilpotent in the first two-dimensional block.
It acts nontrivially on the first adjoint block, on the `2(k-1)` ordered
four-dimensional blocks incident to that block, and on `2e` standard
two-dimensional blocks. This gives exactly the scalar, gate and padding
sums in `block_screen.py`. The trivial summands contribute zero. Although
different summands share mask coefficients, each required rank condition
defines a nonempty open set in the common mask parameter space. Their
finite intersection is nonempty, so generic ranks can be added. This
argument can be made over the algebraic closure; the determinant degrees
are also far below the stipulated finite field size.

One subtle identification is sound: the action of a minimal nilpotent
on a four-dimensional off-diagonal module is nilpotent of rank two,
whereas the matrix used in `skew4_gate.py` is an ordinary decomposable
skew matrix. Multiplication by the invariant nondegenerate symmetric
form identifies the `so4` coefficient space with all alternating
matrices. This is a left/right matrix-space equivalence. Congruence then
identifies every nonzero rank-two alternating mark with the mark used by
the script. Conjugacy of the original nilpotent and that skew matrix is
neither asserted nor needed.

## Scope of the marked-point degeneration

For any nonzero tensor in `F^m tensor sl_n`, an outer linear change of
basis followed by a one-parameter projection gives `e_0 tensor X` with
`X` nonzero. Since `char(F)>n`, a nonzero traceless `X` is nonscalar.
Conjugate it so its `(1,n)` entry is nonzero. A strictly ordered diagonal
torus, followed by an overall scalar rescaling, projects it to the
unique highest matrix entry `E_(1,n)`. These changes preserve the full
coefficient space. The generic mask gate rank is lower semicontinuous
under this degeneration, so the computed minimal-nilpotent gate is a
lower bound for every nonzero mark. This proves the claimed scope for
arbitrary actual spanning curves, not only for the displayed orbit
curve.

## Local scalar and gate checks

The `skew4_gate.py` matrix is the intended triangular gate: source side
zero only contributes the mark to target side zero; source side one
contributes the mark to target side one and all six skew masks to target
side zero. Its conserved weight is minus the sum of active exterior
pair weights, with a minus sign for a source defining-module coordinate
and a plus sign for a target coordinate. Thus no entries have been lost
by the weight decomposition.

The exact gate profile is

```
[6,40,110,152,110,40,6,0].
```

I independently built the six-direction scalar map in the same exterior
coordinates, without using this gate profile. Rational elimination gives

```
[4,24,60,60,24,4,0],
```

agreeing with the scalar profile hard-coded in the screen. Its nonzero
rational elimination pivots have numerator at most three and denominator
at most two. The gate computation has the same pivot bounds. Their
eliminations therefore transfer to every prime greater than three.
Convolution with the unused outer exterior variables gives the stated
bounds whenever the number of outer directions is sufficient.

The local `sl2` gate and three-direction scalar profiles imported from
the parent directory have separate elementary proofs in its README.
The lower padding bound `Q4 >= 2 Q2` follows by restricting `so4` to
one of its two `sl2` factors: its standard four-dimensional module is
two copies of the standard two-dimensional module.

## Finite arithmetic

The loop restriction `m(n^2-1)<=30000` follows from the integer square
root bound, and the matrix-size test uses exact integers. The universal
padding lower bound is rounded upward correctly by
`6*N - (7*(N-scalar))//36`. The sufficient-response inequality is tested
using exact rational arithmetic and the deliberately slightly smaller
target `124437/100000`; consequently, an excluded row is also excluded
at the stated barrier near `1.244374632`.

## The odd-dimensional improvement

The independently reproduced full `sl3` marked gate profile is

```
[12,103,391,843,1086,843,391,103,12,0].
```

The script constructs the six root matrices and two simple diagonal
matrices explicitly, verifies their commutator coordinates, and checks
the conserved weights entry by entry. Exact rational elimination on
grades zero through four agrees with the saved certificate; the largest
pivot numerator is 18. Exterior duality, the nondegenerate trace form
on `sl3`, and interchange of the two triangular gate sides give the
reflected grades. The trace form is nondegenerate in the stipulated
characteristic. This proves the displayed profile in that range.

For odd `n=2k+1`, combine the marked two-dimensional defining block and
the one-dimensional leftover into a three-dimensional block. Its full
adjoint gate contribution is `g8`. Each of the `2(k-1)` incident
`Hom(F^3,F^2)` or reverse blocks has gate at least `g4+s2`: restrict
`sl3` back to the marked `sl2` on `F^2+F`. Thus the larger block diagonal
mask space preserves every other previously used gate contribution and
replaces `g3+2g2` with `g8`. The increment in the screen is correct.

## The new five-color padding certificate

Let `F` have dimension five, `E` have basis `e_(i,c)` for `i=E,H,F`
and `c=0,...,4`, and let `V` be the standard two-dimensional `sl2`
module. The canonical padded coefficient map is

```
Λ²F ⊗ Λ^j E ⊗ V  ->  Λ³F ⊗ Λ^(j+1) E ⊗ V,
sum_(i,c) (f_c wedge) ⊗ (e_(i,c) wedge) ⊗ pi(i).
```

The five conserved weights count the padding occupancy of each color
minus its outer occupancy. A sixth weight is the sum of the outer
weights `(-2,0,2)` and the defining-module weight. Simultaneous color
permutations and the `sl2` Weyl involution identify blocks by
`(sorted(color_weights), abs(sl2_weight))`, using signed changes of
basis. This explains the orbit reduction in `sl2_five_color.py`.

The resulting certified local rank lower profile is

```
[20,300,2100,9100,27300,60060,98700,108440,
 98700,60060,27300,9100,2100,300,20,0].
```

Grades zero through six are exact: the script performs rational
elimination on every weight orbit, with all nonzero pivot numerators
below `2^52`. All denominators introduced are products of earlier
nonzero pivots, so the elimination transfers to every prime above
`2^250`. Grade seven is intentionally only a lower bound. For each
weight orbit, independent columns modulo 1009 exhibit a nonzero integer
minor; the product of their squared column norms is below `2^500`.
Hadamard's bound therefore makes its nonzero absolute determinant less
than `2^250`, so that same minor survives every stipulated characteristic.
The unproved modular middle rank `119040` is not used. Exterior duality
in dimensions five and fifteen and self-duality of the standard `sl2`
module give the reflected grades.

For `m>=15`, convolve this profile with `binom(m-15,p-j)`. Its maximum
with the existing `2*t_p` bound is a certified `Q2`; set `Q4=2*Q2` by
the restriction explained above. A separate exact-rational calculation
using this profile and the saved gate rows gives zero surviving pairs
among all 960 capped `(p,n)` with `p>=2`. Its largest sufficient ratio is

```
291549796097 / 403623974952 = 0.7223302236485626
```

at `(p,n)=(30,7)`. The screen author is responsible for integrating this
certificate into the final reproducible screen and its narrative.

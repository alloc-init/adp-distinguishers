# Independent audit of the amplified two-form exclusion

2 November 2026. Independently reviewed the construction, gate bound,
Boolean padding decomposition, field transfer and complete finite screen.
The claimed exclusion is valid for the full coefficient spaces and all
their actual spanning curves under the two stated caps.

## Coefficient space, marks and nc rank

For `n=2a+2`, wedge multiplication by a two-form maps `Λ^a V` to the
equally dimensional `Λ^(a+2) V`. The coefficient map from `Λ²V` is
injective: in alternating normal form a nonzero first pair contributes a
nonzero coefficient when applied to a monomial avoiding that pair.
No other normal-form pair produces that same target monomial. Thus the
full amplified coefficient dimension is exactly `(2p+1)binom(n,2)`.

Multiplication by a nondegenerate symplectic form is an isomorphism at
these two middle exterior degrees. This follows directly from the
Boolean middle blocks described below; their raising coefficients are
nonzero integers at most `a+1`. Tensor an invertible blowup of the central
Koszul space with this invertible factor coefficient. The result is an
allowed invertible blowup of the amplified space, proving full nc rank
`N=binom(2p+1,p)binom(2a+2,a)` without requiring a general positive-
characteristic representation theorem.

Every nonzero marked coefficient tensor first degenerates under the
outer linear group to a pure tensor with a nonzero two-form. Alternating
normal form and diagonal scaling then retain a single nonzero pair.
All these operations preserve the full coefficient space up to source
and target changes. The generic-mask gate rank cannot increase in this
limit. Consequently, it suffices to treat the pure decomposable mark,
whose factor rank is `r=binom(2a,a)`.

The interpolation curve in the README spans the full two-form space:
its values at the chosen distinct points are the basis two-forms, and
every value is a linear combination of its formal coefficients. The
separated outer exponents give the claimed product coefficient span
and degree bound. A degree-at-most-29999 spanning curve necessarily has
coefficient dimension at most 30000, regardless of whether this
particular interpolation construction meets that degree bound. Thus
screening the larger dimension-capped set is a valid exclusion strategy.

## Direct verification of the gate bound

Choose two independent outer vectors `e_0,e_1`. Put the mark on `e_0`
with factor matrix `B` of rank r, and use the mask on `e_1` with an
invertible factor coefficient A. Split the outer space into these two
vectors and a complementary `(2p-1)`-dimensional space.

On active exterior degree zero, the triangular gate sends factor
vectors `(x,y)` to upper components `(Bx,Ay)` and lower component `By`.
Since A is invertible, this block has rank `L+r`. On active degree one,
the upper output is unrestricted through A, while the independent lower
output has rank r; this block also has rank `L+r`. Active degree two
contributes zero. The multiplicities of the two nonzero blocks sum to

```
binom(2p-1,p)+binom(2p-1,p-1)=binom(2p,p).
```

Therefore `G=binom(2p,p)(L+r)` is a valid lower bound, exactly as in the
screen. The distinct outer mask vector is essential to this argument;
no assertion about `B A^(-1) B` is needed.

## Boolean occupancy identification and Catalan gain

Use `a+1` symplectic pairs and restrict coefficients to their pair wedges.
Each pair operator has even degree, so all pair operators commute, with
no unaccounted exterior sign. Fix the singly occupied pairs and the
selected coordinate in each. The remaining k active pairs can be empty
or doubly occupied. Source degree a forces exactly `(k-1)/2` double
pairs, hence k is odd. The resulting map is the ordinary Boolean middle
map on k sites. Its multiplicity is

```
binom(a+1,k) 2^(a+1-k).
```

Summing its source dimensions gives `binom(2a+2,a)`. This also follows
by taking the coefficient of `z^a` in
`(1+2z+z²)^(a+1)=(1+z)^(2a+2)`.

The sixth-pass three-active-site argument applies to this identical
commuting square-zero Boolean representation. With k=2h+1, the spectator
factor has primitive middle multiplicity

```
binom(2h-2,h-1)-binom(2h-2,h-2)=Cat_(h-1).
```

It therefore contributes the stated improvement
`Cat_(h-1)(X3-3tp)` over the baseline. Twenty independent outer vectors
suffice, so the screen correctly uses this gain only when `m>=20`.
There is no need for all site/color vectors to be independent.
The baseline remains valid for every m by giving all pair sites the
same coefficient tuple. Multiplicity-weighted summation gives exactly
the screen's `W_a`, including its Catalan index and denominator.

Shared mask coefficients do not invalidate the sum. Each occupancy
block supplies a nonzero minor polynomial in the common allowed mask
variables. Their product is nonzero and has total degree at most 10N.
This is less than `2^68`, far below the field size, so a simultaneous
nonzero evaluation exists even over the stipulated finite field.

## Characteristic transfer

The only reused nontrivial local rank certificate is the retained
three-site profile with middle lower entry 169079. Its metadata records
exact rational pivots of at most 28 bits in the other needed grades,
and a squared Hadamard bound below `2^500` for the middle-grade minor.
The independent check verifies both metadata inequalities. These are
valid rank lower certificates over every prime greater than `2^250`;
no experimental modular upper rank enters the proof. The Boolean
Lefschetz splittings divide only by small integers bounded by their
number of sites, and all exterior degrees in the finite range are
negligible compared with the characteristic.

## Independent finite calculation

`independent_checks.py` enumerates all capped pairs without using the
screen's early-exit loop. It derives each Catalan multiplicity as a
difference of binomial coefficients rather than using the screen's
division formula, recomputes every integer gate and padding bound, and
compares all saved rows exactly. It also verifies the monotone cutoff
bounds `4 binom(67,33)>2^64` and `3 binom(66,32)>2^64`, which cover all
omitted p and a values.

All **527** rows reproduce, all have padding lower bound greater than
6N, and none survives the barrier test. The largest sufficient ratio is

```
118842829312130/113134090416547 = 1.0504599354143749...
```

at `(p,a)=(17,16)`, agreeing with the main result. The 466 rows whose
displayed interpolation curve is already short enough have a smaller
maximum `1247393268275/1230431215388=1.0137854539732651...`, at `(19,13)`.
That smaller number describes only this explicit-curve subset; the
larger uniform bound is the proper statement covering every possible
short spanning curve.

Reproduce the audit with:

```
python3 research_log/seventh_pass/even_wedge_amplification/independent_checks.py
```

No large matrix computation is needed. The exclusion does not extend
automatically to proper coefficient restrictions that discard the
diagonal pair masks or change the allowed marked-point degeneration.

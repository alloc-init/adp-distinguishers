# Independent audit of the derivative-Hankel closure

2 November 2026. Reviewed `README.md`, both local matrix generators, the
shared sparse modular and rational eliminators, the saved local profiles,
and `closure_scan.py`. The proof, characteristic transfer, arithmetic,
and all-curve scope pass the audit. No large local calculation was repeated.

## Coefficient map and signs

The size-three derivative-Hankel factor has three independent off-diagonal
coefficient directions, with nonzero weights 1, 2, 1. In characteristic
different from two it is the full alternating matrix space, identified
with `K_(1;3)` after a fixed volume-form identification. Rescaling the
middle coefficient changes its basis, not its matrix space.

The padding map is the ordinary tensor sum

\[
\sum_{i,c}(f_c\wedge-)\otimes(e_{i,c}\wedge-)\otimes(g_i\wedge-).
\]

For subset bases, its sign is the product of the insertion signs in all
three factors. The code includes exactly these three signs. The last
factor is not the commuting Boolean replacement operator of the paired
family. No additional sign depending on i or c comes from taking the
ordinary tensor product of these linear maps.

For a fixed input, the output padding subset determines c and the output
third-factor subset determines i. Hence two summands cannot contribute
to the same matrix entry; the dictionary assignment in the generators
does not discard an additive collision.

## Weights, permutation orbits, and transposition

Adding the `(i,c)` entry increments both the outer site count and the
third-factor occupancy at i. It also increments both padding occupancy
and outer color count at c. Thus the stated delta and kappa weights are
conserved. Independent permutations of the three sites and five colors
act on all affected exterior bases by signed permutations. They preserve
the entire operator and act independently on the two weight lists.
Sorting each list is therefore a valid orbit key, with identical ranks
and column norms throughout each cached orbit.

For the small cyclic mask, every entry changes the weight by
`c-(c+i)+i=0` modulo the outer dimension. Its weight decomposition is
valid even when `c+i` wraps modulo five. In seven dimensions no wrapping
occurs, and the same fixed signs are used at every outer degree.

Exterior perfect pairings transpose insertion on degrees `j -> j+1` in
dimension 15 to insertion on degrees `14-j -> 15-j`. The other two
factors are already at their paired middle degrees. The resulting signs
depend only on these degrees, not on i or c. This proves the profile
symmetry used to infer grades eight through fourteen.

## Characteristic-transfer logic

The sparse modular eliminator retains a prefix of columns independent
modulo 1009. Therefore some corresponding integer square minor is
nonzero. The product of the squared norms of the retained *original*
columns bounds its squared absolute determinant, even though the proof
does not explicitly store the chosen row subset. A product strictly
below `2^500` gives a nonzero integer minor of absolute value below
`2^250`, and hence a valid lower rank in every prime characteristic above
`2^250`. Full observed modular ranks are not used when their retained
prefix has smaller certified rank.

The grade-six upgrade uses exact rational row operations. Every division
is by a recorded nonzero pivot; reduced pivot numerators are at most 27
in absolute value. Induction on the operations shows that every possible
denominator prime comes from a preceding pivot numerator. Thus the same
elimination is valid in primes greater than 27. The code checks equality
of this rational rank with its modular rank. The claimed 132510 is the
sum over the weight blocks, including the valid orbit multiplicities.

The saved grade-six computation was inspected rather than repeated.
The field-uniform proof is its exact elimination certificate and the
reviewed algorithm, not an inference from the other modular samples.

## Independent small matrix checks

An independent dense construction used Kronecker products of exterior
insertion matrices, bypassing both new weight-block generators. At the
different prime 65521 it reproduced:

| Outer dimension | Outer degree | Matrix shape | Rank |
|---:|---:|:---|---:|
| 5 | 2 | 300 by 300 | 270 |
| 7 | 0 | 210 by 30 | 30 |
| 7 | 1 | 630 by 210 | 205 |
| 15 | 0 | 450 by 30 | 30 |

These are consistency checks on the actual tensor maps and signs. They
do not replace the preceding field-uniform minor and rational arguments.
The existing NumPy environment was used; no dependency was installed.

## Global ranks, arithmetic, and all curves

The scalar profile `[3,9,3,0]` follows from putting the generic rank-three
coefficient array in standard form. Its middle block is trace minus
transpose on three-by-three matrices, invertible in characteristic
different from two. Thus the scalar convolution is exact.

The consecutive-index degeneration produces independent blocks of sizes
three and `N-3`. The even block contains an invertible scalar factor, so
the padding lower ranks add to `q_p+(N-3)t_p`. The separate six-direction
scalar lower bound applies for `p>=3,N>=5`. These are lower certificates
for different generic ranks and need not come from one mask.

For every actual spanning curve, the previously proved theorem gives
`gamma>=rho+1`. Dropping the additive one proves the inequality used here.
Consequently no curve mark has to survive the coefficient-space
degeneration, and no homogeneous orbit assumption about the actual curve
is needed.

Independent exact rational arithmetic reproduced all core ratios for
`p=2,...,32`. The largest is

\[
\frac{492890248}{409261419}=1.2043408567666625\ldots
\quad\text{at }p=32,N=3.
\]

For `p>=3,N>=5`, the denominator is positive, and the sufficient ratio
is monotone in N with derivative of the same sign as `q_p-3t_p`.
Checking N=5 and the infinite endpoint independently bounds that entire
range by

\[
\frac{4960}{4253}=1.1662355984011286\ldots.
\]

The README's `5456/4651` is a valid slightly looser bound. The only
negative differences are the stated `-68,-370` for p=5,6. For p=2 the
separate block calculation gives `(16N-24)/(40N-30)<2/5`. The existing
p=1 and even-factor certificates have sufficient ratios smaller than
the core maximum and padding lower rank at least six times nc rank,
so they remain valid at the larger claimed constant.

Finally `3 binom(67,33)>2^64`, while `3 binom(65,32)<=2^64`; hence no
outer parameter above 32 can occur with N>=3. All uses of small-integer
Lefschetz or nonzero derivative coefficients are valid because the
factor dimensions are below `2^64`, far below the stipulated prime.

# Classical and skew families beyond the practical caps

This file accompanies `classical_large_scale.py/json`. It extends proved
response formulas along **explicit parameter paths**, with characteristic
zero (or a sufficiently large characteristic at each scale). It does not
extrapolate a finite scan's maximum or assert generic-rank equalities.
The extractor uses only exact rational arithmetic and logarithmic dimension
estimates, and takes less than a second.

## Six fixed-factor amplification paths

Let `m=2p+1`, `d_p=binom(m,p)`, and let `L` be the fixed factor size.
Every tester in these paths is square, with full nc rank and matrix side
`N=L d_p`. We use `p=8,12,16,24,32,48,64,96,128,256,512,1024,4096,16384,65536,262144,1048576`.
These are a sampling of a proved formula, not a finite optimized frontier.

| Family / fixed factor | Curve degree or degree bound | Limit of proved lower bound | Limit of proved sufficient upper bound |
| --- | --- | --- | --- |
| Fundamental `sl_2`, `L=2` | `3m−1`, exact | `1/8` | `4096/15123 ≈ 0.270846` |
| Adjoint `sl_7`, `L=48` | `48m−1`, exact | Unknown nontrivial bound | `259072/318311 ≈ 0.813895` |
| Derivative-Hankel factor size five | `7m−1`, exact | Unknown nontrivial bound | `20480/16467 ≈ 1.24369952` |
| Clifford middle form `n=q=3`, equivalent to `Sym_4` | `13m−1`, exact | Unknown nontrivial bound | `10/7 ≈ 1.428571` |
| Jordan multiplication on `Sym_7`, `L=28` | `≤3(28m−1)` | Unknown nontrivial bound | `75/49 ≈ 1.530612` |
| Overlap-skew factor size thirteen (`n=6`) | `13m−1`, exact | Unknown nontrivial bound | `292352/197023 ≈ 1.483847` |

The table gives limits **of the bounds**, not exact limits of the actual
forced ratio. In particular, a sufficient bound that rises above the
historical `1.24437` comparison does not show that the family requires a
ratio above it. Only the `sl_2` path currently has a nontrivial two-sided
interval in this selection.

All these fixed-factor paths have `log2 N = 2p − (1/2)log2 p + O(1)` and
`D=Theta(p)`. Their horizontal coordinates therefore remain meaningful
far past `2^64`; no large matrix is constructed.

## Why the limit computations are rigorous

For a local rank profile `R_j` using `t` active outer directions, divide
its spectator convolution by the central size:

    binom(2p+1−t,p−j) / binom(2p+1,p)
      = (p)_j (p+1)_(t−j) / (2p+1)_t
      -> 2^(−t),

where `(x)_j` is a falling factorial. Thus the normalized local profile
limit is `sum_j R_j / 2^t`. These are exact rational formulas at every
sampled parameter; the limiting substitution is applied to fixed finite
profiles. Finite maxima in block partitions become maxima of finitely
many convergent rational expressions.

The common exact two-Koszul padding formula is

    x_p = 5(p+1)(11p²−20p+6) / ((2p+1)(2p−1)(2p−3)) -> 55/8.

For `L=2`, the actual nilpotent-curve gate obeys the exact formula

    gamma/(L d_p) = 1+1/(2p+1) − (p²−1)/(L(4p²−1)) -> 7/8.

The dimension upper bound `tau<=10L d_p` therefore supplies the lower
threshold bound tending to `1/8`. The upper threshold uses the stronger
fundamental five-color padding certificate described next.

## Stronger characteristic-zero witnesses now become available

The earlier practical bounds deliberately truncated some retained modular
ranks to certify survival at **every prime greater than `2^250`** by an
explicit determinant-size bound. That truncation is unnecessary for the
current characteristic-zero comparison: a nonzero minor modulo the
recorded prime is a nonzero integer minor, hence remains nonzero over Q.
The following are still **lower rank bounds**, not generic equalities.

- The alternating-core middle rank increases from the retained uniform
  bound `151219` to the modular witness `154900`; grade five increases
  from `82215` to `83265`. Exterior duality gives the reflected grades.
  The sum of the resulting fifteen-direction profile is `697150`, hence
  `q_3/d_p -> 348575/16384`.
- The fundamental `sl_2` padding middle rank increases from the retained
  uniform bound `108440` to the modular witness `119040`. Its profile sum
  becomes `514200`, hence `q_2/d_p -> 64275/4096`.

These ranks are retained in
[the alternating-core certificate](../../pass_006/derivative_hankel/odd_local_profile.json)
and [the fundamental `sl_2` certificate](../../pass_007/lie_orbit_families/adjoint_blocks/sl2_five_color.json).
The latter's construction and truncation are explained in
[the adjoint block proof](../../pass_007/lie_orbit_families/adjoint_blocks/README.md).
No fresh rank experiment was run. The new data are explicitly labeled
characteristic zero; the old practical tables remain unchanged.

This refinement matters: the fixed size-five derivative-Hankel sufficient
limit falls from `204800/158889 ≈ 1.28895` under the old uniform profile
to `20480/16467 ≈ 1.24370`, slightly below the historical comparison.
The `sl_2` fundamental sufficient limit improves from the elementary
invertible-factor value `4/7` to `4096/15123`. The intermediate uniform
five-color bound would give `2048/6899`.

## Dependence on the parameter path

The size-five derivative-Hankel statement is **not a theorem about all
factor sizes**. For any fixed odd factor size `L>=5`, the same scalar/core
padding method has sufficient limit

    U_DH(L)=20480 L / (14336 L+10655) -> 10/7 as L->infinity.

At `L=7` this limit is already above `1.24437`. Thus a favorable fixed
small factor does not settle the joint-growth family.

Likewise the Jordan block method at a fixed `n>=6` has limiting upper
threshold

    10/7 + (y+z)/(7L),
    L=n(n+1)/2, n=3k+r,
    y=k+1_(r>0), z=6k+(0,5,9)_r.

It tends to `10/7` as `n` also grows. Different paths must be stated
explicitly before comparing or conjecturing a family-wide envelope.

## Existing Hankel and Sylvester conjectures, extended in scale

The additional two series extend the already-recorded simple ansatz,
without promoting it to a theorem:

| Family | Proven exact gate / size | Padding ansatz | Proven lower-bound limit | Conjectured actual limit |
| --- | --- | --- | --- | --- |
| Symmetric-source Hankel | `N=a(2a−1)`, `gamma=(3a²+3a−2)/2` | `tau=5a(7a−5)/2` | `1/4` | `4/11` |
| Bigraded Sylvester | `N=4s²`, `gamma=3s²+4s−1` | `tau=35s²` | `1/4` | `4/11` |

The lower bound follows from `tau<=10N`. At retained small parameters,
modular nonzero minors give upper thresholds equal to the ansatz prediction;
that coincidence does **not** prove equality. At larger parameters only
lower bounds and conjectural marks are included. The highest parameters
are `a=s=10^12`, well beyond the earlier caps.

The respective explicit curve degrees remain `3a−3` and `4s²−1`. See
[Hankel construction](../../pass_003/symmetric_hankel/family.md),
[Hankel nc-rank proof](../../pass_003/symmetric_hankel/full_nc_recoupling.md),
and [Sylvester construction](../../pass_003/bigraded_sylvester/family.md).

## What a sharper theorem would need

- For the fixed classical/skew factors, determine the **actual canonical
  padding ranks**, and where relevant the actual marked-gate profile,
  instead of retaining only a small-block lower certificate.
- Prove a generic padding formula for Hankel/Sylvester before treating
  `4/11` as an actual limiting threshold.
- Separate fixed-factor limits from joint-growth limits. Improving a
  sufficient bound from above the comparison value is an exclusion route;
  a candidate obstruction still needs upper response bounds that give a
  large **necessary** threshold.

The exact fractions in the JSON, rather than rounded prose decimals, are
authoritative. Dimension errors apply to `log2_dimension_decimal` before
conversion to the plotting float.

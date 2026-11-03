# Large-scale limits and finite paths

This presentation supplement uses characteristic zero, or fields whose
characteristic and size grow sufficiently fast with all construction scales,
as the user requested. The numerical caps are reference lines only.
No matrix rank experiments were run. `large_scale_limits.py` recomputes the
finite coordinates and response bounds from the retained exact formulas.

There are four distinct kinds of assertions:

1. Exact finite thresholds for exterior row stacks.
2. Proved finite lower thresholds for symmetric row stacks.
3. Proved finite lower **and upper** thresholds converging to the exact
   unamplified odd-form limits.
4. Proved finite lower **and upper** thresholds on one explicit amplified
   path. A direct deduction from the existing estimates proves the actual
   threshold's growth on this path; fixed-parameter amplified gate equality
   is still not asserted.

The JSON separates finite records (with size and degree coordinates) from
`limit_curves`. A point after an inner limit is not assigned a finite matrix
size or curve degree. `fixed_ray_limits` gives the interpretation for each
finite ray.

## Exterior and symmetric row stacks

For exterior stacks, hold `s` in `{8,32,128}` fixed and let `p` grow:

- `n=s(p+1)+p`, `N=C(n,p+1)`, exact spanning-curve degree `D=sn−1`.
- `rho=N−C(n−s,p+1)`, `r=C(n−1,p)`, exact gate `G=rho+r`.
- The actual padding is `tau=10N−[z^(p+1)]kappa_s(z)(1+z)^(n−5s)`.
  The coefficients of `kappa_s` are the actual cross-Casimir cokernel in
  [the row-Casimir proof](../../pass_005/new_group_families/row_casimir_exact.md).

All finite plotted lower and upper endpoints are equal. For fixed `s`,
put `A_s=(s/(s+1))^(5s) kappa_s(1/s)`. The exact threshold limit is

`4[(s/(s+1))^s−1/(s+1)] / (4−A_s)`.

Only **after** this inner limit does `s→infinity` give `c0≈1.244374632`.

For symmetric stacks, hold the same three `s` values fixed and let `d`
grow. The [symmetric-family theorem](../../pass_001/koszul_families/symmetric_family.md)
gives `m=(s−1)d+s`, `N=C(m+d,d+1)`, `D=sm−1`, and exact gate
`G=N+N/s−C(m−s+d,d+1)`. Its padding estimate is an upper bound,
so only a **lower threshold** is plotted. The seven-term numerator in that
note gives a fast exact evaluation of the certified cokernel coefficient;
no general equality with the full cokernel is assumed.

At fixed `s`, this certificate tends to

`4[(1−1/s)^s−1/s] / (4−B_s)`,

where `B_s=(1−1/s)^(3s−6) N_s(1/s)`. Then `s→infinity` gives the
same `c0`. This is the limit of a certificate, not a proved exact actual
symmetric-family threshold.

## Odd forms: finite intervals that converge to the exact limit

Let `q` be odd, `n=2a+q`, `N=C(n,a)`, and let the decomposable curve have
rank `r=C(2a,a)` and degree at most `D=n^q−1`. Put

- `R=r/N=product_(j=1)^q (a+j)/(2a+j)`;
- `C1=C(n,a−q)/N=product_(i=0)^(q−1) (a−i)/(a+q+i+1)`;
- `eta=60q²/a`.

The original odd-form kernel argument gives

`G_upper=1−C1/2+R`.

The subset-diagonal gate proof in
[the exact-limit note](../../pass_004/rectangular_sectors/exact_limit.md),
Section 3, gives the finite lower bound

`G_lower=2R + (1/2) sum_(t=1)^(q−1) C(q,t) R J_(max(t,q−t))`,

where `J_h=product_(i=0)^(h−1) (a−i)/(a+i+1)`.
The same note's finite free-module sandwich, with five generators and
canonical padding rank `55/8`, gives

`T_lower=(1−eta)55/8`,

`T_upper=55/8+(25/8)eta`.

Whenever `T_lower>6`, these give a rigorous interval

`4(1−G_upper)/(T_upper−6) <= c_* <= 4(1−G_lower)/(T_lower−6)`.

Every sampled entry has `G_upper<1` and `T_lower>6`. The ray choices are
`a=q² M`, with `M` increasing from 1,000 to 10^12, for `q=3,5,9`.
Both endpoints converge to

`c_q=16/7−2^(5−q)/7`.

Thus the three exact limits are `12/7`, `15/7`, and `255/112`, and the
subsequent `q→infinity` limit is `16/7`. These are actual threshold limits,
not only limits of a one-sided certificate. The finite intervals above
are a quantitative restatement of the retained proofs.

## Amplification: a finite path with proved asymptotic growth

This is a **new direct consequence of the existing finite estimates**, not
an assumption about the unknown exact gate at fixed `(p,q)`.

Let `m=2p+1`, `delta=C(m,p)/2^m`, and let `theta_p` be the exact canonical
padding response from the GL6 cohomology calculation. The retained theorem
proves `theta_p=6+4/p+O(p^−2)` and `delta~1/sqrt(pi p)`.
Use the central-Koszul amplification of the odd `q`-form tester, with

`N=C(m,p) C(2a+q,a)`,

`D=m(2a+q)^q−1` (an explicit degree upper bound),

`R=[(p+1)/m] product_(j=1)^q (a+j)/(2a+j)`.

Write `eta_s=2s(s+1)q²/a`. The finite sandwiches in
[the exact-limit note](../../pass_004/rectangular_sectors/exact_limit.md)
and [the amplifier bounds](../../pass_003/odd_wedge_amplification/finite_amplifier_bounds.md)
combine as follows:

`G_upper=1−(1−eta_m)delta+R`,

`G_lower=(1−eta_m)(1−delta)`,

`T_upper=theta_p+(10−theta_p)eta_(5m)`,

`T_lower=(1−eta_(5m))theta_p`.

The only gate input newly made explicit here is **gamma>=rho**: the generic
mask `Y` is literally the top-right submatrix of the triangular gate. The
scalar free-module lower bound then proves `G_lower`. This does not claim
`gamma=rho+r`.

Again, if `G_upper<1` and `T_lower>6`, the two threshold endpoints are

`L=4(1−G_upper)/(T_upper−6)`,

`U=4(1−G_lower)/(T_lower−6)`.

Take, for every `p>=4`,

`q = least odd integer >= log2(p)`,

`a = 10^4 (2p+1)^4 q²`.

Then `q=log2(p)+O(1)`, `R=O(1/p)`, and
`eta_m, eta_(5m)=O(p^−2)`. Therefore

- `1−G_upper = delta−O(1/p)`;
- `1−G_lower = delta+O(p^−2)`;
- both `T_upper−6` and `T_lower−6` equal `4/p+O(p^−2)`.

The interval squeezes the **actual finite tester threshold**:

`L ~ c_* ~ U ~ sqrt(p/pi)` as `p→infinity` along this path.

This proves an explicit growth law after allowing the odd degree to grow
with `p`. It leaves the exact gate limit at fixed `(p,q)` open. The guide
`sqrt(p/pi)` is not itself asserted to bound an individual finite point;
its record field is marked `asymptotic_guide_is_bound=false`.

For this deliberately conservative realization,

`log2 N ~ 2a = 2·10^4 (2p+1)^4 q²`,

`log2 D = (4+o(1))(log2 p)^2`.

Equivalently `log2(c_*)/sqrt(log2 D)→1/4` for this chosen degree budget.
These are construction costs, not lower bounds on the degree or matrix
size needed for a given ratio. Reducing those costs is a separate problem.
The field is allowed to grow as stipulated by the user.

## Exact ordered-limit amplifier profile

The output also records `4delta_p/(theta_p−6)`. This is an exact
**ordered-limit envelope threshold**: first take the `a→infinity`
liminf/limsup envelopes for each fixed `(p,q)`, then `q→infinity` at fixed
`p`. Both envelopes converge to the displayed value; existence of an
exact fixed-`(p,q)` gate limit is not assumed. Indeed the same inequalities
`rho<=gamma<=rho+r` squeeze both gate endpoints after `r/N→0`.
Finally `p→infinity` gives the same square-root growth. These dimensionless
points belong on an axis labelled `p` after the inner limits, not on a
finite dimension axis.

## Numerical and provenance details

Stack calculations use exact integers/fractions. Odd-form and amplifier
response bounds use exact short rational products; enormous ambient
binomial coefficients are not constructed. Logarithmic matrix coordinates
use a 100-digit Stirling expansion with `1/(12n)` and a rigorous remainder
bound on the stored decimal string. Float coordinates are rendering values.
The canonical `theta_p` values use the existing exact five-by-five moment
determinant, whose calibration at `p=4096` took about 0.15 seconds.

# Sources and interpretation of obstruction/conjecture plot data

`extract_obstruction_data.py` builds `obstruction_data.json` from retained
certificates and elementary formulas, without constructing matrices or
sampling ranks. It runs in well under one second. Source paths in the JSON
are relative to the repository root.

The ordinate is the required local ratio `c=g/k`, not a rank. A proved
**lower** bound on the ordinate uses upper bounds on the gate and padding;
a proved **upper** bound uses lower response bounds. Every record matches
all responses, curve, and dimensions at the **same parameter**. An absent
bound is `null`, not zero. No asymptotic value is assigned finite coordinates.

The horizontal size is the maximum matrix side. All records in this file
are square, so it equals their presentation dimension. In the osculating
example it is **not** the proved lower bound on nc rank. The degree field is
an explicit curve degree or construction upper bound, identified by
`degree_kind`; interpolation bounds should not be silently labeled exact
actual degrees. A plot combining these may label the axis “constructed
curve degree / proved upper bound”. The degree and size caps are checked
separately. Large theoretical examples require a separate panel.

## Exact finite concatenated Koszuls

For `s>=2`, `p>=4`, put `n=s(p+1)+p` and

    T_(s,p):(Lambda^p F^n)^s -> Lambda^(p+1) F^n,
    B=binom(n,p+1)=s binom(n,p).

The curve `x_j(t)=t^(nj) sum_(i=0)^(n-1) t^i e_i`, `j=0,...,s-1`,
has **exact degree `sn-1`**, spans all `sn` coefficient directions, and has
rank-one parameter tuple. Its matrix rank is `r=binom(n-1,p)`. The supplied
context gives exact scalar and gate ranks

    rho=B-binom(n-s,p+1),       gamma=rho+r.

These are exterior ideal/passive-map calculations, not extrapolated ranks.
Full nc rank follows from invariance: the source is irreducible for
`GL_n x GL_s`, so the unique largest maximally shrunk subspace would have
to be zero or the entire source; neither has positive shrinkage.

The exact padding theorem in
`pass_005/new_group_families/row_casimir_exact.md` gives

    tau=10B-[z^(p+1)] kappa_s(z)(1+z)^(n-5s),
    kappa_s(z)=sum_(s>=a>=b>=0) d5(a,b) ds(a,b) z^(a+b),
    d5=(a-b+1)(a+3)(a+4)(a+5)(b+2)(b+3)(b+4)/144,
    ds=binom(s,a)binom(s,b)-binom(s,a+1)binom(s,b-1).

Here `n>=5s`. The theorem proves the **actual map rank** in characteristic
zero and every prime `ell>3s+12`: the `DD^transpose` eigenvalues lie in
`0,...,3s+12`, and reduction of the resulting squarefree integer polynomial
preserves rank. Thus these entries apply at the intended large prime,
not merely in characteristic zero. Intersecting rank-open conditions is
also harmless at the selected sizes under the very large field model.

We plot `c=4(B-gamma)/(tau-6B)` as equal lower and upper bounds. The eight
chosen examples span `log2 B` about 11–64. The largest selected value is
`0.88673950618` at `(s,p)=(37,9)`, degree 14,022 and
`B=14,949,526,844,210,984,025`. These are selected efficient finite examples,
**not a theorem optimizing all capped concatenated Koszuls**; in particular
`p<4` is outside this formula's spectator range. The historical `1.24437`
line is a separate iterated-limit benchmark.

## Other practical points

- **Cubic rectangular and isotypic sectors:** retain `b=0` or `b=1` rows at
  ambient `n=9,13,17,21,25` from the cubic-syzygy scan. Coefficients lie in
  `Sym^3 F^n`, dimension `m=binom(n+2,3)`; interpolate `m` pure powers to
  obtain degree at most `3(m-1)`. Necessary certificates range up to
  `0.4835100208` (rectangle) and `0.4812434590` (isotypic).
- **Odd primitive products:** all ten positive certificates in the original
  24-product grid. Each has exact mixed-radix degree
  `product_i(N_i)-1`; the maximum certificate is `0.1386627801` at three
  ambient-22 factors. Later pair-based exclusions affect other rows, not
  these ten positive certificates. Upper thresholds remain unknown here.
- **Cyclic cubics:** positive points at ambient 21 and 23 use interpolation
  degree bounds `3(|H|-1)`. The support matching proves full nc rank;
  full-space upper response bounds remain valid after restriction.
- **Osculating cubic:** ambient 23 has degree exactly 60 and square side
  1,144,066, while nc rank is only bounded below by 1,123,722. The reported
  `0.0247280388` is already computed with this lower nc-rank certificate.

## Theoretical-scale finite points

The ordinary odd-form records reuse the saved integer certificates for
`B=binom(2a+q,a)`. Their horizontal degree bounds are the original
base-`n` curve bounds `n^q-1`; no degree-optimality is claimed. Their
`log2 B` coordinates are computed from exact integer binomials.

Four single-form amplifiers use the smaller audited combinadic-curve
bounds in `finite_amplifier_bounds.json`. The final five-vector amplifier
uses the weighted certificate at `(p,Q,a)=(328,5,38450033479978)`, with
necessary ratio `5.05496730316...`, exact mixed-radix degree below `2^240`,
and `log2 N>3.8e14`. This last family's dimension is

    binom(2p+1,p) binom(2a+1,a)^Q,

not the single-form dimension. The JSON preserves exact dimension formulas
and high-precision log coordinates. It computes logarithms with Stirling's
formula including `1/(12n)`, recording the rigorous remainder bound
`sum_j 1/(360 j^3 ln 2)` and a conservative rounding allowance. The
`log2_dimension_decimal_absolute_error_bound` applies to the decimal string;
conversion to a plotted binary float introduces normal display rounding.

These are finite, proved lower-threshold certificates, not extrapolated
limit values. They are far outside the practical matrix-size cap. Algebraic
generic rank is the intended interpretation; no effective realization of
the enormous matrices over one fixed finite field is asserted.

## Simple ansatz diagnostics: characteristic zero only

These are kept separate from the intended-prime panel. In both families,
full nc rank `N` and exact gate rank `G` are known in characteristic zero.
Since padding is a `10N x 10N` matrix, `tau<=10N` universally, so

    c_required >= (N-G)/N

for the displayed positive-deficit entries. This is the plotted rigorous
lower bound. It does **not** assert that the padding reaches its maximum.

1. **Symmetric-source Hankel.** `N=a(2a-1)`,
   `G=(3a^2+3a-2)/2`, exact curve degree `3a-3` from `z_i=t^i`.
   The conjectural ansatz is `tau=5a(7a-5)/2`, giving
   `c_conj=4(N-G)/(5a(7a-5)/2-6N)`.
   At `a=5,6`, saved modular **lower rank** witnesses give proved upper
   threshold bounds `4/105` and `16/159`, equal to the conjectural values.
   Those minors lift to characteristic zero; they do not establish the
   same bound at every large prime. The ansatz is extrapolated at
   `a=8,12,20,50,100`; the corresponding upper thresholds are left unknown.
2. **Bigraded Sylvester.** `N=4s^2`, `G=3s^2+4s-1`.
   Set `X_ij=t^(i+2s*j)` and `Y_ij=t^(2s^2+i+2s*j)` for
   `0<=i<2s`, `0<=j<s`. These two rank-one blocks span disjoint consecutive
   monomial slots, so the actual curve degree is **exactly `4s^2-1`**.
   The conjecture is `tau=35s^2`, yielding
   `c_conj=4(s^2-4s+1)/(11s^2)`. At `s=4,5`, modular lower padding witnesses
   prove upper thresholds coincident with this conjecture in characteristic
   zero. Extrapolated entries `s=8,12,20,50,80` have no claimed upper bound.

Both ansatz curves tend to `4/11`; this limit is conditional. A small
modular padding rank was never used as a generic upper rank bound. Equal
upper/conjecture markers at sampled parameters should be drawn distinctly
(e.g. hollow diamond around the upper-bound marker) or explained in the
legend, rather than inventing a vertical gap.

## Additional proved characteristic-zero points: symmetric stacks

Six rows from `pass_001/koszul_families/symmetric_finite_results.json` are
appended with family `symmetric_stacks` and panel `char0_proved`. The
retained source explicitly assumes characteristic zero, so these must be
labeled accordingly rather than included as intended-prime theorems.
All six satisfy the numerical degree and matrix-size caps.

For `m=(s-1)d+s`, the square side is
`N=binom(m+d,d+1)=s binom(m+d-1,d)`. The displayed curve
`x_i(t)=t^((i-1)m)(1,t,...,t^(m-1))` has **exact degree `sm-1`**;
its rank is `N/s`. The exact gate is
`G=N+N/s-binom(m-s+d,d+1)`. For `m>=5s`, the source's proved
cokernel lower bound gives a padding upper bound and therefore a necessary
ratio certificate. The extractor recomputes its integer Schur-dimension
sum and exact rational ratio, checking agreement with the stored JSON.
The points are:

| `(s,d)` | Matrix side `N` | Degree | Proved lower threshold |
| --- | ---: | ---: | ---: |
| `(5,5)` | 593775 | 124 | 0.26293375394 |
| `(8,5)` | 12271512 | 343 | 0.47651188094 |
| `(10,6)` | 1198774720 | 639 | 0.57992938055 |
| `(20,6)` | 179593009560 | 2679 | 0.71691093122 |
| `(20,10)` | 1135404219592353060 | 4199 | 0.82256649824 |
| `(50,6)` | 120178087947800 | 17199 | 0.79692970461 |

The decimal lower bounds in this table are rounded down. The JSON retains
exact rational values. No upper threshold or conjectured equality is added:
small active-degree equality checks do not establish the generic response
at these finite parameters. All previously collected records are unchanged.

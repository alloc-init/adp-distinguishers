# Bounds against degree and matrix size

The presentation now leads with theoretical behavior: **389 uncapped finite
parameter choices** on explicit growth paths, in six figures on slides 4–8
and 23. The earlier dataset of 149 choices across 22 families is retained;
its three practical figures appear on slides 11–13.

These figures show the required ratio for the **local tester budget**, using
finite parameter choices with explicit spanning curves. They supplement the
family tables; they are neither an optimization over all parameters nor a
plot of the rank of the assembled ADP tensor. A formal limit without finite
coordinates is stated in the caption or table, not placed at an invented
matrix size.

## Theoretical profiles first

These plots use characteristic zero or characteristic growing sufficiently
fast with scale. Matrix size, degree and field size are uncapped. The
horizontal coordinates refer to the same finite tester on both panels.

| Figure | Proved behavior and remaining question |
| --- | --- |
| [Exterior and symmetric stacks](generated/large_stacks.pdf) | At fixed row counts 8, 32, 128, grow the stage degree. Exterior thresholds are exact; symmetric values are lower certificates. Only a subsequent row-count limit recovers $c_0$. Generic symmetric padding equality remains open. |
| [Odd forms and primitive products](generated/large_odd_profiles.pdf) | Finite lower/upper intervals approach the exact odd-form limits $c_q=16/7-2^{5-q}/7$. A new corollary proves the same limit for $T_d^{\otimes q}$ at fixed odd $q$, even $d\to\infty$; the plotted primitive triples use 64 free sites in their proof. |
| [Amplified growth](generated/large_amplification.pdf) | A specified path has actual threshold $c_*\sim\sqrt{p/\pi}$. Both finite bounds are plotted. The dashed asymptotic guide is not itself a finite bound; fixed-parameter gate equality remains open. |
| [Classical and skew factors](generated/large_classical.pdf) | Fixed factors, growing central Koszul degree. These are limits of one-sided bounds (two-sided for the displayed $\mathfrak{sl}_2$ ray), not asserted actual profiles. |
| [Primitive rows and mixed factors](generated/large_primitive.pdf) | Exact row-stack ray limit $0.9243230571$; matrix-factor sufficient limits $8/7$, $10/7$; mixed-Koszul certificate bracket $[1/6,16/7]$. Above-benchmark upper bounds identify proof gaps. |
| [Hankel/Sylvester conjecture](generated/large_ansatz.pdf) | Proved lower certificates tend to $1/4$; explicit padding ansatz predicts actual limit $4/11$. Four sampled upper witnesses match the ansatz; the all-parameter padding formula remains unproved. |

Derivations, exact parameter paths, construction costs and source references:

- [Stacks, odd forms and amplifier growth](large_scale_limits.md).
- [Classical bounds, stronger characteristic-zero witnesses and ansatz](classical_large_scale.md).
- [Primitive families, new gate lemma and product-limit proof](primitive_large_scale.md).
- [All 389 finite coordinates and bounds](large_scale_points.csv),
  [figure manifest](large_scale_manifest.json).

The two new consequences—the amplified growth law and primitive odd-product
limit—were independently checked against the retained estimates. They do
not assume generic maximal rank on representation multiplicity spaces.
No large matrices or fresh rank experiments were needed.

“Primitive” means the graded quotient representations in
$A=\Lambda(V)/(\omega)$ for a maximal-rank alternating two-form.
Row stacks originate in **passes 005–006**; mixed primitive/Koszul,
primitive/full-matrix and odd primitive products are in **pass 007**.
The [detailed pass map](primitive_large_scale.md) links each construction.

## Practical figures and retained earlier plots

| Figure | What is compared |
| --- | --- |
| [Classical and low-rank factors](generated/classical_bounds.pdf) | Finite upper thresholds, with lower bounds where available. |
| [Koszul and primitive factors](generated/quotient_bounds.pdf) | Exact finite thresholds alongside genuine intervals for paired families. |
| [Open practical sources](generated/candidate_bounds.pdf) | Current necessary-ratio certificates; the vertical range is enlarged to show smaller values. |
| [Earlier theoretical samples](generated/theoretical_bounds.pdf) | Retained standalone figure, superseded in the deck by the uncapped paths above. |
| [Earlier stack samples](generated/stack_variants.pdf) | Retained exact exterior and lower-certificate symmetric samples, superseded in the deck. |
| [Earlier conjectural samples](generated/conjectural_profiles.pdf) | Retained Hankel/Sylvester samples, superseded in the deck by the large-scale conjecture figure. |

The two panels in each figure show **the same entries** against different
horizontal coordinates. Each family keeps one color throughout.

## Meaning of the marks

For a tester and a fixed spanning curve, let `c_*` be the least nonnegative
`c=g/k` satisfying `4γ+cτ ≥ (4+6c)b`. When `γ<b` and `τ>6b`, this is
`4(b−γ)/(τ−6b)`.

- **Upward triangle:** a proved lower bound on `c_*`, obtained from upper
  bounds on responses.
- **Downward triangle:** a proved upper bound on `c_*`, obtained from lower
  response bounds.
- **Filled circle:** proved lower and upper bounds agree exactly. This
  combines the two marks at one point; numerical closeness is insufficient.
- **Open diamond:** a conjectured value from a recorded explicit formula.
  A diamond around a downward triangle means that the prediction coincides
  with the proved upper bound at that parameter. Equality is still unproved.
- **Thin vertical segment:** bounds for one parameter choice and the same
  curve. The segments are rigorous intervals, not statistical error bars.

A missing mark means that bound is unavailable in the plotted data. In
particular, a small lower bound does not exclude a stronger actual threshold.
In the uncapped figures, lines connect samples along a stated parameter path;
they do not claim an optimized family envelope. In the older figures no
curves connect entries, since some come from selected size bins. Overlapping
lower/upper triangles can look like a star at display resolution; they are
not promoted to an exact circle unless equality is proved.

## Coordinates and scale

`N=max(number of matrix rows, number of matrix columns)`, rather than nc
rank. This matters for primitive row stacks. The size panels plot `log₂ N`.
The new theoretical panels generally use a logarithmic axis even for this
logarithm, and use `log₂ D` on the right. The Hankel/Sylvester panel instead
keeps `log₂ N` on a linear axis. Axis labels state the convention explicitly.

`D` is an **explicit construction's degree budget**: the curve has degree
at most `D`. The data distinguish exact degree from a proved construction
upper bound in `degree_kind`. Coefficient-space dimension is never substituted
for degree. Thus an entry plotted at `D` is available within that degree
budget; the graph does not claim that `D` is the minimum possible degree.
The earlier degree panels use a logarithmic scale to keep the smaller
constructions visible.

Dotted vertical lines show `N=2^64` or `D=29999`. Every point in the three
practical figures meets both caps. The theoretical figure uses a logarithmic
axis even for `log₂ N`, and plots `log₂ D` on the right; its entries exceed
both caps. Huge matrix dimensions use high-precision logarithmic estimates;
error bounds apply to the retained decimal strings, before float rendering.

The dashed horizontal line, where shown, is the historical formal-limit comparison value
`c₀≈1.244374632`. It is not a proved finite optimum. The candidate and
conjectural figures zoom below this value and omit the line. The new
amplifier figure uses a dashed $\sqrt{p/\pi}$ guide; the new conjecture
figure uses the conjectured $4/11$ limit, both labeled explicitly.

Nearby rectangular and nonrectangular cubic sectors can overlap in the
degree projection. Larger outlined rectangular triangles preserve both
colors, while the size panel separates the entries.

## Provenance and coverage of the earlier dataset

- [Parameter-level CSV](plot_points.csv): both coordinates, parameters,
  numerical and rational bounds, field scope, and source paths.
- [Finite data](finite_data.json), [extraction and scope notes](finite_data_notes.md).
- [Obstruction/exact/conjectural data](obstruction_data.json),
  [formulas and coordinate proofs](obstruction_data.md).
- [Plot manifest](plot_manifest.json): the exact entries used in each figure.

The graphs use representative supported entries rather than every family or
every stored parameter. The tables retain broader coverage. In particular,
Young plateaux have no adverse actual-gate deficit; the amplified short
cubic has no informative response bound to display. Unoptimized multigraded
limits and families without a retained finite joint profile stay in the tables.

All marks in the three main practical figures retain the intended large-prime
scope. The additional stack-variant figure explicitly restricts to characteristic
zero because that is the retained symmetric-stack theorem's scope. The separate
conjecture figure is explicitly characteristic zero: its sampled nonzero
minors do not establish those upper thresholds at every large prime.

## Regenerate

From the presentation directory:

```sh
python3 plots/extract_finite_data.py
python3 plots/extract_obstruction_data.py
python3 plots/large_scale_limits.py
python3 plots/classical_large_scale.py
python3 plots/primitive_large_scale.py
./build.sh
```

The extractors use retained certificates and inexpensive exact formulas;
they do not rerun the research scans. `build.sh` reads the five JSON datasets,
validates coordinates and bound consistency, generates both CSVs and twelve
standalone PGFPlots PDFs, and compiles the slides. Nine figures are used in
the current deck. Each figure's editable TeX is beside its PDF in
`generated/`. Logs and temporary files stay in `../build/plots/` and
`../build/large_scale/` and are ignored by Git.

The build needs only Python's standard library and the already installed
TeX/PGFPlots packages. No Python packages or global software were installed.

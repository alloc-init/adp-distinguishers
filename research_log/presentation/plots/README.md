# Bounds against degree and matrix size

The six figures contain 149 distinct parameter choices across 22 families.
They appear on slides 6–8 and 18–20 of the presentation.

These figures show the required ratio for the **local tester budget**, using
finite parameter choices with explicit spanning curves. They supplement the
family tables; they are neither an optimization over all parameters nor a
plot of the rank of the assembled ADP tensor.

| Figure | What is compared |
| --- | --- |
| [Classical and low-rank factors](generated/classical_bounds.pdf) | Finite upper thresholds, with lower bounds where available. |
| [Koszul and primitive factors](generated/quotient_bounds.pdf) | Exact finite thresholds alongside genuine intervals for paired families. |
| [Open practical sources](generated/candidate_bounds.pdf) | Current necessary-ratio certificates; the vertical range is enlarged to show smaller values. |
| [Theoretical scale](generated/theoretical_bounds.pdf) | Actual finite odd-form and amplification certificates beyond the practical caps. |
| [Exterior/symmetric stacks](generated/stack_variants.pdf) | Exact exterior-stack thresholds versus proved symmetric-stack lower certificates, with an explicit characteristic-zero scope. |
| [Conjectural profiles](generated/conjectural_profiles.pdf) | Hankel/Sylvester simple ansatz predictions, separated because their sampled upper witnesses are characteristic-zero results. |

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
No curves connect different parameter choices: some samples come from
selected size bins or separate parameter sequences.

## Coordinates and scale

`N=max(number of matrix rows, number of matrix columns)`, rather than nc
rank. This matters for primitive row stacks. The size panels plot `log₂ N`.

`D` is an **explicit construction's degree budget**: the curve has degree
at most `D`. The data distinguish exact degree from a proved construction
upper bound in `degree_kind`. Coefficient-space dimension is never substituted
for degree. Thus an entry plotted at `D` is available within that degree
budget; the graph does not claim that `D` is the minimum possible degree.
The degree panels use a logarithmic scale to keep the smaller constructions
visible.

Dotted vertical lines show `N=2^64` or `D=29999`. Every point in the three
practical figures meets both caps. The theoretical figure uses a logarithmic
axis even for `log₂ N`, and plots `log₂ D` on the right; its entries exceed
both caps. Huge matrix dimensions use high-precision logarithmic estimates;
error bounds apply to the retained decimal strings, before float rendering.

The dashed horizontal line is the historical formal-limit comparison value
`c₀≈1.244374632`. It is not a proved finite optimum. The candidate and
conjectural figures zoom below this value and omit the line.

Nearby rectangular and nonrectangular cubic sectors can overlap in the
degree projection. Larger outlined rectangular triangles preserve both
colors, while the size panel separates the entries.

## Provenance and coverage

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
./build.sh
```

The extractors use retained certificates and inexpensive exact formulas;
they do not rerun the research scans. `build.sh` reads the two JSON datasets,
validates coordinates and bound consistency, generates the CSV and six
standalone PGFPlots PDFs, and compiles the slides. Each figure's editable
TeX is beside its PDF in `generated/`. Logs and temporary files stay in
`../build/plots/` and are ignored by Git.

The build needs only Python's standard library and the already installed
TeX/PGFPlots packages. No Python packages or global software were installed.

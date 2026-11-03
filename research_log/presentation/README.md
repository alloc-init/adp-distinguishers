# ADP tester families: presentation

This presentation compares the families investigated across seven research
passes: their constructions, finite and asymptotic performance, proof
methods, and remaining gaps. It has 22 main slides and 4 appendix slides.
The large-scale profiles come first (slides 4–8); the practical comparisons
follow (slides 9–13). The appendix contains the Hankel/Sylvester conjecture
plot (slide 23), additional families, a reading map, and references.

- [Compiled presentation](adp_families.pdf)
- [LaTeX source](adp_families.tex)
- [Plot guide, standalone figures, and parameter-level data](plots/README.md)
- Supporting briefs: [asymptotic families](asymptotic_brief.md),
  [practical families and scope](practical_brief.md),
  [methods and references](methods_brief.md)

## Reading the comparisons

Write $b=\psi(\mathcal T)$ for nc rank, $\rho$ for generic scalar rank,
$r$ for actual curve rank, $\gamma$ for the actual triangular-gate rank,
and $\tau=\rho(K_{2;5}\otimes\mathcal T)$ for padding rank. The normalized
profile is $(x,y,z)=(\rho,\gamma,\tau)/b$. For $c=g/k$, the leading local
budget is

$$4(y-1)+c(z-6)\ge0.$$

When $y<1$ and $z>6$, the exact required threshold is
$c_*=4(1-y)/(z-6)$.

- **$c_{\rm nec}$:** upper bounds on responses give a lower bound on the
  required ratio. A small certificate does not exclude a stronger actual
  response from the same family.
- **$c_{\rm suff}$:** lower bounds on responses prove the local budget at
  that ratio, with the family and curve scope specified in the table.
- **Exact / certificate / observed / open** distinguish equalities,
  rigorous one-sided bounds, numerical patterns, and unresolved ranks.
  A bound on this local budget is not the rank of the assembled ADP tensor.

The practical model uses matrix sides at most $2^{64}$, at most 30,000
consecutive coefficient slots (actual degree at most 29,999), and
characteristic about $2^{256}$. Coefficient-space dimension alone does
not bound actual degree. The theoretical plots instead use characteristic
zero, or a characteristic growing sufficiently fast with each construction's
scale, as requested. Each formal limit retains its stated parameter path and
order of limits; these plots have no fixed field-size or degree cap.

The new [large-scale notes](plots/README.md) give two additional consequences
of the retained proofs: an explicit amplified path has actual threshold
$c_*\sim\sqrt{p/\pi}$, and identical balanced odd primitive products have
exact limiting threshold $16/7-2^{5-q}/7$ for fixed odd $q$ as even $d\to\infty$.
Other curves are explicitly labeled as bounds or conjectures. These deductions
and their checks belong to this presentation update; no eighth pass was opened.

The historical value $c_0\approx1.244374632$ is the concatenated-Koszul
asymptotic benchmark. It is neither a universal barrier nor a proved
optimum under the practical caps. No stronger capped obstruction has been
certified in these passes.

## Source map

| Slide topic | Main proof notes |
| --- | --- |
| Overview, finite comparisons, remaining cases | [Research summary](../SUMMARY.md), [current frontier](../pass_007/RESEARCH_FRONTIER.md), [degree/model audit](../pass_006/model_audit/README.md); the [practical brief](practical_brief.md) maps every finite-table row. |
| Concatenated Koszul, symmetric and mixed gradings | [Exact row Casimir image](../pass_005/new_group_families/row_casimir_exact.md), [symmetric family](../pass_001/koszul_families/symmetric_family.md), [mixed tensor gradings](../pass_002/correlated_families/multisegre_theorem.md). |
| Single-cell Young/Pieri plateaux | [GL3 theorem](../pass_001/koszul_families/gl3_pieri_theorem.md), [GL5 family](../pass_002/young_and_stacked/gl5_plateau_family.md), [GL5 characteristic range](../pass_002/young_and_stacked/gl5_plateau_positive_characteristic.md), [higher plateaux](../pass_002/young_and_stacked/higher_plateau_asymptotic.md). |
| Odd forms and central amplification | [Odd-form theorem](../pass_003/odd_exterior_forms/theorem.md), [exact limits](../pass_004/rectangular_sectors/exact_limit.md), [amplification reading guide](../pass_003/odd_wedge_amplification/READING_GUIDE.md), [derivation](../pass_003/odd_wedge_amplification/amplification_derivation.md), [finite certificates](../pass_003/odd_wedge_amplification/finite_amplifier_bounds.md), [size obstruction](../pass_004/amplification_size_barrier/README.md). |
| New theoretical plots and deductions | [Stacks, odd forms, amplified growth and costs](plots/large_scale_limits.md), [classical bound limits and conjectures](plots/classical_large_scale.md), [primitive bounds, exact product limit and pass map](plots/primitive_large_scale.md). |
| Catalan spectators and primitive quotients | [Boolean padding proof](../pass_006/boolean_padding/README.md), [mixed primitive family](../pass_007/primitive_paired/README.md), [seven-direction gain](../pass_007/primitive_paired/three_site_gain.md), [quotient products](../pass_007/quotient_exterior_families/README.md), [primitive-pair obstruction](../pass_007/quotient_exterior_families/even_pair_obstruction.md), [remaining row stacks](../pass_006/small_coefficient_families/README.md). |
| Lie, skew and two-form sources | [Lie-orbit families](../pass_007/lie_orbit_families/README.md), [adjoint blocks](../pass_007/lie_orbit_families/adjoint_blocks/README.md), [overlap-skew curves](../pass_007/overlap_skew_curves/README.md), [derivative-Hankel](../pass_006/derivative_hankel/README.md), [two-form amplification](../pass_007/even_wedge_amplification/README.md). |
| Short cubic restrictions | [Constructions, matching certificates and unresolved responses](../pass_007/restricted_curve_families/README.md). |
| Evidence and general constraints | [Coefficient-dimension theorem](../pass_002/curve_geometry/coefficient_dimension_bound.md), [strict gate bound](../pass_002/small_coefficients/strict_passive_rank_and_gate.md), [universal syzygies](../pass_005/nonfree_syzygies/README.md). |
| Additional families and conditional profiles | [Third-pass overview](../pass_003/README.md), [exact stacked Schur family](../pass_002/young_and_stacked/area6_exact_family.md), [higher odd-form row relations](../pass_005/new_quiver_families/stacked_universal_relations.md). |

The final slide gives six mathematical references and distinguishes direct
theorem inputs from background. The Young/Pieri discussion also cites
Derek Wu, *Border rank bounds for GL(V)-invariant tensors arising from
matrices of constant rank* (2024), [arXiv:2405.05895](https://arxiv.org/abs/2405.05895)
([local PDF](../../literature/wu_2024_border_rank_gl_invariant.pdf)),
especially its equivariant Koszul/Pieri image calculations.
The [literature index](../../literature/README.md) records the downloaded
papers. New tester bounds are sourced to the research notes above.

## Rebuild

From this directory, with Python 3 and `pdflatex`/PGFPlots installed:

```sh
./build.sh
```

The script rebuilds twelve vector plots (nine appear in the deck) from the retained data, then runs
`pdflatex` twice with shell escape disabled. Build intermediates
stay in the ignored `build/` directory; no extra packages were installed.
The output is `adp_families.pdf` beside the source. Keep the surrounding
repository directories when using the PDF's relative links to proof notes.

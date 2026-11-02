# Continued investigation, 2 November 2026

This directory records work after the first committed checkpoint, while the
user requested continued investigation until a hard wall or manual stop.
The current findings are summarized in [../SUMMARY.md](../SUMMARY.md).

## Proofs to read first

| Topic | Main note | Scope |
| --- | --- | --- |
| Sharp coefficient-dimension rank bound | [coefficient_dimension_bound.md](curve_geometry/coefficient_dimension_bound.md) | Characteristic zero or prime greater than original curve degree; independent geometric audit in `small_coefficients/affine_replacement_audit.md`. |
| Degree-four actual gate has no deficit | [degree_four_gate_theorem.md](small_coefficients/degree_four_gate_theorem.md) | Every characteristic at literal degree at most four; coefficient dimension at most five after the preceding replacement. Independently audited. |
| General degree-sensitive actual gate bound | [general_degree_gate_bound.md](small_coefficients/general_degree_gate_bound.md) | Every characteristic at literal degree; coefficient-dimension version has the replacement's field condition. |
| GL_5 quadratic coefficient 128/9 | [gl5_plateau_family.md](young_and_stacked/gl5_plateau_family.md) | Exact characteristic-zero formulas; 201 exact arithmetic checks. |
| Sharp rank-one commutator and two-sided interface bounds | [rank_one_direct_bound.txt](shared_interface/rank_one_direct_bound.txt) | Every characteristic, arbitrary shared coefficients. |
| One rank-one flank suffices | [one_sided_rank_one_interface.txt](shared_interface/one_sided_rank_one_interface.txt) | Every characteristic; no rank restriction on the other curve. |
| Exact all-size stacked (3,2) to (3,3) family | [area6_exact_family.md](young_and_stacked/area6_exact_family.md) | Characteristic zero; actual multiplicity maps on 223 representation types, then exact polynomial identities. |
| Obstruction to linear-in-corank Koszul improvements | [kernel_bound_obstructions.md](small_coefficients/kernel_bound_obstructions.md) | Exact central GL_3 counterexamples; does not contradict curve-aware compensation. |

Additional proofs completed after this directory's first checkpoint:

- [Higher odd-dimensional plateaux](young_and_stacked/higher_plateau_asymptotic.md):
  actual five-direction asymptotic constants tending to `4π`, independently
  audited; exact GL_7 correction and arithmetic checks are included.
- [All GL_5 single-cell pairs](young_and_stacked/gl5_all_pieri_theorem.md):
  72 exact positive-polynomial certificates, yielding `tau>=6psi+5` for
  inner cells. The separate audit is in `small_coefficients/`.
- [Strict passive rank and gate](small_coefficients/strict_passive_rank_and_gate.md):
  the degree-four and five-coefficient gate bounds improve to `gamma>=psi+1`.
- [Sharp rank-one gate optimum](small_coefficients/rank_one_gate_optimum.md):
  exact `gamma=psi+1`, with sharp bounds at fixed degree or coefficient dimension.
- [Five-direction kernel obstructions](shared_interface/five_direction_kernel_obstructions.txt):
  explicit counterexamples to two proposed proof shortcuts; neither is a
  counterexample to the desired full-nc-rank Koszul inequality.

## Intermediate work and experiments

- `small_coefficients/balanced_quadratic_compressions.md` remains a useful
  exact Hankel-compression estimate, with an integer determinant certificate
  in `hankel3_certificate.py/json`. The weaker general search bounds in
  `degree_four_gate_bounds.md` are superseded by the degree-four theorem.
- `shared_interface/rank_one_commutator_bound.txt` retains an earlier weaker
  derivative argument. Use the direct bound for the final result.
  `rank_r_interpolation_obstruction.txt` explains why a proposed higher-rank
  derivative generalization fails. Rank-one and rank-two modular probes have
  scripts, timings, and JSON output alongside the notes.
- `young_and_stacked/pieri_scan.py` scans exact GL_5 dimension formulas.
  Width 30 covers 122760 single-cell pairs with no deficit; this does not
  exclude all pairs. `gl5_positive_probe.py` tries a coefficientwise-positive
  polynomial proof in ordered gap chambers: 38 of 72 chambers are certified,
  34 were unresolved by that first attempt. The subsequent weighted
  certificates in `gl5_all_pieri_certificate.py` settle all 72 chambers.
  Negative coefficients in an initial expression were not negative responses.
- `young_and_stacked/restricted_pieri.py` treats higher ambient dimension
  through restriction to five active directions. The common-type values
  are upper bounds, not exact responses. Wu's full ambient exterior map
  cannot be substituted for the fixed `K_{2;5}` when ambient dimension exceeds
  five.
- `rectangular_characters.py`, `rectangular_finite.py`, and their JSON outputs
  give representation upper bounds for stacked rectangles. Only the area-six
  family has the full actual-map certificate described above.
- `general_stacked_scan.py` investigates other partitions and removable
  corners. Representation upper bounds are useful for finding adverse
  candidates; they do not establish the absence of a deficit by themselves.
- `area6_weight_certificate.json` is the complete preserved certificate;
  the similarly named `partial` file is retained running output, not a
  second independent certificate. Code hashes and exact upper bounds are
  included. The largest certified block took about 28 seconds; the total
  certificate took about 48 seconds after small calibrations.

PDFs are stored in `../../literature/`, with sources in its README. Text
extractions stay next to the proofs that use them. The first checkpoint's
ignored local NumPy virtual environment is reused; no new global packages
have been installed.

## Remaining barriers

The unrestricted five-coefficient `K_{2;5}` inequality is not yet proved.
A first-Koszul free-field kernel injection extends only to a weaker bound
for the middle map; noncommuting variables invalidate the usual contraction
identity. Arbitrary higher-rank shared interfaces still lack a proportional
bound. The rank-one proofs use independent sampled outer factors, an input
not supplied by conciseness alone for higher-rank block curves.

The subsequent [third-pass family search](../third_pass/README.md) supersedes
this pass's padding-ratio frontier: odd-form amplification gives formally
unbounded necessary ratios and exact finite certificates defeating c=5
with degree below 2^234. The separate five-coefficient and interface
questions above remain open.

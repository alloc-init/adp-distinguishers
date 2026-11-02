# ADP distinguisher research

## 2 November 2026 session

The starting checkpoint is `../adp_curve_rank_progress_2026-10-31/research/README.md`.
Its inputs are the two supplied files under that archive's `source_context/`.
The original archive is retained unchanged.

The main open objective is a dimension-independent curve-aware inequality

\[
4\gamma+c\tau\ge (4+6c)\psi(\mathcal T),
\qquad \tau=\rho(K_{2;5}\otimes\mathcal T),
\]

or a family that disproves it for every fixed padding ratio `c`.
Here `gamma` is the actual marked triangular response; it is not a generic
unmarked response. A leading inequality alone does not pay the extra
determinant coordinate in the finite construction.

Work in progress:

- `quantitative_interface/`: the small-commutator square-space reduction of
  the shared-coefficient interface problem.
- `koszul_families/`: exact representation-theoretic calculations and new
  candidate families for `K_{2;5}`.
- `audit_extensions/`: improvements to passive-bridge chains and field
  hypotheses.

Proofs, conjectures, and finite-field lower-bound witnesses will be labeled
separately. Small finite-field ranks are not generic upper-bound proofs.

Downloaded references are kept in `../literature/`; see its catalog.
No new packages or system tools have been installed.

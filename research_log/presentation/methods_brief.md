# Methods and references for the presentation

Prepared 2 November 2026. This is a content brief, not a new theorem.
The downloaded PDF first pages and the primary arXiv metadata were checked.

## Six compact primary references

Use short tags in the family table and put these six references on one or
two closing slides. Local research notes, rather than background papers,
are the sources for the new ADP-specific constants and certificates.

| Tag | Accurate citation and primary link | Local PDF | Role in this project |
| --- | --- | --- | --- |
| DM16 | Harm Derksen and Visu Makam, *On non-commutative rank and tensor rank* (2016), [arXiv:1606.06701](https://arxiv.org/abs/1606.06701). | `literature/derksen_makam_noncommutative_rank_tensor_rank_1606.06701.pdf` | Nc rank, tensor blowups, scalar/nc comparison, and exterior examples. Standard input; does not establish the new curve-aware ADP inequalities. |
| SW11 | Steven V. Sam and Jerzy Weyman, *Pieri resolutions for classical groups*, J. Algebra **329** (2011), 222–259; [corrected preprint v5, 2012](https://arxiv.org/abs/0907.4505). | `literature/sam_weyman_2011_pieri_resolutions.pdf` | Pieri inclusions and equivariant resolutions. Background for actual map constructions; common representation types alone do not imply that their multiplicity maps have full rank. |
| K61 | Bertram Kostant, *Lie Algebra Cohomology and the Generalized Borel–Weil Theorem*, Ann. of Math. **74** (1961), Theorem 5.14; [author-hosted scan](https://people.tamu.edu/~jml/kostant61.pdf). | `literature/kostant_1961_lie_algebra_cohomology.pdf` | Direct theorem input: computes the actual parabolic cohomology of the auxiliary odd-form amplification complex, after the project proves its identification. |
| TY12 | Li-Sheng Tseng and Shing-Tung Yau, *Cohomology and Hodge Theory on Symplectic Manifolds: II*, J. Differential Geom. **91** (2012), 417–444; [arXiv:1011.1250](https://arxiv.org/abs/1011.1250). | `literature/tseng_yau_primitive_cohomologies_2012.pdf` | Primitive/Lefschetz background. The finite algebraic quotient ranks, Boolean spectator decomposition, and Catalan padding gain are separately proved in this repository. |
| LN18 | Samuel Lundqvist and Lisa Nicklasson, *On generic principal ideals in the exterior algebra* (2018 preprint), [arXiv:1803.03563](https://arxiv.org/abs/1803.03563). | `literature/lundqvist_nicklasson_2018_generic_exterior_ideals.pdf` | Generic odd-form and Hilbert-series background. None of the displayed ADP bounds assumes a conjectural generic exterior Hilbert series or generic exactness after substitution. |
| IMQ21 | Gábor Ivanyos, Tushant Mittal, and Youming Qiao, *Symbolic determinant identity testing and non-commutative ranks of matrix Lie algebras* (2021 preprint), [arXiv:2109.06403](https://arxiv.org/abs/2109.06403). | `literature/ivanyos_mittal_qiao_matrix_lie_ncrank_2109.06403.pdf` | Direct background on irreducible matrix Lie spaces with full nc rank and the adjoint source. Our large-characteristic nc proofs, actual nilpotent curve, and padding/gate block calculations are separate. |

Optional if the slide discusses the nonfree-syzygy literature explicitly:
David Eisenbud and Jerzy Weyman, *A Fitting Lemma for Z/2-graded modules*
(2002 preprint), [arXiv:math/0202227](https://arxiv.org/abs/math/0202227),
local `literature/eisenbud_weyman_fitting_supermodules_math0202227.pdf`.
It supplies exterior-matrix annihilator context; the project does not
deduce generic exactness of substituted syzygies from its generic Fitting
statement. The 50-generator cubic kernel map is constructed and checked
directly in the project.

Other optional citations, if those specific slides survive the short-deck
cut: Haas–Ikenmeyer (2021), *Young Flattenings in the Schur module basis*,
[arXiv:2104.02363](https://arxiv.org/abs/2104.02363); King (1994), *Moduli of
representations of finite dimensional algebras*, for the curve replacement
argument. The Kneser Hamiltonicity paper is background only and should
not be presented as proving the restricted cyclic-support matching.

## Five reusable proof methods

### 1. Certify nc rank before optimizing responses

For a nonzero equivariant space between equal-dimensional irreducible
modules, a canonical maximally shrunk subspace is invariant; irreducibility
rules it out. For reducible primitive factors, check the few invariant
summands by a weighted Hall argument. Tensor invertible blowup witnesses
to preserve full nc rank under products. For torus-invariant monomial
spaces with distinct source weights, nc rank reduces to a support matching.

References: DM16; the local arguments and proofs are in
`third_pass/odd_exterior_forms/theorem.md`,
`seventh_pass/quotient_exterior_families/README.md` §§1–2, and
`seventh_pass/restricted_curve_families/README.md` §1. The two largest
support results have actual matching/Hall artifacts and an independent
verifier; they are finite theorems, not extrapolations to all dimensions.

### 2. Retain the actual curve mark in the gate

For a fixed mark P of rank r and a generic mask Y, the triangular matrix
has rank `2r + rank(ker P -> coker P induced by Y)`. This gives the general
bounds `rho <= gamma <= rho+r`. Highest-weight or minimal-orbit degeneration
can make a pure mark a valid gate lower-bound witness for every spanning
curve, but only after proving the orbit/projection argument for that full
space. A full coefficient restriction may destroy the available masks.

References: these identities are elementary; cite the project rather
than a background paper. Examples are
`fourth_pass/small_size_families/product_mark_full_scalar.md`,
`seventh_pass/lie_orbit_families/adjoint_blocks/README.md` §1, and
`seventh_pass/primitive_paired/independent_audit.md`.
The sharp general coefficient theorem is
`psi <= r floor((m+1)/2)` for coefficient dimension m and characteristic
zero or above the actual curve degree; see
`second_pass/curve_geometry/coefficient_dimension_bound.md`.

### 3. Small active spaces plus spectator Lefschetz strings

Restrict to a few explicit coefficient directions, split exterior powers
by occupancies, and compute only the active blocks. Symplectic primitive
spectators turn `Lambda(U+W)/(omega_U+omega_W)` into a sum of shifted
`Lambda(U)/(omega_U^s)` modules. Commuting empty/full pair operators give
Boolean middle maps. Their primitive middle multiplicities are Catalan
numbers, so a three-site rank gain propagates to every larger occupancy
block. Nonempty rank-open conditions justify simultaneous choices of
shared mask variables.

Reference: TY12 is background; the actual new bounds are proved in
`sixth_pass/boolean_padding/README.md`,
`seventh_pass/primitive_paired/README.md` §§3–4,
`seventh_pass/primitive_paired/three_site_gain.md`, and
`seventh_pass/even_wedge_amplification/README.md`.
The last mixed primitive cases need seven directions; the six-direction
failure is a dimension obstruction, not an empirical rank observation.

### 4. Prove generic upper bounds through kernel maps

Odd multiplication squares to zero, so a preceding image lies in the
next kernel. More generally, construct a polynomial syzygy map S with
`D S=0` identically. A specialized lower bound on `rank S` then gives
a generic lower bound on `dim ker D`, hence an upper bound on padding
rank. The canonical five-generator cubic kernel has 50 generators and
survives on some nonfree modules. For asymptotics, independent top-product
images embed many free exterior modules by injectivity on their socles.

References: LN18 and optional Eisenbud–Weyman are background. The actual
identities, finite syzygy image bounds, and free-module embedding proof
are in `fifth_pass/nonfree_syzygies/README.md`,
`third_pass/odd_exterior_forms/theorem.md`, and
`third_pass/odd_wedge_amplification/amplification_derivation.md` §3.
The current cubic-source dimension ceiling is a limit of this certificate,
not an upper bound on all possible padding-kernel contributions.

### 5. Representation theory: separate upper counts from exact ranks

Missing source isotypes force target cokernels, and common-isotypic
dimension gives a rank upper bound. Exact rank additionally requires
the actual multiplicity maps. The project verifies them by explicit
Pieri/Casimir maps, small exact weight blocks, or an identified cohomology
complex. In the amplified odd-form case, particle–hole duality identifies
the actual differential with a GL6 parabolic Chevalley–Eilenberg complex;
Kostant computes its cohomology, and a hook-content identity reduces the
answer to a small moment determinant.

References: SW11 and K61; local proofs in
`third_pass/odd_wedge_amplification/amplification_derivation.md` §§5–8,
`second_pass/young_and_stacked/gl5_all_pieri_theorem.md`, and
`seventh_pass/quotient_exterior_families/even_pair_obstruction.md`.
The smallest primitive pair has exact generic scalar rank 169 in size
196 because a structural upper bound and a matching exact lower witness
agree. Larger branching bounds are upper bounds only.

## A compact evidence/scope legend for the deck

- **Exact / theorem:** the displayed response or asymptotic limit is proved.
- **Certified bound:** a one-sided inequality, with its direction shown.
  A necessary ratio lower bound and a sufficient exclusion ratio are not
  interchangeable, even if both are displayed in the same comparison table.
- **Open:** generic response or multiplicity-map rank not determined.
  Do not label an open case “conjectured” unless a precise conjecture is
  actually proposed. Most surviving cases here are open, not conjectures.
- **Observation:** modular experiments only. No sampled padding rank is
  used as a generic upper rank. A rank modulo a small prime gives a
  characteristic-zero lower bound; it needs a bounded nonzero integer
  minor or exact pivot certificate to transfer uniformly to the intended
  approximately 256-bit characteristic.

Scope footnote worth retaining on the setup slide:
`deg P <= 29999`, coefficient dimension `<=30000`, presentation matrix
size `<=2^64`, and actual degrees much smaller than the characteristic.
Coefficient dimension alone does not bound degree, nor does an available
long curve prove that no shorter one exists. Full-space exclusions do not
automatically apply to proper coefficient subspaces. The benchmark
`1.244374632...` is the older concatenated-Koszul necessary limit, not a
proved universal threshold. The local joint inequality is not itself a
rank theorem for the complete assembled ADP tensor.

For the formal odd-form asymptotics, specify characteristic zero (or a
compatible growing-characteristic regime). The project also supplies
particular characteristic-safe finite certificates, but they greatly
exceed the practical matrix/slot caps. The auxiliary integer-matrix rank
upper bound transfers by reduction; the presentation should not claim a
positive-characteristic Kostant theorem.

## Source-label suggestion

To keep slides readable, use `[K61; OWA §§5–8]`, `[TY12; CATALAN]`, and
similar short labels, with a small closing map:

- **OWA:** `third_pass/odd_wedge_amplification/amplification_derivation.md`.
- **CATALAN:** `sixth_pass/boolean_padding/README.md`.
- **SYZ:** `fifth_pass/nonfree_syzygies/README.md`.
- **MIXED:** `seventh_pass/primitive_paired/README.md`.
- **CURVES:** `seventh_pass/restricted_curve_families/README.md`.
- **PAIR:** `seventh_pass/quotient_exterior_families/even_pair_obstruction.md`.

All cited papers already exist under `literature/`; no new PDF was downloaded
for this brief. Primary arXiv metadata confirms Sam–Weyman's 2011 journal
date despite its corrected 2012 PDF version, and Tseng–Yau's 2012 journal
date despite its original 2010 submission.

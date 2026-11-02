# What the 30,000-coefficient bound does and does not imply

2 November 2026. The source presentation is explicitly

\[
P(t)=\sum_{j=0}^{N_{\rm coeff}-1}t^jT_j.
\]

See `adp_curve_rank_progress_2026-10-31/source_context/prior_adp_conversation.txt`,
around lines 1260--1275. Reading the user's bound as at most 30,000 dense
coefficient slots gives the useful, stronger hypothesis

\[
\deg P\le29999,\qquad
\dim\operatorname{coeffspan}P\le30000.
\tag{1}
\]

These statements should not be interchanged. A bound on the dimension of
the coefficient span alone does not bound the actual degree: `A+t^D B`
has at most two coefficient directions for arbitrary D. Counting only
nonzero coefficients also would not bound D. The dense presentation in the
supplied source supports (1), and the constructions below satisfy (1)
without needing this interpretive distinction resolved further.

The previously proved degree theorem gives

\[
\psi(\operatorname{coeffspan}P)
 \le \operatorname{rank}P(t)\left\lfloor\frac{\deg P+2}{2}\right\rfloor
 \le15000\operatorname{rank}P(t).
\tag{2}
\]

It holds in every characteristic. The separate coefficient-dimension
theorem gives the same last bound when only the coefficient span is known
to have dimension at most 30,000, under the user's degree-below-characteristic
hypothesis. That theorem constructs a replacement curve in a quotient
moduli space; it does not shorten the original curve or retain membership
in an arbitrarily prescribed family. Neither theorem by itself proves the
desired gate--padding inequality at this dimension.

## Full families and restrictions

The full noncentral paired family from the fifth pass has coefficient
dimension `(2p+1)n^2`. Its displayed pure curve has degree exactly one less.
Consequently the new cap genuinely eliminates its full coefficient spaces
when `(2p+1)n^2>30000`. The companion `coefficient_cap_screen` audit finds
20 surviving full-family triples among the previous 1,185 candidates.

A restriction can retain full nc rank while reducing all generic scalar,
gate, and padding responses. Therefore a lower certificate proved for the
full coefficient space cannot be applied to an arbitrary restriction
without checking that its witness or invariant argument remains available.

For this particular paired family there is an explicit smaller restriction
that preserves the useful fifth-pass bounds. The [Hankel coefficient
compression](hankel_pieri_compression.md) replaces `V tensor W` by its
`2n-1` dimensional rational-normal-curve span. It has:

- the same square size and full nc rank;
- the same rank at pure marks;
- an actual spanning pure curve with exactly `(2p+1)(2n-1)` dense slots;
- all diagonal scalar/gate/padding certificates used in the fifth pass;
- a highest-weight degeneration proving that pure marks still minimize
  the generic-mask gate response, including for other spanning curves.

All 1,185 fifth-pass candidate triples fit the new cap after this
restriction. The largest slot count is **21,897**, at `p=13,n=406`; its
actual degree is **21,896**. Thus removing 1,165 full coefficient spaces
by dimension counting does not remove their compressed paired analogues.
This is an admissibility statement, not a counterexample certificate:
the [sixth-pass Catalan padding proof](../boolean_padding/README.md)
excludes all of these candidates, including their compressed analogues.

The exact arithmetic is reproduced by `python
research_log/sixth_pass/model_audit/audit.py`; the saved result is
`audit.json`. The proof uses no conjectural generic maximal rank and no
numerical upper-rank inference.

## Provenance

- The actual dense polynomial presentation and the degree-controlled
  factorization bound occur in the supplied prior conversation.
- `research_log/second_pass/curve_geometry/coefficient_dimension_bound.md`
  proves the independent coefficient-dimension bound and explains the
  replacement-curve limitation.
- `research_log/fifth_pass/new_graded_families/noncentral_paired_family.md`
  supplies the full paired family and its diagonal rank formulas.
- The Hankel coefficient compression and its all-mark extension are new
  deductions in this pass. It is a Hankel restriction of the coefficient
  representation of a paired exterior map. It is not the direct matrix
  tensor factor `H_n tensor S` covered by the supplied hybrid theorem.

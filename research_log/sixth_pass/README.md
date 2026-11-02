# The 30,000-coefficient cap and the remaining families

2 November 2026. The coefficient constraint leads to a new exclusion:
**the full paired Koszul family and its explicit Hankel restrictions cannot
breach the supplied ratio near 1.24437 under matrix size 2^64.** The main
new bound actually closes the old paired frontier without a coefficient cap.
No stronger practical-size necessary ratio is established.

## What the cap changes

The source model writes the original polynomial with consecutive coefficient
slots. A limit of 30,000 such slots bounds its actual degree by 29,999 and
its coefficient dimension by 30,000. A dimension bound alone does not imply
the same original degree bound. The [model audit](model_audit/README.md)
records the source passages and keeps these statements separate.

For the full paired family, exact coefficient dimension is `(2p+1)n^2`.
The cap reduces the fifth-pass frontier from 1,185 triples to 20. However,
a [Hankel restriction](model_audit/hankel_pieri_compression.md) lowers that
dimension to `(2p+1)(2n-1)` and supplies a spanning pure curve of degree one
less. All 1,185 compressed cases use at most 21,897 slots. They retain full
nc rank and the earlier diagonal rank witnesses. Therefore the cap by
itself would not eliminate this concrete family of restrictions.

## The new exclusion

The [Catalan spectator argument](boolean_padding/README.md) embeds the
previous certified three-site padding operator into larger Boolean
occupancy blocks. Middle primitive spectator vectors give extra copies
of that operator; an invariant complement retains the old Lefschetz
lower bound. Adding these direct contributions supplies the missing rank.

| Part of the old paired frontier | Cases | Largest sufficient ratio after the new proof |
| --- | ---: | ---: |
| Exterior degree two | 1,084 | 1.047098690370 |
| Exterior degree three | 101 | 1.098072537717 |
| Full coefficient spaces with at most 30,000 coefficients | 20 | 0.920325805976 |

The ratios are upper bounds on what these testers could require. All are
below 1.24437. The old bounds cover every other paired parameter under
2^64, giving the full-family exclusion. The gate lower bound applies to
every actual spanning curve in both the full and Hankel-restricted spaces.
Arbitrary restrictions that lose the diagonal witnesses are not covered.

The argument is valid in every prime characteristic above 2^250. It reuses
the earlier exact integer-minor certificate and proves simultaneous
attainment over the actual field; it does not treat small-prime samples
as generic upper bounds. Read the [exact screen and data](coefficient_cap_screen/README.md)
and the [independent local-proof audit](model_audit/primitive_padding_audit.md).

## Other families

The remaining families are being audited in this pass. The small coefficient
budget does not automatically remove isotypic sectors or small odd
derivative-Hankel factors. Primitive vector stacks admit a particularly
cheap exhaustive coefficient-bounded scan; its completed results and
precise unresolved scope will be linked here.

## Reproduction

    python3 research_log/sixth_pass/coefficient_cap_screen/screen.py
    python3 research_log/sixth_pass/model_audit/audit.py

Both use standard-library Python and finish in under a second on this
machine. They construct no large tester matrices. The underlying three-site
certificate is retained in the fifth pass with its full regeneration code.

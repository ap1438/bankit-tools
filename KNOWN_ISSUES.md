# Known issues

_No open known issues._

## Resolved

### GFF3 multi-segment CDS sharing one ID — FIXED (v1.2.0, 2026-07-24)

`lib/gff_parser.py` previously keyed CDS segments by their `ID` and overwrote
earlier segments, so a spec-compliant multi-exon CDS (all segments sharing one
`ID`) yielded `[(20, 25), (20, 25)]` instead of `[(1, 9), (20, 25)]`. A related
case — a CDS/exon referenced only by `Parent` with no `ID` — was dropped
entirely. Both are fixed: features now accumulate segments per ID, no-ID
children are attached to their parent, and comma-separated `Parent` values are
handled. Regression tests: `tests/test_gff_parser.py`
(`test_multisegment_cds_shared_id`, `test_cds_by_parent_without_id`).

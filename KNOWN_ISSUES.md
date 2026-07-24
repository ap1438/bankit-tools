# Known issues

_No open known issues._

## Resolved

### v1.2.1 (2026-07-24) — 16 parser/writer correctness bugs
A full internal review of the parsers and writer found and fixed 16 bugs
(genbank_parser ×6, augustus_parser ×3, gff_parser GTF/GFF2 ×5, feature_writer ×2),
each with a regression test. Highlights: AUGUSTUS multi-sequence gene merge
(CRITICAL), inverted minus-strand partiality, IUPAC codes stripped from ORIGIN,
GTF misdetected as GFF3, GFF2 isoform merge, and phase→codon_start never wired
through the GFF/GTF→writer path. See CHANGELOG `[1.2.1]` for the full list.

### v1.2.0 (2026-07-24) — GFF3 multi-segment CDS sharing one ID
`gff_parser` overwrote same-ID CDS segments and dropped no-ID CDS-by-Parent.
Fixed; see CHANGELOG `[1.2.0]`.

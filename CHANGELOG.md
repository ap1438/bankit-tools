# Changelog

All notable changes to this project are documented in this file.

## [1.2.1] - 2026-07-24

### Fixed — parser/writer correctness (16 bugs from an internal code review)
Every fix has a regression test; all 10 real accepted HMA4 packages still
regenerate with identical feature-table coordinates and protein sequences.

`lib/genbank_parser.py`
- Minus-strand partiality (`<`/`>`) is now mapped strand-aware (was inverted;
  every partial minus-strand gene marked the wrong terminus).
- ORIGIN parsing keeps all IUPAC ambiguity codes (R/Y/S/W/K/M/B/D/H/V) instead
  of deleting them and silently truncating the sequence.
- The feature parser stops at `ORIGIN`, so sequence text can no longer leak into
  a trailing unquoted/valueless qualifier (which had reverted `codon_start` to 1).
- `join(complement(...))` and `order(...)` locations are parsed (were dropped and
  mis-stranded).
- Valueless qualifiers (`/pseudo`) are retained (were dropped by a truthiness test).
- NCBI-escaped `""` is unescaped to `"` instead of being deleted.

`lib/augustus_parser.py`
- **CRITICAL:** transcripts/genes are keyed by `(seq_id, id)`, so AUGUSTUS's
  per-sequence `g1`/`g1.t1` reuse no longer merges genes across sequences or drops
  the second one.
- `filter_primary_isoforms` keys on `(seq_id, gene_id)` (was dropping valid genes
  that share a gene_id across sequences).
- Gene span prefers the captured transcript span before falling back to CDS extent.

`lib/gff_parser.py` (GTF/GFF2)
- `detect_format` skips `track`/`browser` lines and tests the GTF quoted-key syntax
  before the GFF3 `ID=`/`Parent=` substring test (a GTF with `db_xref "GeneID=999"`
  was misrouted to GFF3 → 0 genes).
- GFF2 groups by `(seq_id, gene_id, transcript)` (isoforms were merged into one
  model with overlapping CDS).
- GTF `stop_codon` features are folded into the CDS (CDS was ending 3 bp short).
- GFF2 gene-name fallback extracts the quoted value (`Sequence "BAC1"` → `BAC1`).
- A non-zero phase on the 5'-most CDS now sets `is_partial_5` + `codon_start`
  across GFF3/GTF/GFF2.

`lib/feature_writer.py`
- `codon_start` is derived from `CDSInterval.phase` when no qualifier is present
  (a 5'-partial CDS from GFF/GTF was written and translated in frame 1).
- Protein FASTA record IDs use `transcript_id` (were `gene_id`, producing duplicate
  SeqIDs for multi-isoform genes).

## [1.2.0] - 2026-07-24

### Added — validator hardening (`lib/ncbi_validator.py`)
Every new check corresponds to an NCBI error class encountered on real
*A. halleri* HMA4 submissions and is grouped under the NCBI error-class name.
- New **CRITICAL** severity tier: big, flashy warnings that do not hard-fail
  PASS (so rare edge-case biology such as trans-splicing/selenocysteine is not
  blocked); `--strict` promotes CRITICAL → ERROR for CI.
- **InternalStop** (CRITICAL) — now actually detected via new
  `translate_cds_full()` (the old check was dead code: `translate_cds` stopped
  at the first `*`, so an internal stop could never be seen).
- Translated CDS is now **compared against the protein FASTA** (ERROR on
  mismatch) — previously documented but not implemented.
- **MixedStrand** (CRITICAL) — a single feature with intervals on both strands.
- **SeqLocOrder** (WARNING) — intervals not monotonic for the strand.
- **CDSmRNArange** (CRITICAL) / **CDSwithNoMRNA** (WARNING) — mRNA must cover
  every CDS interval (grouped by `/gene`).
- **NotSpliceConsensus** (WARNING) — GT..AG donor/acceptor check, strand-aware.
- **Eukaryote required source modifiers** (ERROR; `--relax` to downgrade,
  `--no-eukaryote` to skip): organism, collection_date, geo_loc_name/country,
  and one unique identifier (isolate/strain/clone/cultivar/…).
- **MultipleIsolates** / duplicate defline modifiers (ERROR).
- **geo_loc_name / BadGeoLocNameCode** (ERROR/WARNING) — format + heuristic
  (catches an organism name pasted into the country field; space after colon;
  prefix checked against a curated common-country set in `lib/geo_loc_names.py`).
- **collection_date** INSDC-format check (WARNING) with case-normalisation note.
- **DEFINITION vs [organism=]** infraspecific mismatch (WARNING).
- **Identical source across sequences** (INFO) — advisory for tandem paralogues.

### Added — new optional tool `source_modifiers.py`
Verify / reformat / export the FASTA-header source modifiers the NCBI Submission
Portal reads at its Source Modifiers step. Fully opt-in; nothing in the pipeline
depends on it.
- `--check` (default): per-record readiness report (required modifiers present/
  missing, duplicate modifiers, geo_loc_name/date issues).
- `--fix OUT`: writes a NEW FASTA with canonical, portal-ready deflines
  (non-destructive; refuses to overwrite the input).
- `--table OUT`: exports the portal's tab-delimited Source Modifier table.
Registered as a `source_modifiers` console script.

### Added — helpers / CLI
- `lib/fasta_utils.py`: `translate_cds_full()` (keeps every stop codon).
- `lib/geo_loc_names.py`: curated geo_loc_name helpers.
- `validate_bankit.py`: `--relax`, `--no-eukaryote`, `--strict` flags.

### Changed — converter output (`format_bankit_defline`)
- Emits `[geo_loc_name=...]` (NCBI's current term) instead of `[country=...]`.
  Either key is accepted on input; the output always uses `geo_loc_name`.
- geo_loc_name values are normalised to `Country: region` (single space after
  the colon).
- `collection_date` month abbreviations are title-cased (`03-JUN-2011` ->
  `03-Jun-2011`). Already-submitted files are unaffected — this changes only
  newly generated output.

### Tests
- Rebuilt the test suite (previous `tests/*.py` sources were lost; only compiled
  bytecode remained, and there was never a validator test — hence the defects).
  New synthetic, self-contained suite: `test_ncbi_validator.py` (a broken input
  per check + flag behavior), `test_fasta_utils.py`, `test_geo_loc_names.py`,
  `test_feature_writer.py`, `test_gff_parser.py`, `test_genbank_parser.py`.
- `test_golden_regression.py`: env-gated (`BANKIT_GOLDEN_DIR`) end-to-end check
  against real accepted packages — kept out of the repo. Verified: all 10 real
  HMA4 submissions validate with 0 errors.

### Fixed — `lib/gff_parser.py`
- Multi-segment CDS sharing one `ID` (the GFF3-spec way to write a multi-exon
  CDS) was mis-parsed — earlier segments were overwritten, producing duplicated
  intervals. Segments are now accumulated per ID.
- CDS/exon features referenced only by `Parent` (no `ID`) were dropped; they are
  now attached to the parent transcript.
- Comma-separated `Parent` values are now handled.
  Regression tests added in `tests/test_gff_parser.py`.

### Notes
- Feature-table parsing refactored into a reusable feature model
  (`parse_feature_model`) powering the interval-based checks.
- Backward compatible: `run_all_validations()` keeps its positional signature;
  all 10 real known-good submissions still validate with 0 errors.

## [1.1.1] - 2026-03-05

### Fixed
- `lib/genbank_parser.py`: Strip leading/trailing gap characters (`-`) from
  GenBank `/translation` qualifiers before storing protein sequences.
  Some GenBank records contain a leading dash (e.g. `-MASQ...`) which caused
  invalid characters in the protein FASTA and failed NCBI BankIt validation.
- `lib/feature_writer.py`: Defensive `strip('-')` in `_get_protein()` to
  guard all protein-sequence code paths against gap characters.

### Changed
- `pyproject.toml`: Added `author_email` to package metadata (contact address
  for bug reports and issues).
- Version bumped from `1.1.0` to `1.1.1`.
- All example filenames in README, `augustus2bankit.py`, and `genbank2bankit.py`
  replaced with generic names (`my_sequences.fasta`, `my_annotation.gb`, etc.)
  to remove project-specific references.

## [1.1.0] - 2026-03-04

### Added
- `pyproject.toml` for modern PEP 517/518/621 packaging metadata.
- `scripts/quickstart.sh` for one-command local setup in a virtual environment.
- `conda/environment.yml` for Conda-based installation flow.

### Changed
- Bumped package version from `1.0.0` to `1.1.0`.
- Updated supported Python baseline to `>=3.8` and added classifiers through Python 3.13.
- Expanded installation documentation with pip, quickstart, and conda options.
- Updated security policy supported-version table for the 1.x series.

### Notes
- This release keeps runtime dependencies in the Python standard library.
- Changes are scoped and reversible (packaging/documentation only; converter logic unchanged).

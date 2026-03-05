# Changelog

All notable changes to this project are documented in this file.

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

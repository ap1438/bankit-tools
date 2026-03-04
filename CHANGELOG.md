# Changelog

All notable changes to this project are documented in this file.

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

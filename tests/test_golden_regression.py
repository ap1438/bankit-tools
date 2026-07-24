"""
Golden-file regression test.

Validates real, NCBI-accepted submission packages end-to-end to guard against
regressions in the validator. Real submission data is NOT committed to this
public repo; point the test at a local directory of packages via the
BANKIT_GOLDEN_DIR environment variable:

    BANKIT_GOLDEN_DIR=/path/to/packages pytest tests/test_golden_regression.py

The directory is expected to contain one sub-directory per package, each with
    <prefix>_feature_table.tbl
    <prefix>_nucleotide.fasta
    <prefix>_protein.fasta

Every package must validate with 0 errors (warnings/criticals are allowed —
e.g. a known DEFINITION/organism advisory). Skipped entirely when the env var
is unset.
"""

import glob
import os

import pytest

from lib.ncbi_validator import (validate_feature_table,
                                validate_nucleotide_fasta,
                                validate_cross_consistency)

GOLDEN_DIR = os.environ.get("BANKIT_GOLDEN_DIR", "")


def _packages():
    if not GOLDEN_DIR or not os.path.isdir(GOLDEN_DIR):
        return []
    found = []
    for tbl in glob.glob(os.path.join(GOLDEN_DIR, "*", "*_feature_table.tbl")):
        base = tbl[: -len("_feature_table.tbl")]
        nuc = base + "_nucleotide.fasta"
        prot = base + "_protein.fasta"
        if os.path.isfile(nuc):
            found.append((os.path.basename(base), tbl, nuc,
                          prot if os.path.isfile(prot) else None))
    return found


PACKAGES = _packages()


@pytest.mark.skipif(not PACKAGES,
                    reason="Set BANKIT_GOLDEN_DIR to a directory of real packages.")
@pytest.mark.parametrize("name,tbl,nuc,prot", PACKAGES,
                         ids=[p[0] for p in PACKAGES])
def test_golden_package_has_no_errors(name, tbl, nuc, prot):
    reports = [
        validate_feature_table(tbl),
        validate_nucleotide_fasta(nuc),
        validate_cross_consistency(tbl, nuc, prot),
    ]
    errors = [e for r in reports for e in r.errors]
    assert errors == [], f"{name} produced errors: {errors}"

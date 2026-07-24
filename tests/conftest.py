"""
Shared pytest fixtures and synthetic test data for the bankit toolkit.

All fixtures are SYNTHETIC — no real submission data or absolute paths are
embedded in the repository. A minimal but complete 2-exon gene on the plus
strand is used as the "clean" package; individual tests mutate copies of it.

Synthetic gene layout (25 bp, plus strand)
------------------------------------------
    exon1  : 1..9    ATGAAACGT           -> M K R
    intron : 10..19  GTAAAAAAAG          -> GT..AG (canonical)
    exon2  : 20..25  GGGTAA              -> G *
    spliced CDS      ATGAAACGTGGGTAA     -> M K R G *  (15 bp, /3, clean)
"""

import os
import sys

import pytest

# Make the repo root importable (lib/, validate_bankit.py) regardless of cwd.
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)


CLEAN_SEQ = "ATGAAACGT" + "GTAAAAAAAG" + "GGGTAA"          # 25 bp
CLEAN_PROTEIN = "MKRG"                                     # translate_cds output

CLEAN_NUC = (
    ">seq1 [organism=Arabidopsis halleri subsp. halleri] [mol_type=genomic DNA] "
    "[isolate=T1] [collection_date=2015] [geo_loc_name=Germany] genomic sequence.\n"
    + CLEAN_SEQ + "\n"
)

CLEAN_TBL = (
    ">Feature seq1\n"
    "1\t25\tgene\n"
    "\t\t\tgene\tG1\n"
    "1\t9\tmRNA\n"
    "20\t25\n"
    "\t\t\tgene\tG1\n"
    "\t\t\tproduct\tPtest\n"
    "1\t9\tCDS\n"
    "20\t25\n"
    "\t\t\tgene\tG1\n"
    "\t\t\tproduct\tPtest\n"
    "\t\t\tcodon_start\t1\n"
)

CLEAN_PROT = ">seq1_G1 [gene=G1] [product=Ptest]\n" + CLEAN_PROTEIN + "\n"


def _write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return str(path)


@pytest.fixture
def clean_pkg(tmp_path):
    """Write the clean synthetic package; return (tbl, nuc, prot) paths."""
    tbl = _write(tmp_path / "clean.tbl", CLEAN_TBL)
    nuc = _write(tmp_path / "clean_nuc.fasta", CLEAN_NUC)
    prot = _write(tmp_path / "clean_prot.fasta", CLEAN_PROT)
    return tbl, nuc, prot


@pytest.fixture
def write_pkg(tmp_path):
    """Factory: write custom tbl/nuc/prot text, return their paths."""
    def _factory(tbl=CLEAN_TBL, nuc=CLEAN_NUC, prot=CLEAN_PROT):
        return (
            _write(tmp_path / "t.tbl", tbl),
            _write(tmp_path / "n.fasta", nuc),
            _write(tmp_path / "p.fasta", prot),
        )
    return _factory

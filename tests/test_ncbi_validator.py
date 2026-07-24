"""
Tests for lib/ncbi_validator.py.

The original 85-test suite covered the parsers/writers but NOT the validator,
which is why the internal-stop and protein-comparison defects went unnoticed.
This module closes that gap: every check added in v1.2.0 is exercised with a
deliberately-broken input, and the clean synthetic package must stay clean.
"""

from lib.ncbi_validator import (validate_feature_table,
                                validate_nucleotide_fasta,
                                validate_cross_consistency,
                                run_all_validations)
from conftest import CLEAN_TBL, CLEAN_NUC, CLEAN_PROT


def _all(rpt):
    return rpt.errors + rpt.criticals + rpt.warnings + rpt.info


def _has(rpt, token):
    return any(token in m for m in _all(rpt))


# ── clean baseline ──────────────────────────────────────────────────────────

def test_clean_package_passes(clean_pkg):
    tbl, nuc, prot = clean_pkg
    assert run_all_validations(tbl, nuc, prot, verbose=False) is True


def test_clean_has_no_errors_or_criticals(clean_pkg):
    tbl, nuc, prot = clean_pkg
    ft = validate_feature_table(tbl)
    nf = validate_nucleotide_fasta(nuc)
    cc = validate_cross_consistency(tbl, nuc, prot)
    for rpt in (ft, nf, cc):
        assert rpt.errors == []
        assert rpt.criticals == []


# ── D1 InternalStop ─────────────────────────────────────────────────────────

def test_internal_stop_detected(write_pkg):
    nuc = CLEAN_NUC.replace("ATGAAACGT" + "GTAAAAAAAG" + "GGGTAA",
                            "ATGTAACGT" + "GTAAAAAAAG" + "GGGTAA")  # exon1 has TAA
    tbl, n, prot = write_pkg(nuc=nuc)
    cc = validate_cross_consistency(tbl, n, None)
    assert _has(cc, "InternalStop")
    assert cc.criticals  # CRITICAL, not ERROR


# ── D2 translated CDS vs protein FASTA ──────────────────────────────────────

def test_translation_protein_mismatch(write_pkg):
    bad_prot = ">seq1_G1 [gene=G1]\nMKRA\n"          # should be MKRG
    tbl, nuc, prot = write_pkg(prot=bad_prot)
    cc = validate_cross_consistency(tbl, nuc, prot)
    assert _has(cc, "does not match protein FASTA")
    assert cc.errors


def test_translation_protein_match_ok(clean_pkg):
    tbl, nuc, prot = clean_pkg
    cc = validate_cross_consistency(tbl, nuc, prot)
    assert not _has(cc, "does not match protein FASTA")


# ── C1 MixedStrand ──────────────────────────────────────────────────────────

def test_mixed_strand_detected(write_pkg):
    tbl = CLEAN_TBL.replace("1\t9\tCDS\n20\t25\n", "1\t9\tCDS\n25\t20\n")
    t, nuc, prot = write_pkg(tbl=tbl)
    ft = validate_feature_table(t)
    assert _has(ft, "MixedStrand")
    assert ft.criticals


# ── C2 SeqLocOrder ──────────────────────────────────────────────────────────

def test_seqloc_order_detected(write_pkg):
    tbl = CLEAN_TBL.replace("1\t9\tCDS\n20\t25\n", "20\t25\tCDS\n1\t9\n")
    t, nuc, prot = write_pkg(tbl=tbl)
    ft = validate_feature_table(t)
    assert _has(ft, "SeqLocOrder")
    assert ft.warnings and not ft.errors


# ── C3 CDSmRNArange / CDSwithNoMRNA ─────────────────────────────────────────

def test_cds_mrna_range_detected(write_pkg):
    # mRNA covers only exon1; CDS exon2 (20-25) uncovered.
    tbl = CLEAN_TBL.replace(
        "1\t9\tmRNA\n20\t25\n\t\t\tgene\tG1\n\t\t\tproduct\tPtest\n",
        "1\t9\tmRNA\n\t\t\tgene\tG1\n\t\t\tproduct\tPtest\n")
    t, nuc, prot = write_pkg(tbl=tbl)
    cc = validate_cross_consistency(t, nuc, None)
    assert _has(cc, "CDSmRNArange")


def test_cds_with_no_mrna_detected(write_pkg):
    tbl = (
        ">Feature seq1\n1\t25\tgene\n\t\t\tgene\tG1\n"
        "1\t9\tCDS\n20\t25\n\t\t\tgene\tG1\n\t\t\tproduct\tPtest\n\t\t\tcodon_start\t1\n"
    )
    t, nuc, prot = write_pkg(tbl=tbl)
    cc = validate_cross_consistency(t, nuc, None)
    assert _has(cc, "CDSwithNoMRNA")


# ── C4 splice consensus ─────────────────────────────────────────────────────

def test_splice_consensus_violation(write_pkg):
    # Break the donor GT -> AT at the start of the intron (pos 10-11).
    nuc = CLEAN_NUC.replace("ATGAAACGT" + "GTAAAAAAAG",
                            "ATGAAACGT" + "ATAAAAAAAG")
    tbl, n, prot = write_pkg(nuc=nuc)
    cc = validate_cross_consistency(tbl, n, None)
    assert _has(cc, "NotSpliceConsensus")


# ── C5 eukaryote required modifiers ─────────────────────────────────────────

def test_missing_collection_date_is_error(write_pkg):
    nuc = CLEAN_NUC.replace(" [collection_date=2015]", "")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n, eukaryote=True, relax=False)
    assert nf.errors and _has(nf, "collection_date")


def test_missing_collection_date_relax_is_warning(write_pkg):
    nuc = CLEAN_NUC.replace(" [collection_date=2015]", "")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n, eukaryote=True, relax=True)
    assert not _has_error_about(nf, "collection_date")
    assert _has(nf, "collection_date")  # present, as a warning


def _has_error_about(rpt, token):
    return any(token in m for m in rpt.errors)


def test_missing_geo_loc_name_is_error(write_pkg):
    nuc = CLEAN_NUC.replace(" [geo_loc_name=Germany]", "")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has_error_about(nf, "geo_loc_name")


def test_missing_unique_id_is_error(write_pkg):
    nuc = CLEAN_NUC.replace(" [isolate=T1]", "")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has_error_about(nf, "unique identifier")


def test_no_eukaryote_skips_required(write_pkg):
    nuc = CLEAN_NUC.replace(" [collection_date=2015]", "")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n, eukaryote=False)
    assert not _has_error_about(nf, "collection_date")


# ── C6 MultipleIsolates ─────────────────────────────────────────────────────

def test_multiple_isolates_detected(write_pkg):
    nuc = CLEAN_NUC.replace("[isolate=T1]", "[isolate=T1] [isolate=T2]")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has(nf, "MultipleIsolates")


# ── C7 BadGeoLocNameCode ────────────────────────────────────────────────────

def test_organism_in_geo_loc_name(write_pkg):
    nuc = CLEAN_NUC.replace("[geo_loc_name=Germany]",
                            "[geo_loc_name=Arabidopsis halleri]")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has(nf, "BadGeoLocNameCode")


def test_uncommon_country_warns(write_pkg):
    nuc = CLEAN_NUC.replace("[geo_loc_name=Germany]", "[geo_loc_name=Atlantis]")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has(nf, "not in the common-country set")


# ── C8 collection_date format ───────────────────────────────────────────────

def test_bad_collection_date_format(write_pkg):
    nuc = CLEAN_NUC.replace("[collection_date=2015]", "[collection_date=2015/13/40]")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has(nf, "INSDC date format")


# ── C9 DEFINITION vs organism ───────────────────────────────────────────────

def test_definition_organism_mismatch(write_pkg):
    nuc = (">seq1 [organism=Arabidopsis halleri] [mol_type=genomic DNA] "
           "[isolate=T1] [collection_date=2015] [geo_loc_name=Germany] "
           "Arabidopsis halleri subsp. halleri, genomic sequence.\n"
           "ATGAAACGTGTAAAAAAAGGGGTAA\n")
    tbl, n, prot = write_pkg(nuc=nuc)
    nf = validate_nucleotide_fasta(n)
    assert _has(nf, "infraspecific rank")


# ── C10 identical source ────────────────────────────────────────────────────

def test_identical_source_info(write_pkg):
    two = CLEAN_NUC + (
        ">seq2 [organism=Arabidopsis halleri subsp. halleri] "
        "[mol_type=genomic DNA] [isolate=T1] [collection_date=2015] "
        "[geo_loc_name=Germany] genomic sequence.\nATGAAACGTGTAAAAAAAGGGGTAA\n")
    tbl, n, prot = write_pkg(nuc=two)
    nf = validate_nucleotide_fasta(n)
    assert _has(nf, "Identical source")


# ── structural errors ───────────────────────────────────────────────────────

def test_cds_not_divisible_by_three(write_pkg):
    tbl = CLEAN_TBL.replace("1\t9\tCDS\n20\t25\n", "1\t9\tCDS\n20\t24\n")  # 14 bp
    t, nuc, prot = write_pkg(tbl=tbl)
    cc = validate_cross_consistency(t, nuc, None)
    assert _has(cc, "not divisible by 3")


def test_coord_exceeds_length(write_pkg):
    tbl = CLEAN_TBL.replace("1\t9\tCDS\n20\t25\n", "1\t9\tCDS\n20\t999\n")
    t, nuc, prot = write_pkg(tbl=tbl)
    cc = validate_cross_consistency(t, nuc, None)
    assert _has(cc, "exceeds sequence length")


def test_data_before_feature_header_is_error(write_pkg):
    tbl = "1\t25\tgene\n" + CLEAN_TBL          # stray data before >Feature
    t, nuc, prot = write_pkg(tbl=tbl)
    ft = validate_feature_table(t)
    assert _has(ft, "before any >Feature header")


# ── flags / integration ─────────────────────────────────────────────────────

def test_strict_promotes_critical_to_fail(write_pkg):
    nuc = CLEAN_NUC.replace("ATGAAACGT" + "GTAAAAAAAG" + "GGGTAA",
                            "ATGTAACGT" + "GTAAAAAAAG" + "GGGTAA")
    tbl, n, prot = write_pkg(nuc=nuc)
    assert run_all_validations(tbl, n, None, verbose=False, strict=False) is True
    assert run_all_validations(tbl, n, None, verbose=False, strict=True) is False


def test_relax_downgrades_pass(write_pkg):
    nuc = CLEAN_NUC.replace(" [collection_date=2015]", "")
    tbl, n, prot = write_pkg(nuc=nuc)
    assert run_all_validations(tbl, n, None, verbose=False, relax=False) is False
    assert run_all_validations(tbl, n, None, verbose=False, relax=True) is True

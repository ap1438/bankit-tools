"""Tests for lib/fasta_utils.py — translation and CDS extraction."""

from lib.fasta_utils import (reverse_complement, translate_cds,
                             translate_cds_full, extract_cds_from_genome,
                             normalize_collection_date)


def test_normalize_collection_date():
    assert normalize_collection_date("03-JUN-2011") == "03-Jun-2011"
    assert normalize_collection_date("jun-2015") == "Jun-2015"
    assert normalize_collection_date("2015") == "2015"
    assert normalize_collection_date("2015-01-01") == "2015-01-01"


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("aaccggtt") == "aaccggtt"  # palindrome-ish check
    assert reverse_complement("N") == "N"


def test_translate_cds_stops_at_first_stop():
    # ATG AAA TAA AAA -> M K (stops at TAA)
    assert translate_cds("ATGAAATAAAAA") == "MK"


def test_translate_cds_full_keeps_all_stops():
    # ATG TAA AAA GGG TAA -> M * K G *   (internal stop preserved)
    full = translate_cds_full("ATGTAAAAAGGGTAA")
    assert full == "M*KG*"
    assert "*" in full[:-1]          # detectable internal stop


def test_translate_cds_full_clean_case():
    full = translate_cds_full("ATGAAACGTGGGTAA")   # M K R G *
    assert full == "MKRG*"
    assert "*" not in full[:-1]      # no internal stop
    assert full[-1] == "*"           # terminal stop present


def test_codon_start_offset():
    # codon_start=2 skips the first base
    assert translate_cds("GATGAAATAA", codon_start=2) == "MK"


def test_extract_cds_plus_strand_multi_exon():
    seq = "ATGAAACGT" + "GTAAAAAAAG" + "GGGTAA"       # exon1 1-9, exon2 20-25
    cds = extract_cds_from_genome(seq, [(1, 9), (20, 25)], "+")
    assert cds == "ATGAAACGTGGGTAA"
    assert translate_cds(cds) == "MKRG"


def test_extract_cds_minus_strand():
    seq = "ATGAAACGT" + "GTAAAAAAAG" + "GGGTAA"
    plus = extract_cds_from_genome(seq, [(1, 9), (20, 25)], "+")
    minus = extract_cds_from_genome(seq, [(1, 9), (20, 25)], "-")
    assert minus == reverse_complement(plus)


def test_extract_cds_sorts_out_of_order_intervals():
    # Intervals passed out of order must still splice correctly (guards the
    # exon-ordering bug: extract must sort ascending before joining).
    seq = "ATGAAACGT" + "GTAAAAAAAG" + "GGGTAA"
    ordered = extract_cds_from_genome(seq, [(1, 9), (20, 25)], "+")
    shuffled = extract_cds_from_genome(seq, [(20, 25), (1, 9)], "+")
    assert ordered == shuffled == "ATGAAACGTGGGTAA"

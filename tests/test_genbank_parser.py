"""Smoke tests for lib/genbank_parser.py."""

from lib.genbank_parser import parse_genbank, _parse_location

GENBANK = """LOCUS       seq1                      25 bp    DNA     linear   PLN 01-JAN-2020
DEFINITION  Arabidopsis halleri, genomic sequence.
ACCESSION   seq1
SOURCE      Arabidopsis halleri
  ORGANISM  Arabidopsis halleri
FEATURES             Location/Qualifiers
     source          1..25
                     /organism="Arabidopsis halleri"
                     /mol_type="genomic DNA"
     gene            1..25
                     /gene="G1"
     mRNA            join(1..9,20..25)
                     /gene="G1"
                     /product="Ptest"
     CDS             join(1..9,20..25)
                     /gene="G1"
                     /product="Ptest"
                     /codon_start=1
                     /translation="MKRG"
ORIGIN
        1 atgaaacgtg taaaaaaagg ggtaa
//
"""


def test_parse_genbank_single_record(tmp_path):
    p = tmp_path / "a.gb"
    p.write_text(GENBANK)
    records = parse_genbank(str(p))
    assert len(records) == 1
    rec, gene_models = records[0]
    assert rec.seq_id == "seq1"
    assert "halleri" in rec.organism
    assert len(rec.sequence) == 25
    assert len(gene_models) >= 1


def test_parse_genbank_join_location(tmp_path):
    p = tmp_path / "a.gb"
    p.write_text(GENBANK)
    _, gene_models = parse_genbank(str(p))[0]
    gm = gene_models[0]
    assert gm.strand == "+"
    assert len(gm.cds_intervals) == 2
    assert sorted(iv.start for iv in gm.cds_intervals) == [1, 20]


# ─────────────────────────────────────────────────────────────────────────────
# Regression tests for six verified parser bugs
# ─────────────────────────────────────────────────────────────────────────────

def _parse_text(tmp_path, text):
    """Write a GenBank record to a temp file and parse it."""
    p = tmp_path / "rec.gb"
    p.write_text(text)
    return parse_genbank(str(p))


def test_bug1_minus_strand_partiality_inverted():
    """Bug #1: partiality must be mapped strand-aware.

    On the minus strand the 5' end is the HIGH coordinate, so a '<' before the
    low coordinate marks a 3'-partial (not 5'-partial) feature.
    """
    intervals, strand, p5, p3 = _parse_location("complement(<1..500)")
    assert strand == "-"
    assert p5 is False
    assert p3 is True
    assert intervals == [(1, 500)]

    # Plus strand must be unchanged.
    _, s2, p5b, p3b = _parse_location("<100..500")
    assert (s2, p5b, p3b) == ("+", True, False)
    _, s3, p5c, p3c = _parse_location("100..>500")
    assert (s3, p5c, p3c) == ("+", False, True)


def test_bug4_join_complement_and_order_locations():
    """Bug #4: inner complement() wrappers and order() must be handled."""
    ivs, strand, _, _ = _parse_location(
        "join(complement(300..500),complement(100..200))")
    assert strand == "-"
    assert len(ivs) == 2
    assert sorted(ivs) == [(100, 200), (300, 500)]

    ivs2, strand2, _, _ = _parse_location("order(1..2,4..5)")
    assert strand2 == "+"
    assert len(ivs2) == 2
    assert sorted(ivs2) == [(1, 2), (4, 5)]

    # Previously-passing forms must still work.
    ivs3, s3, _, _ = _parse_location("complement(join(100..200,300..500))")
    assert s3 == "-"
    assert sorted(ivs3) == [(100, 200), (300, 500)]
    ivs4, s4, _, _ = _parse_location("join(1..9,20..25)")
    assert s4 == "+"
    assert sorted(ivs4) == [(1, 9), (20, 25)]


def test_bug2_iupac_ambiguity_codes_preserved(tmp_path):
    """Bug #2: IUPAC ambiguity codes must survive ORIGIN cleaning."""
    text = (
        "LOCUS       seq2                      20 bp    DNA     linear   PLN 01-JAN-2020\n"
        "DEFINITION  test sequence.\n"
        "ACCESSION   seq2\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..20\n"
        '                     /organism="Arabidopsis halleri"\n'
        '                     /mol_type="genomic DNA"\n'
        "ORIGIN\n"
        "        1 acgtrymksw bdhvnacgtn\n"
        "//\n"
    )
    rec, _ = _parse_text(tmp_path, text)[0]
    assert len(rec.sequence) == 20
    assert rec.sequence == "ACGTRYMKSWBDHVNACGTN"


def test_bug3_codon_start_before_origin_preserved(tmp_path):
    """Bug #3: an unquoted /codon_start=2 just before ORIGIN must survive."""
    text = (
        "LOCUS       seq3                      25 bp    DNA     linear   PLN 01-JAN-2020\n"
        "DEFINITION  test sequence.\n"
        "ACCESSION   seq3\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..25\n"
        '                     /organism="Arabidopsis halleri"\n'
        '                     /mol_type="genomic DNA"\n'
        "     gene            1..25\n"
        '                     /gene="G3"\n'
        "     CDS             1..25\n"
        '                     /gene="G3"\n'
        '                     /product="P3"\n'
        "                     /codon_start=2\n"
        "ORIGIN\n"
        "        1 atgaaacgtg taaaaaaagg ggtaa\n"
        "//\n"
    )
    _, models = _parse_text(tmp_path, text)[0]
    assert len(models) == 1
    assert models[0].qualifiers.get("codon_start") == "2"


def test_bug5_valueless_pseudo_qualifier_kept(tmp_path):
    """Bug #5: a valueless /pseudo qualifier must be retained on the model."""
    text = (
        "LOCUS       seq5                      25 bp    DNA     linear   PLN 01-JAN-2020\n"
        "DEFINITION  test sequence.\n"
        "ACCESSION   seq5\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..25\n"
        '                     /organism="Arabidopsis halleri"\n'
        '                     /mol_type="genomic DNA"\n'
        "     gene            1..25\n"
        '                     /gene="G5"\n'
        "     CDS             1..25\n"
        '                     /gene="G5"\n'
        "                     /pseudo\n"
        '                     /product="P5"\n'
        "ORIGIN\n"
        "        1 atgaaacgtg taaaaaaagg ggtaa\n"
        "//\n"
    )
    _, models = _parse_text(tmp_path, text)[0]
    assert len(models) == 1
    assert "pseudo" in models[0].qualifiers


def test_bug6_escaped_double_quotes_unescaped(tmp_path):
    """Bug #6: NCBI-escaped doubled quotes ("") must unescape to a single "."""
    text = (
        "LOCUS       seq6                      25 bp    DNA     linear   PLN 01-JAN-2020\n"
        "DEFINITION  test sequence.\n"
        "ACCESSION   seq6\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..25\n"
        '                     /organism="Arabidopsis halleri"\n'
        '                     /mol_type="genomic DNA"\n'
        "     gene            1..25\n"
        '                     /gene="G6"\n'
        "     CDS             1..25\n"
        '                     /gene="G6"\n'
        '                     /product="P6"\n'
        '                     /note="contains ""TATA"" box"\n'
        "ORIGIN\n"
        "        1 atgaaacgtg taaaaaaagg ggtaa\n"
        "//\n"
    )
    _, models = _parse_text(tmp_path, text)[0]
    assert len(models) == 1
    assert models[0].qualifiers.get("note") == 'contains "TATA" box'

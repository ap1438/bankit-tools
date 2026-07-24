"""Smoke tests for lib/genbank_parser.py."""

from lib.genbank_parser import parse_genbank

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

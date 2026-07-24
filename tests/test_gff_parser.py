"""Smoke tests for lib/gff_parser.py."""

from lib.gff_parser import parse_gff, detect_format

# Spec-compliant GFF3: a multi-segment CDS shares one ID across its two lines.
GFF3 = """##gff-version 3
seq1\tsrc\tgene\t1\t25\t.\t+\t.\tID=gene1;gene_biotype=protein_coding
seq1\tsrc\tmRNA\t1\t25\t.\t+\t.\tID=mrna1;Parent=gene1
seq1\tsrc\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=mrna1
seq1\tsrc\tCDS\t20\t25\t.\t+\t0\tID=cds1;Parent=mrna1
##FASTA
>seq1
ATGAAACGTGTAAAAAAAGGGGTAA
"""

# CDS/exon referenced by Parent only, with no ID of their own.
GFF3_NO_CDS_ID = """##gff-version 3
seq1\tsrc\tgene\t1\t25\t.\t+\t.\tID=gene1;gene_biotype=protein_coding
seq1\tsrc\tmRNA\t1\t25\t.\t+\t.\tID=mrna1;Parent=gene1
seq1\tsrc\tCDS\t1\t9\t.\t+\t0\tParent=mrna1
seq1\tsrc\tCDS\t20\t25\t.\t+\t0\tParent=mrna1
##FASTA
>seq1
ATGAAACGTGTAAAAAAAGGGGTAA
"""


def test_detect_format_gff3(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text(GFF3)
    assert detect_format(str(p)) == "gff3"


def test_parse_gff3_with_embedded_fasta(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text(GFF3)
    seqs, gms = parse_gff(str(p))
    assert "seq1" in seqs
    assert len(seqs["seq1"]) == 25
    assert len(gms) >= 1
    gm = gms[0]
    assert gm.seq_id == "seq1"
    assert gm.strand == "+"
    assert len(gm.cds_intervals) == 2
    starts = sorted(iv.start for iv in gm.cds_intervals)
    assert starts == [1, 20]


def test_multisegment_cds_shared_id(tmp_path):
    """Regression: multi-segment CDS sharing one ID must keep both segments."""
    p = tmp_path / "shared.gff3"
    p.write_text(GFF3)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    ivs = sorted((iv.start, iv.stop) for iv in gms[0].cds_intervals)
    assert ivs == [(1, 9), (20, 25)]


def test_cds_by_parent_without_id(tmp_path):
    """Regression: CDS referenced only by Parent (no ID) must not be dropped."""
    p = tmp_path / "noid.gff3"
    p.write_text(GFF3_NO_CDS_ID)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    ivs = sorted((iv.start, iv.stop) for iv in gms[0].cds_intervals)
    assert ivs == [(1, 9), (20, 25)]

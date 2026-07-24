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


# ─────────────────────────────────────────────────────────────────────────────
# Bug 1 — detect_format must not misclassify GTF as GFF3
# ─────────────────────────────────────────────────────────────────────────────

# A GTF whose attribute column carries db_xref "GeneID=999": the substring
# "ID=" must NOT route this into the GFF3 parser (which would drop everything).
GTF_GENEID_DBXREF = (
    'seq1\tsrc\tCDS\t100\t200\t.\t+\t0\t'
    'gene_id "g1"; transcript_id "t1"; db_xref "GeneID=999";\n'
    'seq1\tsrc\tCDS\t300\t400\t.\t+\t0\t'
    'gene_id "g1"; transcript_id "t1"; db_xref "GeneID=999";\n'
)

# A GTF preceded by a UCSC "track" directive line (fewer than 9 columns): the
# directive must be skipped, not used to decide the format.
GTF_WITH_TRACK_LINE = (
    'track name=genes description="test track"\n'
    'seq1\tsrc\tCDS\t100\t200\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
)


def test_detect_gtf_with_geneid_dbxref(tmp_path):
    """Regression: `db_xref "GeneID=999"` contains 'ID=' but is still GTF."""
    p = tmp_path / "dbxref.gtf"
    p.write_text(GTF_GENEID_DBXREF)
    assert detect_format(str(p)) == "gtf"
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    ivs = sorted((iv.start, iv.stop) for iv in gms[0].cds_intervals)
    assert ivs == [(100, 200), (300, 400)]


def test_detect_gtf_after_track_line(tmp_path):
    """Regression: a leading track/browser line must not misroute GTF -> GFF2."""
    p = tmp_path / "track.gtf"
    p.write_text(GTF_WITH_TRACK_LINE)
    assert detect_format(str(p)) == "gtf"


# ─────────────────────────────────────────────────────────────────────────────
# Bug 2 — GFF2 isoforms of one gene must not be merged into one model
# ─────────────────────────────────────────────────────────────────────────────

GFF2_ISOFORMS = (
    'seq1\tsrc\tCDS\t100\t200\t.\t+\t0\tgene_id "G1"; isoform "a";\n'
    'seq1\tsrc\tCDS\t300\t400\t.\t+\t0\tgene_id "G1"; isoform "b";\n'
)


def test_gff2_isoforms_not_merged(tmp_path):
    """Regression: two isoforms of gene G1 -> two models, non-overlapping CDS."""
    p = tmp_path / "iso.gff2"
    p.write_text(GFF2_ISOFORMS)
    _, gms = parse_gff(str(p), fmt="gff2")
    assert len(gms) == 2
    assert all(len(gm.cds_intervals) == 1 for gm in gms)
    spans = sorted((gm.cds_intervals[0].start, gm.cds_intervals[0].stop)
                   for gm in gms)
    assert spans == [(100, 200), (300, 400)]
    assert spans[0][1] < spans[1][0]      # the two models' CDS do not overlap


# ─────────────────────────────────────────────────────────────────────────────
# Bug 3 — GTF stop_codon features must be folded into the CDS
# ─────────────────────────────────────────────────────────────────────────────

GTF_STOP_CODON_PLUS = (
    'seq1\tsrc\tCDS\t100\t200\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
    'seq1\tsrc\tstop_codon\t201\t203\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
)

GTF_STOP_CODON_MINUS = (
    'seq1\tsrc\tCDS\t100\t200\t.\t-\t0\tgene_id "g2"; transcript_id "t2";\n'
    'seq1\tsrc\tstop_codon\t97\t99\t.\t-\t0\tgene_id "g2"; transcript_id "t2";\n'
)


def test_gtf_stop_codon_folded_plus(tmp_path):
    """Regression: plus-strand stop_codon extends the terminal CDS (100..203)."""
    p = tmp_path / "stop.gtf"
    p.write_text(GTF_STOP_CODON_PLUS)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    ivs = sorted((iv.start, iv.stop) for iv in gms[0].cds_intervals)
    assert ivs == [(100, 203)]


def test_gtf_stop_codon_folded_minus(tmp_path):
    """Regression: minus-strand stop_codon extends the low-coord CDS start."""
    p = tmp_path / "stop_minus.gtf"
    p.write_text(GTF_STOP_CODON_MINUS)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    ivs = sorted((iv.start, iv.stop) for iv in gms[0].cds_intervals)
    assert ivs == [(97, 200)]


# ─────────────────────────────────────────────────────────────────────────────
# Bug 4 — GFF2 gene-name fallback must not capture the keyword
# ─────────────────────────────────────────────────────────────────────────────

GFF2_SEQUENCE_ATTR = 'seq1\tsrc\tCDS\t10\t60\t.\t+\t0\tSequence "BAC1"\n'


def test_gff2_gene_name_fallback_quoted(tmp_path):
    """Regression: `Sequence "BAC1"` -> gene name 'BAC1', not 'Sequence BAC1'."""
    p = tmp_path / "bac.gff2"
    p.write_text(GFF2_SEQUENCE_ATTR)
    _, gms = parse_gff(str(p), fmt="gff2")
    assert len(gms) == 1
    assert gms[0].gene_id == "BAC1"
    assert gms[0].qualifiers["gene"] == "BAC1"


# ─────────────────────────────────────────────────────────────────────────────
# Bug 5 — a non-zero phase on the 5'-most CDS sets is_partial_5 + codon_start
# ─────────────────────────────────────────────────────────────────────────────

GTF_PHASE_PLUS = (
    'seq1\tsrc\tCDS\t100\t200\t.\t+\t2\tgene_id "g1"; transcript_id "t1";\n'
    'seq1\tsrc\tCDS\t300\t400\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
)

GTF_PHASE_MINUS = (
    'seq1\tsrc\tCDS\t100\t200\t.\t-\t0\tgene_id "g2"; transcript_id "t2";\n'
    'seq1\tsrc\tCDS\t300\t400\t.\t-\t2\tgene_id "g2"; transcript_id "t2";\n'
)

GFF3_PHASE = (
    "##gff-version 3\n"
    "seq1\tsrc\tgene\t100\t400\t.\t+\t.\tID=gene1\n"
    "seq1\tsrc\tmRNA\t100\t400\t.\t+\t.\tID=mrna1;Parent=gene1\n"
    "seq1\tsrc\tCDS\t100\t200\t.\t+\t2\tID=cds1;Parent=mrna1\n"
    "seq1\tsrc\tCDS\t300\t400\t.\t+\t0\tID=cds1;Parent=mrna1\n"
)

GFF2_PHASE = (
    'seq1\tsrc\tCDS\t100\t200\t.\t+\t2\tgene_id "G9";\n'
    'seq1\tsrc\tCDS\t300\t400\t.\t+\t0\tgene_id "G9";\n'
)


def test_gtf_phase_sets_partial5_and_codon_start(tmp_path):
    """Regression: 5' CDS with frame 2 -> is_partial_5 True, codon_start '3'."""
    p = tmp_path / "phase.gtf"
    p.write_text(GTF_PHASE_PLUS)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    assert gms[0].is_partial_5 is True
    assert gms[0].qualifiers.get("codon_start") == "3"


def test_gtf_phase_minus_uses_highest_coord(tmp_path):
    """Regression: on minus strand the 5'-most CDS is the highest-coord one."""
    p = tmp_path / "phase_minus.gtf"
    p.write_text(GTF_PHASE_MINUS)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    assert gms[0].is_partial_5 is True
    assert gms[0].qualifiers.get("codon_start") == "3"


def test_gff3_phase_sets_partial5(tmp_path):
    """Regression: phase-based 5' partiality also applies to the GFF3 parser."""
    p = tmp_path / "phase.gff3"
    p.write_text(GFF3_PHASE)
    _, gms = parse_gff(str(p))
    assert len(gms) == 1
    assert gms[0].is_partial_5 is True
    assert gms[0].qualifiers.get("codon_start") == "3"


def test_gff2_phase_sets_partial5(tmp_path):
    """Regression: phase-based 5' partiality also applies to the GFF2 parser."""
    p = tmp_path / "phase.gff2"
    p.write_text(GFF2_PHASE)
    _, gms = parse_gff(str(p), fmt="gff2")
    assert len(gms) == 1
    assert gms[0].is_partial_5 is True
    assert gms[0].qualifiers.get("codon_start") == "3"

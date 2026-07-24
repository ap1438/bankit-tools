"""Smoke tests for lib/feature_writer.py and lib/fasta_utils defline building."""

from lib.models import GeneModel, CDSInterval, ExonInterval
from lib.feature_writer import (write_feature_table, write_protein_fasta,
                                _get_protein)
from lib.fasta_utils import format_bankit_defline
from lib.ncbi_validator import validate_feature_table


def _gm(strand="+"):
    return GeneModel(
        gene_id="G1", transcript_id="G1.t1", seq_id="seq1", strand=strand,
        gene_start=1, gene_stop=25,
        cds_intervals=[CDSInterval(1, 9), CDSInterval(20, 25)],
        exon_intervals=[ExonInterval(1, 9), ExonInterval(20, 25)],
        qualifiers={"gene": "G1", "product": "Ptest"},
    )


def test_write_feature_table_plus(tmp_path):
    out = str(tmp_path / "out.tbl")
    write_feature_table([_gm("+")], out)
    text = open(out).read()
    assert text.startswith(">Feature seq1")
    assert "\tCDS" in text
    assert "\tgene\tG1" in text
    # written table must itself validate without errors
    assert validate_feature_table(out).errors == []


def test_write_feature_table_minus_order(tmp_path):
    out = str(tmp_path / "out.tbl")
    write_feature_table([_gm("-")], out)
    lines = open(out).read().splitlines()
    # first CDS interval line on minus strand has start > stop
    cds_idx = next(i for i, l in enumerate(lines) if l.endswith("\tCDS"))
    a, b = lines[cds_idx].split("\t")[:2]
    assert int(a) > int(b)
    assert validate_feature_table(out).errors == []


def test_format_bankit_defline_order_and_modifiers():
    d = format_bankit_defline(
        "seq1", "Arabidopsis halleri", mol_type="genomic DNA",
        description="genomic sequence", isolate="X", collection_date="2015")
    assert d.startswith(">seq1 [organism=Arabidopsis halleri] [mol_type=genomic DNA]")
    assert "[isolate=X]" in d
    assert "[collection_date=2015]" in d


# ── Tier 2: geo_loc_name emission + date normalisation ──────────────────────

def test_country_input_emitted_as_geo_loc_name():
    d = format_bankit_defline("s", "Org", country="Germany:Harz mountains")
    assert "[geo_loc_name=Germany: Harz mountains]" in d   # renamed + spaced
    assert "[country=" not in d


def test_geo_loc_name_input_kept():
    d = format_bankit_defline("s", "Org", geo_loc_name="Italy: Lombardy")
    assert "[geo_loc_name=Italy: Lombardy]" in d


def test_collection_date_month_titlecased():
    d = format_bankit_defline("s", "Org", collection_date="03-JUN-2011")
    assert "[collection_date=03-Jun-2011]" in d


def test_numeric_collection_date_unchanged():
    d = format_bankit_defline("s", "Org", collection_date="2015")
    assert "[collection_date=2015]" in d


# ── Regression: codon_start derived from CDSInterval.phase (GFF/GTF path) ────

def _partial5_gm():
    """5'-partial CDS whose frame lives only in CDSInterval.phase (=1),
    with NO codon_start qualifier — mimics the GFF/GTF parser path."""
    return GeneModel(
        gene_id="P1", transcript_id="P1.t1", seq_id="seq1", strand="+",
        gene_start=1, gene_stop=10,
        cds_intervals=[CDSInterval(1, 10, phase=1)],
        coding_seq="AATGAAACGT",
        is_partial_5=True,
        qualifiers={"gene": "P1", "product": "Ptest"},
    )


def test_codon_start_derived_from_phase_written_to_tbl(tmp_path):
    # (a) phase=1 → codon_start 2 must appear in the CDS block, even though
    # the model carries no codon_start qualifier.
    out = str(tmp_path / "partial.tbl")
    write_feature_table([_partial5_gm()], out)
    text = open(out).read()
    assert "\t\t\tcodon_start\t2\n" in text
    assert "\t\t\tcodon_start\t1\n" not in text   # frame-1 would be wrong


def test_codon_start_derived_from_phase_protein_frame():
    # (b) protein must translate in frame 2 (MKR), not frame 1 (NET).
    prot = _get_protein(_partial5_gm(), None)
    assert prot == "MKR"
    assert prot != "NET"


def test_complete_cds_phase0_unchanged(tmp_path):
    # A normal complete CDS (phase 0, no qualifier) is untouched: no
    # codon_start line is emitted and it translates in frame 1.
    gm = GeneModel(
        gene_id="C1", transcript_id="C1.t1", seq_id="seq1", strand="+",
        gene_start=1, gene_stop=9,
        cds_intervals=[CDSInterval(1, 9, phase=0)],
        coding_seq="ATGAAATAA",
        qualifiers={"gene": "C1", "product": "Ptest"},
    )
    out = str(tmp_path / "complete.tbl")
    write_feature_table([gm], out)
    text = open(out).read()
    assert "codon_start" not in text
    assert _get_protein(gm, None) == "MK"          # frame 1


# ── Regression: protein SeqIDs unique per isoform (transcript_id, not gene_id) ──

def _iso_gm(tid):
    return GeneModel(
        gene_id="G9", transcript_id=tid, seq_id="seq1", strand="+",
        gene_start=1, gene_stop=9,
        cds_intervals=[CDSInterval(1, 9)],
        protein_seq="MK",
        qualifiers={"gene": "G9", "product": "P"},
    )


def test_protein_fasta_unique_ids_per_isoform(tmp_path):
    # Two isoforms of gene G9 must get DISTINCT protein SeqIDs
    # (…_G9.t1 / …_G9.t2), not two identical …_G9 that NCBI would reject.
    out = str(tmp_path / "prot.faa")
    write_protein_fasta([_iso_gm("G9.t1"), _iso_gm("G9.t2")], out)
    ids = [l.split()[0] for l in open(out).read().splitlines()
           if l.startswith(">")]
    assert ids == [">seq1_G9.t1", ">seq1_G9.t2"]
    assert len(set(ids)) == 2

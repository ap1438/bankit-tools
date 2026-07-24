"""Smoke tests for lib/feature_writer.py and lib/fasta_utils defline building."""

from lib.models import GeneModel, CDSInterval, ExonInterval
from lib.feature_writer import write_feature_table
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

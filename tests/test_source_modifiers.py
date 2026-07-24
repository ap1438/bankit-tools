"""Tests for source_modifiers.py (check / fix / table)."""

import source_modifiers as sm


DEF_COUNTRY = (">seq1 [organism=Arabidopsis halleri] [mol_type=genomic DNA] "
               "[isolate=T1] [collection_date=03-JUN-2011] [country=Germany:Harz] "
               "genomic sequence.")


def _write(tmp_path, deflines, seq="ACGTACGT"):
    p = tmp_path / "in.fasta"
    with open(p, "w") as fh:
        for d in deflines:
            fh.write(d + "\n" + seq + "\n")
    return str(p)


# ── parsing ─────────────────────────────────────────────────────────────────

def test_record_parse():
    r = sm.Record(DEF_COUNTRY)
    assert r.seq_id == "seq1"
    assert r.organism == "Arabidopsis halleri"
    assert r.mods["isolate"] == "T1"
    assert r.description == "genomic sequence."


def test_canonical_mods_country_to_geo():
    r = sm.Record(DEF_COUNTRY)
    cm = r.canonical_mods()
    assert cm["geo_loc_name"] == "Germany: Harz"      # renamed + spaced
    assert "country" not in cm
    assert cm["collection_date"] == "03-Jun-2011"      # normalised


def test_canonical_defline_emits_geo_loc_name():
    d = sm.Record(DEF_COUNTRY).canonical_defline()
    assert "[geo_loc_name=Germany: Harz]" in d
    assert "[country=" not in d


# ── readiness ────────────────────────────────────────────────────────────────

def test_missing_required_clean():
    assert sm.Record(DEF_COUNTRY).missing_required() == []


def test_missing_required_detects_gaps():
    d = ">s [organism=Arabidopsis halleri] [mol_type=genomic DNA] genomic sequence."
    miss = sm.Record(d).missing_required()
    assert "collection_date" in miss
    assert "geo_loc_name" in miss
    assert "unique-id" in miss


def test_issues_multiple_isolates():
    d = (">s [organism=Arabidopsis halleri] [isolate=A] [isolate=B] "
         "[collection_date=2015] [country=Germany] genomic sequence.")
    iss = sm.Record(d).issues()
    assert any("MultipleIsolates" in i for i in iss)


def test_issues_organism_in_geo():
    d = (">s [organism=Arabidopsis halleri] [isolate=A] [collection_date=2015] "
         "[geo_loc_name=Arabidopsis halleri] genomic sequence.")
    iss = sm.Record(d).issues()
    assert any("looks like an organism" in i for i in iss)


# ── modes ────────────────────────────────────────────────────────────────────

def test_mode_check_ready_and_missing(tmp_path, capsys):
    ready = _write(tmp_path, [DEF_COUNTRY])
    assert sm.mode_check(sm.read_records(ready)) is True
    bad = _write(tmp_path, [">s [organism=Arabidopsis halleri] genomic sequence."])
    assert sm.mode_check(sm.read_records(bad)) is False


def test_mode_fix_writes_and_refuses_overwrite(tmp_path):
    src = _write(tmp_path, [DEF_COUNTRY])
    out = str(tmp_path / "fixed.fasta")
    assert sm.mode_fix(sm.read_records(src), out, src) is True
    txt = open(out).read()
    assert "[geo_loc_name=Germany: Harz]" in txt
    assert "ACGTACGT" in txt                       # sequence preserved
    # refuses to overwrite the input file
    assert sm.mode_fix(sm.read_records(src), src, src) is False


def test_mode_table_columns_and_values(tmp_path):
    src = _write(tmp_path, [DEF_COUNTRY])
    out = str(tmp_path / "t.tsv")
    sm.mode_table(sm.read_records(src), out)
    lines = open(out).read().splitlines()
    header = lines[0].split("\t")
    assert header[0] == "Sequence_ID" and "geo_loc_name" in header
    assert "db_xref" not in header                 # excluded
    row = dict(zip(header, lines[1].split("\t")))
    assert row["geo_loc_name"] == "Germany: Harz"
    assert row["collection_date"] == "03-Jun-2011"


# ── CLI integration ──────────────────────────────────────────────────────────

def test_main_exit_codes(tmp_path):
    ok = _write(tmp_path, [DEF_COUNTRY])
    assert sm.main(["--nuc", ok]) == 0
    bad = _write(tmp_path, [">s [organism=Arabidopsis halleri] genomic sequence."])
    assert sm.main(["--nuc", bad]) == 1
    assert sm.main(["--nuc", str(tmp_path / "nope.fasta")]) == 2

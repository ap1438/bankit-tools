"""
Regression tests for lib/augustus_parser.py.

AUGUSTUS restarts gene/transcript IDs (g1, g1.t1, ...) INDEPENDENTLY for each
input sequence, so the SAME IDs recur across sequences.  These tests pin the
three bugs that came from treating those IDs as globally unique:

  1. multi-sequence gene merge  (parse_augustus_output)
  2. filter_primary_isoforms dropping cross-sequence genes
  3. gene span ignoring the captured transcript span (UTR-bearing genes)

plus the behaviours that must stay correct (multi-CDS append, minus-strand
ordering, codon_start = phase + 1, attribute parsing, inline-sequence
extraction).

All input is synthetic AUGUSTUS GFF text written to tmp_path.
"""

from lib.augustus_parser import parse_augustus_output, filter_primary_isoforms
from lib.models import GeneModel, CDSInterval


# ─────────────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────────────

def _row(seqid, feature, start, end, strand, frame, attr, score="."):
    """One tab-separated AUGUSTUS GFF line."""
    return "\t".join([seqid, "AUGUSTUS", feature, str(start), str(end),
                      str(score), strand, str(frame), attr])


def _tx_attr(gene="g1", tx="g1.t1"):
    """CDS/codon attribute column: transcript_id "g1.t1"; gene_id "g1";"""
    return 'transcript_id "%s"; gene_id "%s";' % (tx, gene)


def _write(tmp_path, text, name="aug.gff"):
    p = tmp_path / name
    p.write_text(text if text.endswith("\n") else text + "\n")
    return str(p)


def _cds(gm):
    return sorted((iv.start, iv.stop) for iv in gm.cds_intervals)


def _by_seq(gms):
    return {gm.seq_id: gm for gm in gms}


# ─────────────────────────────────────────────────────────────────────────────
# Bug 1 — multi-sequence gene merge
# ─────────────────────────────────────────────────────────────────────────────

def test_multiseq_same_ids_not_merged(tmp_path):
    """Two sequences that both use g1 / g1.t1 must yield two separate models,
    each with its own seq_id, gene span, and CDS intervals (not one merged)."""
    text = "\n".join([
        # Seq1: gene 100..800, two CDS
        _row("Seq1", "gene",        100, 800, "+", ".", "g1"),
        _row("Seq1", "transcript",  100, 800, "+", ".", "g1.t1"),
        _row("Seq1", "start_codon", 100, 102, "+", 0,   _tx_attr()),
        _row("Seq1", "CDS",         100, 300, "+", 0,   _tx_attr()),
        _row("Seq1", "CDS",         600, 800, "+", 0,   _tx_attr()),
        _row("Seq1", "stop_codon",  798, 800, "+", 0,   _tx_attr()),
        # Seq2: SAME ids, different coordinates
        _row("Seq2", "gene",        1000, 1800, "+", ".", "g1"),
        _row("Seq2", "transcript",  1000, 1800, "+", ".", "g1.t1"),
        _row("Seq2", "start_codon", 1000, 1002, "+", 0,   _tx_attr()),
        _row("Seq2", "CDS",         1000, 1300, "+", 0,   _tx_attr()),
        _row("Seq2", "CDS",         1600, 1800, "+", 0,   _tx_attr()),
        _row("Seq2", "stop_codon",  1798, 1800, "+", 0,   _tx_attr()),
    ])
    gms = parse_augustus_output(_write(tmp_path, text))

    assert len(gms) == 2
    by = _by_seq(gms)
    assert set(by) == {"Seq1", "Seq2"}

    s1, s2 = by["Seq1"], by["Seq2"]
    assert s1.gene_id == "g1" and s1.transcript_id == "g1.t1"
    assert s2.gene_id == "g1" and s2.transcript_id == "g1.t1"

    # Each keeps its OWN gene span (Seq2 must not overwrite Seq1).
    assert (s1.gene_start, s1.gene_stop) == (100, 800)
    assert (s2.gene_start, s2.gene_stop) == (1000, 1800)

    # Each keeps its OWN CDS (intervals not appended across sequences).
    assert _cds(s1) == [(100, 300), (600, 800)]
    assert _cds(s2) == [(1000, 1300), (1600, 1800)]


def test_multiseq_inline_sequences_attach_per_sequence(tmp_path):
    """Inline coding/protein sequences must attach to the transcript on the
    correct sequence, even though both reuse g1.t1 (guards current_key)."""
    text = "\n".join([
        _row("Seq1", "transcript", 1, 9, "+", ".", "g1.t1"),
        _row("Seq1", "CDS",        1, 9, "+", 0,   _tx_attr()),
        "# coding sequence = [AAAAAA]",
        "# protein sequence = [KK*]",
        _row("Seq2", "transcript", 1, 9, "+", ".", "g1.t1"),
        _row("Seq2", "CDS",        1, 9, "+", 0,   _tx_attr()),
        "# coding sequence = [CCCCCC]",
        "# protein sequence = [PP*]",
    ])
    by = _by_seq(parse_augustus_output(_write(tmp_path, text)))
    assert by["Seq1"].coding_seq == "AAAAAA"
    assert by["Seq1"].protein_seq == "KK"      # trailing '*' stripped
    assert by["Seq2"].coding_seq == "CCCCCC"
    assert by["Seq2"].protein_seq == "PP"


# ─────────────────────────────────────────────────────────────────────────────
# Bug 2 — filter_primary_isoforms drops cross-sequence genes
# ─────────────────────────────────────────────────────────────────────────────

def _gm(seq_id, gene_id, tx):
    return GeneModel(gene_id=gene_id, transcript_id=tx, seq_id=seq_id,
                     strand="+", gene_start=1, gene_stop=9,
                     cds_intervals=[CDSInterval(1, 9, 0)])


def test_filter_primary_keeps_cross_sequence_genes():
    """Two different genes both named g1 on different sequences: keep both."""
    kept = filter_primary_isoforms([_gm("Seq1", "g1", "g1.t1"),
                                    _gm("Seq2", "g1", "g1.t1")])
    assert len(kept) == 2
    assert {g.seq_id for g in kept} == {"Seq1", "Seq2"}


def test_filter_primary_dedups_isoforms_within_sequence():
    """Real isoforms (same seq_id + gene_id) still collapse to the first."""
    kept = filter_primary_isoforms([_gm("Seq1", "g1", "g1.t1"),
                                    _gm("Seq1", "g1", "g1.t2")])
    assert len(kept) == 1
    assert kept[0].transcript_id == "g1.t1"


# ─────────────────────────────────────────────────────────────────────────────
# Bug 3 — gene span ignores captured transcript span
# ─────────────────────────────────────────────────────────────────────────────

def test_gene_span_uses_transcript_span_when_no_gene_line(tmp_path):
    """transcript 50..900 with CDS 100..300 + 700..800 and NO gene line must
    give gene span (50, 900) — the mRNA span — not the CDS extent (100, 800)."""
    text = "\n".join([
        _row("Seq1", "transcript", 50, 900, "+", ".", "g1.t1"),
        _row("Seq1", "CDS",        100, 300, "+", 0, _tx_attr()),
        _row("Seq1", "CDS",        700, 800, "+", 0, _tx_attr()),
    ])
    gms = parse_augustus_output(_write(tmp_path, text))
    assert len(gms) == 1
    assert (gms[0].gene_start, gms[0].gene_stop) == (50, 900)


def test_gene_span_prefers_explicit_gene_line(tmp_path):
    """An explicit gene line wins over both transcript span and CDS extent."""
    text = "\n".join([
        _row("Seq1", "gene",       40, 950, "+", ".", "g1"),
        _row("Seq1", "transcript", 50, 900, "+", ".", "g1.t1"),
        _row("Seq1", "CDS",        100, 300, "+", 0, _tx_attr()),
        _row("Seq1", "CDS",        700, 800, "+", 0, _tx_attr()),
    ])
    gms = parse_augustus_output(_write(tmp_path, text))
    assert (gms[0].gene_start, gms[0].gene_stop) == (40, 950)


def test_gene_span_falls_back_to_cds_extent(tmp_path):
    """No gene line AND no transcript line → gene span is the CDS min/max."""
    text = "\n".join([
        _row("Seq1", "CDS", 100, 300, "+", 0, _tx_attr()),
        _row("Seq1", "CDS", 700, 800, "+", 0, _tx_attr()),
    ])
    gms = parse_augustus_output(_write(tmp_path, text))
    assert len(gms) == 1
    assert (gms[0].gene_start, gms[0].gene_stop) == (100, 800)


# ─────────────────────────────────────────────────────────────────────────────
# Preserved behaviour — must not regress
# ─────────────────────────────────────────────────────────────────────────────

def test_multiple_cds_appended_not_overwritten(tmp_path):
    """Several CDS lines for one transcript accumulate, not overwrite."""
    text = "\n".join([
        _row("Seq1", "gene",       100, 800, "+", ".", "g1"),
        _row("Seq1", "transcript", 100, 800, "+", ".", "g1.t1"),
        _row("Seq1", "CDS",        100, 200, "+", 0, _tx_attr()),
        _row("Seq1", "CDS",        400, 500, "+", 0, _tx_attr()),
        _row("Seq1", "CDS",        700, 800, "+", 0, _tx_attr()),
    ])
    gms = parse_augustus_output(_write(tmp_path, text))
    assert len(gms) == 1
    assert _cds(gms[0]) == [(100, 200), (400, 500), (700, 800)]


def test_minus_strand_codon_start_from_phase(tmp_path):
    """Minus strand: the 5'-most CDS is the largest-coordinate interval; a
    5'-partial gene derives codon_start = phase + 1 from it (phase 2 -> 3)."""
    text = "\n".join([
        _row("Seq1", "transcript", 100, 800, "-", ".", "g1.t1"),
        _row("Seq1", "stop_codon", 100, 102, "-", 0, _tx_attr()),   # 3' end
        _row("Seq1", "CDS",        100, 300, "-", 0, _tx_attr()),
        _row("Seq1", "CDS",        700, 800, "-", 2, _tx_attr()),   # 5'-most
        # no start_codon -> 5'-partial
    ])
    gms = parse_augustus_output(_write(tmp_path, text))
    gm = gms[0]
    assert gm.strand == "-"
    assert gm.is_partial_5 is True
    assert gm.is_partial_3 is False          # stop_codon present
    assert gm.qualifiers.get("codon_start") == "3"
    # Minus-strand table ordering: descending genomic coordinate.
    ordered = [(iv.start, iv.stop) for iv in gm.cds_sorted_for_table()]
    assert ordered == [(700, 800), (100, 300)]


def test_plus_strand_codon_start_from_phase(tmp_path):
    """Plus strand: 5'-most CDS is the smallest-coordinate interval; phase 1
    on it yields codon_start = 2 for a 5'-partial gene."""
    text = "\n".join([
        _row("Seq1", "transcript", 100, 800, "+", ".", "g1.t1"),
        _row("Seq1", "CDS",        100, 300, "+", 1, _tx_attr()),   # 5'-most
        _row("Seq1", "CDS",        700, 800, "+", 0, _tx_attr()),
        # no start_codon -> 5'-partial
    ])
    gms = parse_augustus_output(_write(tmp_path, text))
    assert gms[0].qualifiers.get("codon_start") == "2"


def test_complete_gene_has_no_partial_flags_or_codon_start(tmp_path):
    """A gene with both start and stop codons is complete: no partial flags,
    no codon_start qualifier."""
    text = "\n".join([
        _row("Seq1", "gene",        100, 300, "+", ".", "g1"),
        _row("Seq1", "transcript",  100, 300, "+", ".", "g1.t1"),
        _row("Seq1", "start_codon", 100, 102, "+", 0, _tx_attr()),
        _row("Seq1", "CDS",         100, 300, "+", 0, _tx_attr()),
        _row("Seq1", "stop_codon",  298, 300, "+", 0, _tx_attr()),
    ])
    gm = parse_augustus_output(_write(tmp_path, text))[0]
    assert gm.is_partial_5 is False
    assert gm.is_partial_3 is False
    assert "codon_start" not in gm.qualifiers


def test_inline_sequence_multiline_and_protein_star_stripped(tmp_path):
    """Multi-line coding sequence is joined; protein '*' terminator stripped."""
    text = "\n".join([
        _row("Seq1", "transcript", 1, 15, "+", ".", "g1.t1"),
        _row("Seq1", "CDS",        1, 15, "+", 0, _tx_attr()),
        "# coding sequence = [ATGAAACGTGGG",
        "# TAA]",
        "# protein sequence = [MKRG*]",
    ])
    gm = parse_augustus_output(_write(tmp_path, text))[0]
    assert gm.coding_seq == "ATGAAACGTGGGTAA"
    assert gm.protein_seq == "MKRG"


def test_attribute_parsing_sets_gene_and_transcript_ids(tmp_path):
    """Quoted transcript_id/gene_id on CDS lines and the plain id on the
    transcript line resolve to the expected identifiers."""
    text = "\n".join([
        _row("Seq1", "transcript", 1, 9, "+", ".", "g2.t1"),
        _row("Seq1", "CDS",        1, 9, "+", 0, _tx_attr(gene="g2", tx="g2.t1")),
    ])
    gm = parse_augustus_output(_write(tmp_path, text))[0]
    assert gm.gene_id == "g2"
    assert gm.transcript_id == "g2.t1"
    assert gm.seq_id == "Seq1"

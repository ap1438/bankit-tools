"""
ncbi_validator.py
-----------------
Validate NCBI Submission Portal / BankIt files against NCBI rules before upload.

Severity levels
---------------
  ERROR    – blocks PASS. Format/data invalid, cannot be legitimate biology.
  CRITICAL – big, flashy warning. Almost certainly a bug, but rare biology is
             possible (trans-splicing, selenocysteine, …), so it does NOT hard-fail
             PASS unless --strict is set. Maps to NCBI errors we want surfaced loudly.
  WARNING  – should review, often stylistic or non-canonical-but-valid.
  INFO     – advisory note.

Checks performed
----------------
Feature table (.tbl):
  - begins with >Feature SeqID; correct tab structure; INSDC-valid keys
  - positive coordinates; SeqID has no spaces
  - complete CDS length divisible by 3
  - MixedStrand      (CRITICAL): a single feature with intervals on both strands
  - SeqLocOrder      (WARNING):  intervals not monotonic for the strand

Nucleotide FASTA:
  - valid deflines; [organism=]/[mol_type=]; IUPAC; no duplicate SeqIDs
  - Eukaryote required source modifiers (ERROR, --relax to downgrade):
        organism, collection_date, geo_loc_name/country, one unique identifier
  - MultipleIsolates / duplicate modifiers (ERROR)
  - geo_loc_name format + BadGeoLocNameCode heuristic (ERROR/WARNING)
  - collection_date format (WARNING)
  - DEFINITION vs [organism=] infraspecific mismatch (WARNING)
  - identical source across sequences (INFO)

Protein FASTA:
  - IUPAC; internal stop; starts with M

Cross-file consistency:
  - SeqID matching; coordinates within sequence length
  - InternalStop (CRITICAL) via full translation
  - translated CDS matches protein FASTA (ERROR)   [defect fix]
  - CDSmRNArange (CRITICAL) / CDSwithNoMRNA (WARNING): mRNA must cover CDS
  - NotSpliceConsensus GT-AG (WARNING)

Full geo_loc_name list: https://www.ncbi.nlm.nih.gov/genbank/collab/country/
"""

import re
from typing import Dict, List, Optional, Tuple

from .fasta_utils import (read_fasta, validate_fasta_file,
                          extract_cds_from_genome, translate_cds,
                          translate_cds_full, reverse_complement)
from .geo_loc_names import split_geo_loc_name, looks_like_organism, is_common


# ─────────────────────────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────────────────────────

VALID_FEATURE_KEYS = {
    'gene', 'mRNA', 'CDS', 'exon', 'intron', 'misc_feature', 'misc_RNA',
    'ncRNA', 'precursor_RNA', 'prim_transcript', 'promoter', 'repeat_region',
    'rRNA', 'stem_loop', 'tRNA', "3'UTR", "5'UTR", 'STS', 'source',
    'repeat_unit', 'mobile_element', 'LTR', 'polyA_signal', 'polyA_site',
    'sig_peptide', 'transit_peptide', 'mat_peptide', 'propeptide',
    'modified_base', 'gap', 'assembly_gap', 'regulatory', 'centromere',
    'telomere', 'operon', 'protein_bind', 'primer_bind', 'misc_binding',
    'misc_difference', 'misc_recomb', 'misc_signal', 'misc_structure',
    'unsure', 'variation', 'enhancer', 'CAAT_signal', 'GC_signal',
    'TATA_signal', '-10_signal', '-35_signal',
}

IUPAC_PROT = set('ACDEFGHIKLMNPQRSTVWYXacdefghiklmnpqrstvwyx*')

# Source modifiers that satisfy the eukaryote "unique identifier" requirement.
UNIQUE_ID_MODIFIERS = {
    'isolate', 'strain', 'clone', 'cultivar', 'specimen_voucher',
    'culture_collection', 'breed',
}

_MOD_RE = re.compile(r'\[([^=\]]+)=([^\]]*)\]')
_MONTHS = 'Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec'
_DATE_RE = re.compile(
    rf'^(\d{{4}}|(?:{_MONTHS})-\d{{4}}|\d{{1,2}}-(?:{_MONTHS})-\d{{4}}'
    rf'|\d{{4}}-\d{{2}}(?:-\d{{2}})?)$', re.IGNORECASE)
_MONTH_TITLE = {m for m in _MONTHS.split('|')}
_SUBSP_RE = re.compile(r'\b(subsp\.|var\.|f\.)\s', re.IGNORECASE)


# ─────────────────────────────────────────────────────────────────────────────
# Report
# ─────────────────────────────────────────────────────────────────────────────

class ValidationReport:
    def __init__(self):
        self.errors:    List[str] = []
        self.criticals: List[str] = []
        self.warnings:  List[str] = []
        self.info:      List[str] = []

    def error(self, msg: str):
        self.errors.append(f'[ERROR]    {msg}')

    def critical(self, msg: str):
        self.criticals.append(f'[CRITICAL] {msg}')

    def warn(self, msg: str):
        self.warnings.append(f'[WARNING]  {msg}')

    def note(self, msg: str):
        self.info.append(f'[INFO]     {msg}')

    @property
    def passed(self) -> bool:
        return len(self.errors) == 0

    def summary(self) -> str:
        lines = []
        lines.extend(self.errors)
        lines.extend(self.criticals)
        lines.extend(self.warnings)
        lines.extend(self.info)
        if not lines:
            lines.append('[INFO]     All checks passed.')
        status = 'PASS' if self.passed else 'FAIL'
        header = (f'=== Validation {status} | {len(self.errors)} error(s), '
                  f'{len(self.criticals)} critical(s), '
                  f'{len(self.warnings)} warning(s) ===')
        return '\n'.join([header] + lines)


def _parse_coord(s: str) -> Optional[int]:
    s = s.replace('<', '').replace('>', '').strip()
    try:
        return int(s)
    except ValueError:
        return None


# ─────────────────────────────────────────────────────────────────────────────
# Feature model
# ─────────────────────────────────────────────────────────────────────────────

class Feature:
    """A single feature parsed from a .tbl block."""
    def __init__(self, ftype: str, seqid: str):
        self.type = ftype
        self.seqid = seqid
        self.gene: Optional[str] = None
        self.product: Optional[str] = None
        self.codon_start = 1
        self.quals: Dict[str, str] = {}
        self.intervals: List[Tuple[int, int]] = []   # as written (c1 may be > c2)
        self.partial5 = False
        self.partial3 = False

    @property
    def norm(self) -> List[Tuple[int, int]]:
        """Intervals as (start, stop) with start <= stop."""
        return [(min(a, b), max(a, b)) for a, b in self.intervals]

    @property
    def strand(self) -> str:
        signs = {('-' if a > b else '+') for a, b in self.intervals if a != b}
        if signs == {'-'}:
            return '-'
        if signs == {'+'}:
            return '+'
        if not signs:
            return '+'
        return 'mixed'


def parse_feature_model(tbl_path: str) -> Dict[str, List[Feature]]:
    """Parse a .tbl into {seqid: [Feature, ...]}."""
    model: Dict[str, List[Feature]] = {}
    cur_seq: Optional[str] = None
    cur_feat: Optional[Feature] = None

    with open(tbl_path, 'r') as fh:
        for raw in fh:
            line = raw.rstrip('\n')
            if line.startswith('>Feature'):
                parts = line.split()
                cur_seq = parts[1] if len(parts) >= 2 else None
                if cur_seq:
                    model.setdefault(cur_seq, [])
                cur_feat = None
                continue
            if cur_seq is None or not line.strip():
                continue

            if line.startswith('\t\t\t'):                       # qualifier
                rest = line[3:]
                key, _, val = rest.partition('\t')
                key = key.strip()
                val = val.strip()
                if cur_feat is not None:
                    cur_feat.quals[key] = val
                    if key in ('gene', 'locus_tag') and cur_feat.gene is None:
                        cur_feat.gene = val
                    elif key == 'product':
                        cur_feat.product = val
                    elif key == 'codon_start' and val in ('1', '2', '3'):
                        cur_feat.codon_start = int(val)
                continue

            cols = line.split('\t')
            if len(cols) >= 3 and cols[2].strip():             # new feature
                cur_feat = Feature(cols[2].strip(), cur_seq)
                model[cur_seq].append(cur_feat)
                c1r, c2r = cols[0].strip(), cols[1].strip()
                if '<' in c1r or '<' in c2r:
                    cur_feat.partial5 = True
                if '>' in c1r or '>' in c2r:
                    cur_feat.partial3 = True
                c1, c2 = _parse_coord(c1r), _parse_coord(c2r)
                if c1 is not None and c2 is not None:
                    cur_feat.intervals.append((c1, c2))
            elif len(cols) >= 2 and cols[0].strip() and cols[1].strip():
                c1r, c2r = cols[0].strip(), cols[1].strip()
                if cur_feat is not None:
                    if '<' in c1r or '<' in c2r:
                        cur_feat.partial5 = True
                    if '>' in c1r or '>' in c2r:
                        cur_feat.partial3 = True
                    c1, c2 = _parse_coord(c1r), _parse_coord(c2r)
                    if c1 is not None and c2 is not None:
                        cur_feat.intervals.append((c1, c2))
    return model


# ─────────────────────────────────────────────────────────────────────────────
# Feature table validator (format + C1 MixedStrand + C2 SeqLocOrder)
# ─────────────────────────────────────────────────────────────────────────────

def validate_feature_table(tbl_path: str) -> ValidationReport:
    rpt = ValidationReport()
    try:
        with open(tbl_path, 'r') as fh:
            lines = fh.readlines()
    except FileNotFoundError:
        rpt.error(f'Feature table file not found: {tbl_path}')
        return rpt
    if not lines:
        rpt.error('Feature table file is empty.')
        return rpt

    current_seq_id: Optional[str] = None
    current_feature: Optional[str] = None
    cds_has_product = mrna_has_product = gene_has_name = False
    seq_ids_seen: set = set()

    for lineno, raw in enumerate(lines, 1):
        line = raw.rstrip('\n')
        if line.startswith('>Feature'):
            parts = line.split()
            if len(parts) < 2:
                rpt.error(f'Line {lineno}: >Feature line missing SeqID.')
            else:
                seq_id = parts[1]
                if ' ' in seq_id:
                    rpt.error(f'Line {lineno}: SeqID "{seq_id}" contains a space.')
                if seq_id in seq_ids_seen:
                    rpt.warn(f'Line {lineno}: Duplicate >Feature block for SeqID "{seq_id}".')
                seq_ids_seen.add(seq_id)
                current_seq_id = seq_id
            current_feature = None
            continue

        if current_seq_id is None:
            if line.strip():
                rpt.error(f'Line {lineno}: Data found before any >Feature header.')
            continue
        if not line.strip():
            continue

        if line.startswith('\t\t\t'):
            rest = line[3:]
            qkey, _, qval = rest.partition('\t')
            qkey = qkey.strip()
            if current_feature == 'CDS':
                if qkey == 'product':
                    cds_has_product = True
                if qkey == 'codon_start' and qval.strip() not in ('1', '2', '3'):
                    rpt.error(f'Line {lineno}: codon_start must be 1, 2, or 3; got "{qval.strip()}".')
            if current_feature == 'mRNA' and qkey == 'product':
                mrna_has_product = True
            if current_feature == 'gene' and qkey in ('gene', 'locus_tag'):
                gene_has_name = True
            continue

        cols = line.split('\t')
        if len(cols) >= 3 and cols[2].strip():
            if current_feature == 'CDS' and not cds_has_product:
                rpt.warn(f'Line {lineno}: CDS before this line is missing "product".')
            if current_feature == 'mRNA' and not mrna_has_product:
                rpt.warn(f'Line {lineno}: mRNA before this line is missing "product".')
            if current_feature == 'gene' and not gene_has_name:
                rpt.warn(f'Line {lineno}: gene feature missing "gene"/"locus_tag".')
            c1 = _parse_coord(cols[0].strip())
            c2 = _parse_coord(cols[1].strip())
            feat_key = cols[2].strip()
            if c1 is None:
                rpt.error(f'Line {lineno}: Invalid coordinate "{cols[0].strip()}".')
            if c2 is None:
                rpt.error(f'Line {lineno}: Invalid coordinate "{cols[1].strip()}".')
            if (c1 is not None and c1 < 1) or (c2 is not None and c2 < 1):
                rpt.error(f'Line {lineno}: Coordinate < 1 (must be 1-based).')
            if feat_key not in VALID_FEATURE_KEYS:
                rpt.warn(f'Line {lineno}: Feature key "{feat_key}" not in standard INSDC list.')
            current_feature = feat_key
            cds_has_product = mrna_has_product = gene_has_name = False
        elif not (len(cols) >= 2 and cols[0].strip() and cols[1].strip()):
            rpt.warn(f'Line {lineno}: Could not parse line: "{line[:60]}"')

    if current_feature == 'CDS' and not cds_has_product:
        rpt.warn('Last CDS feature is missing "product" qualifier.')

    # ── C1 MixedStrand + C2 SeqLocOrder (model-based) ─────────────────────
    try:
        model = parse_feature_model(tbl_path)
        for seqid, feats in model.items():
            for ft in feats:
                if ft.type not in ('CDS', 'mRNA') or len(ft.intervals) < 2:
                    continue
                if ft.strand == 'mixed':
                    rpt.critical(
                        f'MixedStrand: {seqid} {ft.type} ({ft.gene or "?"}) has '
                        f'intervals on both strands — almost always a coordinate error.')
                    continue
                starts = [min(a, b) for a, b in ft.intervals]
                if ft.strand == '+':
                    ordered = all(starts[i] < starts[i + 1] for i in range(len(starts) - 1))
                else:
                    ordered = all(starts[i] > starts[i + 1] for i in range(len(starts) - 1))
                if not ordered:
                    rpt.warn(
                        f'SeqLocOrder: {seqid} {ft.type} ({ft.gene or "?"}) intervals '
                        f'are out of order for the {ft.strand} strand.')
    except Exception as e:          # never let model checks break format validation
        rpt.note(f'Strand/order checks skipped ({e}).')

    rpt.note(f'Feature table: {len(seq_ids_seen)} sequence(s) validated.')
    return rpt


# ─────────────────────────────────────────────────────────────────────────────
# Nucleotide FASTA validator (+ C5..C10)
# ─────────────────────────────────────────────────────────────────────────────

def _parse_modifiers(defline: str) -> List[Tuple[str, str]]:
    return [(m.group(1).strip(), m.group(2).strip()) for m in _MOD_RE.finditer(defline)]


def validate_nucleotide_fasta(fasta_path: str,
                              eukaryote: bool = True,
                              relax: bool = False) -> ValidationReport:
    rpt = ValidationReport()
    is_valid, errs = validate_fasta_file(fasta_path)
    for e in errs:
        rpt.error(e)

    source_key: Dict[str, Tuple[str, str]] = {}    # seqid -> (organism, uid) for C10
    try:
        with open(fasta_path, 'r') as fh:
            deflines = [l.rstrip('\n') for l in fh if l.startswith('>')]
    except FileNotFoundError:
        rpt.error(f'File not found: {fasta_path}')
        return rpt

    req_or_warn = rpt.warn if relax else rpt.error

    for defline in deflines:
        seqid = defline[1:].split()[0] if len(defline) > 1 else '?'
        mods = _parse_modifiers(defline)
        keys = [k for k, _ in mods]
        mdict = dict(mods)

        if '[organism=' not in defline:
            rpt.error(f'{seqid}: Missing [organism=] modifier.')
        if '[mol_type=' not in defline:
            rpt.warn(f'{seqid}: Missing [mol_type=] modifier.')

        # ── C6 duplicate modifiers / MultipleIsolates ────────────────────
        for k in set(keys):
            if keys.count(k) > 1:
                if k == 'isolate':
                    rpt.error(f'{seqid}: MultipleIsolates — [isolate=] appears '
                              f'{keys.count(k)} times (only one allowed).')
                else:
                    rpt.error(f'{seqid}: Duplicate [{k}=] modifier '
                              f'({keys.count(k)} occurrences).')

        # ── C5 eukaryote required source modifiers ───────────────────────
        if eukaryote:
            organism = mdict.get('organism', '')
            if not organism:
                pass  # already errored above
            if 'collection_date' not in mdict:
                req_or_warn(f'{seqid}: Eukaryote submission requires [collection_date=].')
            if 'geo_loc_name' not in mdict and 'country' not in mdict:
                req_or_warn(f'{seqid}: Eukaryote submission requires '
                            f'[geo_loc_name=] (or [country=]).')
            if not (UNIQUE_ID_MODIFIERS & set(keys)):
                req_or_warn(f'{seqid}: Eukaryote submission requires a unique '
                            f'identifier ({"/".join(sorted(UNIQUE_ID_MODIFIERS))}).')

        # ── C7 geo_loc_name format / BadGeoLocNameCode ───────────────────
        geo = mdict.get('geo_loc_name', mdict.get('country', ''))
        if geo:
            prefix, region, had_space = split_geo_loc_name(geo)
            if looks_like_organism(prefix, mdict.get('organism', '')):
                rpt.error(f'{seqid}: BadGeoLocNameCode — geo_loc_name prefix '
                          f'"{prefix}" looks like an organism name, not a country.')
            elif not is_common(prefix):
                rpt.warn(f'{seqid}: geo_loc_name prefix "{prefix}" is not in the '
                         f'common-country set — verify it is an approved NCBI geo_loc_name.')
            if region and not had_space:
                rpt.warn(f'{seqid}: geo_loc_name should have a space after the colon '
                         f'("{prefix}: {region}").')

        # ── C8 collection_date format ────────────────────────────────────
        cdate = mdict.get('collection_date', '')
        if cdate:
            if not _DATE_RE.match(cdate):
                rpt.warn(f'{seqid}: collection_date "{cdate}" does not match an '
                         f'INSDC date format (e.g. 2015, Jan-2015, 22-Jan-2015).')
            else:
                m = re.search(r'-([A-Za-z]{3})-', cdate) or re.match(r'^([A-Za-z]{3})-', cdate)
                if m and m.group(1) not in _MONTH_TITLE:
                    rpt.note(f'{seqid}: collection_date month "{m.group(1)}" — '
                             f'NCBI normalises to title case (e.g. Jun).')

        # ── C9 DEFINITION vs [organism=] infraspecific mismatch ──────────
        organism = mdict.get('organism', '')
        idx = defline.rfind(']')
        title = defline[idx + 1:].strip() if idx != -1 else ''
        if organism and title.startswith(organism):
            after = title[len(organism):]
            if _SUBSP_RE.match(after.lstrip()) and not _SUBSP_RE.search(organism):
                rpt.warn(f'{seqid}: DEFINITION asserts an infraspecific rank '
                         f'("{after.strip().split(",")[0]}") absent from '
                         f'[organism={organism}] — organism/taxon is species level.')

        # C10 data
        uid = ''
        for k in ('isolate', 'strain', 'clone', 'cultivar', 'specimen_voucher'):
            if k in mdict:
                uid = mdict[k]
                break
        source_key[seqid] = (organism, uid)

    # ── C10 identical source across sequences ────────────────────────────
    groups: Dict[Tuple[str, str], List[str]] = {}
    for sid, key in source_key.items():
        if key[0]:
            groups.setdefault(key, []).append(sid)
    for key, sids in groups.items():
        if len(sids) > 1:
            rpt.note(f'Identical source (organism="{key[0]}", id="{key[1]}") shared '
                     f'by {len(sids)} sequences — expected for tandem paralogues; '
                     f'the portal shows an advisory warning.')

    rpt.note(f'Nucleotide FASTA validation complete: {fasta_path}')
    return rpt


# ─────────────────────────────────────────────────────────────────────────────
# Protein FASTA validator
# ─────────────────────────────────────────────────────────────────────────────

def validate_protein_fasta(prot_path: str) -> ValidationReport:
    rpt = ValidationReport()
    try:
        with open(prot_path, 'r') as fh:
            lines = fh.readlines()
    except FileNotFoundError:
        rpt.error(f'File not found: {prot_path}')
        return rpt

    cur_id: Optional[str] = None
    cur_seq: List[str] = []
    seen_ids: set = set()

    def _check(pid, seq):
        if not seq:
            rpt.error(f'Protein "{pid}" has empty sequence.')
            return
        invalid = set(seq) - IUPAC_PROT
        if invalid:
            rpt.error(f'Protein "{pid}" contains invalid characters: {invalid}')
        if '*' in seq[:-1]:
            rpt.critical(f'InternalStop: protein "{pid}" has an internal stop (*).')
        if seq and seq[0] not in ('M', 'X'):
            rpt.warn(f'Protein "{pid}" does not start with M (may be partial). '
                     f'Starts with: {seq[0]}')

    for lineno, line in enumerate(lines, 1):
        line = line.rstrip('\n')
        if line.startswith('>'):
            if cur_id:
                _check(cur_id, ''.join(cur_seq))
            tokens = line[1:].split()
            cur_id = tokens[0] if tokens else ''
            if cur_id in seen_ids:
                rpt.error(f'Line {lineno}: Duplicate protein ID "{cur_id}".')
            seen_ids.add(cur_id)
            cur_seq = []
        elif cur_id:
            cur_seq.append(line.strip().rstrip('*'))
    if cur_id:
        _check(cur_id, ''.join(cur_seq))

    rpt.note(f'Protein FASTA: {len(seen_ids)} sequence(s) validated.')
    return rpt


# ─────────────────────────────────────────────────────────────────────────────
# Cross-file consistency (+ D1 InternalStop, D2 protein match, C3 mRNA⊇CDS, C4 splice)
# ─────────────────────────────────────────────────────────────────────────────

def validate_cross_consistency(tbl_path: str,
                               nuc_fasta_path: str,
                               prot_fasta_path: Optional[str] = None) -> ValidationReport:
    rpt = ValidationReport()
    try:
        sequences = read_fasta(nuc_fasta_path)
    except FileNotFoundError:
        rpt.error(f'Nucleotide FASTA not found: {nuc_fasta_path}')
        return rpt

    prot_seqs: Dict[str, str] = {}
    if prot_fasta_path:
        try:
            prot_seqs = read_fasta(prot_fasta_path)
        except FileNotFoundError:
            rpt.warn(f'Protein FASTA not found: {prot_fasta_path}')

    try:
        model = parse_feature_model(tbl_path)
    except FileNotFoundError:
        rpt.error(f'Feature table not found: {tbl_path}')
        return rpt

    for seqid, feats in model.items():
        if seqid not in sequences:
            rpt.error(f'SeqID "{seqid}" in feature table has no matching FASTA sequence.')
            continue
        seq = sequences[seqid]
        seq_len = len(seq)
        mrnas = [f for f in feats if f.type == 'mRNA']

        for ft in feats:
            for a, b in ft.intervals:
                for c in (a, b):
                    if c > seq_len:
                        rpt.error(f'{seqid}: coordinate {c} exceeds sequence length '
                                  f'{seq_len} ({ft.type}).')
            if ft.type != 'CDS' or not ft.intervals or ft.strand == 'mixed':
                continue

            norm = ft.norm
            total = sum(s2 - s1 + 1 for s1, s2 in norm)
            if not ft.partial5 and not ft.partial3 and total % 3 != 0:
                rpt.error(f'{seqid}: complete CDS length {total} bp not divisible by 3 '
                          f'({ft.gene or "?"}).')

            # ── D1 InternalStop (full translation) ───────────────────────
            try:
                cds_seq = extract_cds_from_genome(seq, norm, ft.strand)
                full = translate_cds_full(cds_seq, ft.codon_start)
                if '*' in full[:-1]:
                    n = full[:-1].count('*')
                    rpt.critical(f'InternalStop: {seqid} ({ft.gene or "?"}) CDS translation '
                                 f'has {n} internal stop codon(s) — likely wrong '
                                 f'coordinates/frame.')
                if not ft.partial3 and (not full or full[-1] != '*'):
                    rpt.warn(f'{seqid} ({ft.gene or "?"}): complete CDS does not end in a '
                             f'stop codon.')
                clean = full.split('*')[0]
                if not ft.partial5 and (not clean or clean[0] != 'M'):
                    rpt.warn(f'{seqid} ({ft.gene or "?"}): complete CDS does not start with '
                             f'Met (M). First aa: {clean[0] if clean else "N/A"}')

                # ── D2 translated CDS vs protein FASTA ───────────────────
                if prot_seqs:
                    pid = f'{seqid}_{ft.gene}' if ft.gene else seqid
                    ref = prot_seqs.get(pid)
                    if ref is None:
                        for k in prot_seqs:
                            if k == seqid or k.startswith(seqid + '_'):
                                ref = prot_seqs[k]
                                break
                    if ref is not None:
                        if clean.rstrip('*') != ref.rstrip('*'):
                            rpt.error(f'{seqid} ({ft.gene or "?"}): translated CDS does not '
                                      f'match protein FASTA (len {len(clean)} vs {len(ref)}).')
            except Exception as e:
                rpt.warn(f'{seqid}: could not validate CDS translation: {e}')

            # ── C3 mRNA ⊇ CDS coverage ───────────────────────────────────
            same_gene = [m for m in mrnas if m.gene == ft.gene] or mrnas
            if not same_gene:
                rpt.warn(f'CDSwithNoMRNA: {seqid} CDS ({ft.gene or "?"}) has no matching '
                         f'mRNA feature.')
            else:
                mrna_iv = [iv for m in same_gene for iv in m.norm]
                uncovered = [iv for iv in norm
                             if not any(ms <= iv[0] and iv[1] <= me for ms, me in mrna_iv)]
                if uncovered:
                    rpt.critical(f'CDSmRNArange: {seqid} ({ft.gene or "?"}) — {len(uncovered)} '
                                 f'CDS interval(s) not covered by the mRNA (e.g. {uncovered[0]}).')

            # ── C4 splice consensus GT-AG ────────────────────────────────
            _check_splice(rpt, seqid, ft, seq)

    rpt.note(f'Cross-consistency check complete: {len(sequences)} sequence(s).')
    return rpt


def _check_splice(rpt: ValidationReport, seqid: str, ft: Feature, seq: str) -> None:
    exons = sorted(ft.norm)                     # ascending genomic
    if len(exons) < 2:
        return
    for i in range(len(exons) - 1):
        prev_end = exons[i][1]
        next_start = exons[i + 1][0]
        if next_start - prev_end - 1 < 2:
            continue
        intron = seq[prev_end:next_start - 1].upper()   # + strand intron
        if ft.strand == '-':
            intron = reverse_complement(intron)
        donor, acceptor = intron[:2], intron[-2:]
        if donor not in ('GT', 'GC') or acceptor != 'AG':
            rpt.warn(f'NotSpliceConsensus: {seqid} ({ft.gene or "?"}) intron {i + 1} '
                     f'has {donor}..{acceptor} (expected GT..AG).')


# ─────────────────────────────────────────────────────────────────────────────
# Master runner
# ─────────────────────────────────────────────────────────────────────────────

def run_all_validations(tbl_path: str,
                        nuc_fasta_path: str,
                        prot_fasta_path: Optional[str] = None,
                        verbose: bool = True,
                        eukaryote: bool = True,
                        relax: bool = False,
                        strict: bool = False) -> bool:
    sep = '─' * 72

    print(f'\n{sep}')
    print('NCBI Submission File Validation')
    mode = []
    if eukaryote and not relax:
        mode.append('eukaryote-required=ERROR')
    if relax:
        mode.append('relax')
    if strict:
        mode.append('strict(CRITICAL=ERROR)')
    if mode:
        print('Mode: ' + ', '.join(mode))
    print(sep)

    print('\n[1/4] Validating feature table...')
    r1 = validate_feature_table(tbl_path)
    if verbose:
        print(r1.summary())

    print('\n[2/4] Validating nucleotide FASTA...')
    r2 = validate_nucleotide_fasta(nuc_fasta_path, eukaryote=eukaryote, relax=relax)
    if verbose:
        print(r2.summary())

    r3 = ValidationReport()
    if prot_fasta_path:
        print('\n[3/4] Validating protein FASTA...')
        r3 = validate_protein_fasta(prot_fasta_path)
        if verbose:
            print(r3.summary())
    else:
        print('\n[3/4] Protein FASTA not provided – skipping.')

    print('\n[4/4] Running cross-consistency checks...')
    r4 = validate_cross_consistency(tbl_path, nuc_fasta_path, prot_fasta_path)
    if verbose:
        print(r4.summary())

    reports = [r1, r2, r3, r4]
    total_errors    = sum(len(r.errors)    for r in reports)
    total_criticals = sum(len(r.criticals) for r in reports)
    total_warnings  = sum(len(r.warnings)  for r in reports)

    # ── Flashy CRITICAL banner ────────────────────────────────────────────
    if total_criticals:
        allc = [c for r in reports for c in r.criticals]
        bar = '█' * 72
        print(f'\n{bar}')
        print(f'  ⚠  {total_criticals} CRITICAL WARNING(S) — REVIEW BEFORE SUBMITTING  ⚠')
        print(bar)
        for c in allc:
            print(f'  {c}')
        print(bar)

    passed = (total_errors == 0) and (not strict or total_criticals == 0)

    print(f'\n{sep}')
    if passed:
        print('OVERALL RESULT: PASS')
        note = f'  Errors: 0   Criticals: {total_criticals}   Warnings: {total_warnings}'
        print(note)
        if total_criticals:
            print('  ⚠  PASS with CRITICAL warnings — do NOT submit until reviewed.')
        else:
            print('  Files appear ready for NCBI submission.')
    else:
        print('OVERALL RESULT: FAIL')
        print(f'  Errors: {total_errors}   Criticals: {total_criticals}   '
              f'Warnings: {total_warnings}')
        print('  Please fix errors before submitting to NCBI.')
    print(sep)

    return passed

#!/usr/bin/env python3
"""
source_modifiers.py
===================
Optional helper for the FASTA-header source modifiers that the NCBI Submission
Portal reads at its "Source Modifiers" step. Nothing in the main conversion
pipeline depends on this tool — it is purely a convenience for submission.

Three modes (combine freely; --check is the default):

  --check            Per-record readiness report: which portal-required source
                     modifiers are present/missing, plus validator findings
                     (geo_loc_name, collection_date, duplicate modifiers, ...).

  --fix     OUT.fa   Write a NEW FASTA with canonical, portal-ready deflines
                     (country -> geo_loc_name, space after colon, collection_date
                     month title-cased, modifiers reordered/deduped). The input
                     is never modified; refuses to overwrite it.

  --table   OUT.tsv  Export a tab-delimited Source Modifier table (Sequence_ID,
                     Organism, mol_type, then one column per modifier) that can be
                     uploaded directly at the portal's Source Modifiers step.

Usage
-----
    python source_modifiers.py --nuc seqs.fasta
    python source_modifiers.py --nuc seqs.fasta --fix seqs.fixed.fasta
    python source_modifiers.py --nuc seqs.fasta --table srcmods.tsv
    python source_modifiers.py --nuc seqs.fasta --check --fix out.fa --table t.tsv

Exit codes: 0 = all records submission-ready; 1 = one or more records missing a
required modifier; 2 = input file not found / bad arguments.
"""

import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib.fasta_utils import format_bankit_defline, normalize_collection_date
from lib.geo_loc_names import normalize_geo_loc_name, looks_like_organism, is_common

_MOD_RE = re.compile(r'\[([^=\]]+)=([^\]]*)\]')

# Eukaryote portal requirements.
UNIQUE_ID_MODIFIERS = {
    'isolate', 'strain', 'clone', 'cultivar', 'specimen_voucher',
    'culture_collection', 'breed',
}
# Canonical column order for the exported source-modifier table.
CANON_ORDER = [
    'isolate', 'strain', 'clone', 'cultivar', 'specimen_voucher',
    'culture_collection', 'breed', 'sub_species', 'geo_loc_name',
    'collection_date', 'collected_by', 'genotype', 'haplotype', 'ecotype',
    'sex', 'dev_stage', 'note',
]
# Not source-modifier-table columns (portal derives taxon from Organism).
TABLE_EXCLUDE = {'db_xref'}


class Record:
    """One parsed FASTA defline (source modifiers only; sequence ignored)."""
    def __init__(self, defline):
        body = defline[1:] if defline.startswith('>') else defline
        self.seq_id = body.split()[0] if body.split() else ''
        raw = [(m.group(1).strip(), m.group(2).strip())
               for m in _MOD_RE.finditer(body)]
        self.raw_keys = [k for k, _ in raw]
        self.mods = {}
        for k, v in raw:
            self.mods.setdefault(k, v)              # first value wins
        idx = body.rfind(']')
        self.description = body[idx + 1:].strip() if idx != -1 else ''
        self.organism = self.mods.get('organism', '')
        self.mol_type = self.mods.get('mol_type', 'genomic DNA')

    # ── canonicalised (portal-ready) view ────────────────────────────────
    def canonical_mods(self):
        """Modifiers with country->geo_loc_name + normalised values."""
        m = {k: v for k, v in self.mods.items()
             if k not in ('organism', 'mol_type')}
        geo = m.pop('geo_loc_name', '') or m.pop('country', '')
        if geo:
            m['geo_loc_name'] = normalize_geo_loc_name(geo)
        if m.get('collection_date'):
            m['collection_date'] = normalize_collection_date(m['collection_date'])
        return m

    def canonical_defline(self):
        return format_bankit_defline(
            self.seq_id, self.organism, self.mol_type, self.description,
            **{k: v for k, v in self.mods.items()
               if k not in ('organism', 'mol_type')})

    def missing_required(self):
        miss = []
        if not self.organism:
            miss.append('organism')
        if not self.mods.get('collection_date'):
            miss.append('collection_date')
        if not (self.mods.get('geo_loc_name') or self.mods.get('country')):
            miss.append('geo_loc_name')
        if not (UNIQUE_ID_MODIFIERS & set(self.mods)):
            miss.append('unique-id')
        return miss

    def issues(self):
        out = []
        for k in set(self.raw_keys):
            if self.raw_keys.count(k) > 1:
                out.append(f'duplicate [{k}=] ({self.raw_keys.count(k)}x)'
                           + (' — MultipleIsolates' if k == 'isolate' else ''))
        geo = self.mods.get('geo_loc_name', self.mods.get('country', ''))
        if geo:
            prefix = geo.split(':', 1)[0].strip()
            if looks_like_organism(prefix, self.organism):
                out.append(f'geo_loc_name "{prefix}" looks like an organism')
            elif not is_common(prefix):
                out.append(f'geo_loc_name "{prefix}" not in common-country set')
        return out


def read_records(path):
    with open(path) as fh:
        return [Record(l.rstrip('\n')) for l in fh if l.startswith('>')]


# ─────────────────────────────────────────────────────────────────────────────
# Modes
# ─────────────────────────────────────────────────────────────────────────────

def mode_check(records, eukaryote=True):
    """Print a per-record readiness report. Returns True if all ready."""
    print('\nSource-modifier readiness')
    print('─' * 72)
    all_ready = True
    for r in records:
        miss = r.missing_required() if eukaryote else []
        iss = r.issues()
        if miss:
            all_ready = False
        status = 'READY' if not miss else 'MISSING: ' + ', '.join(miss)
        print(f'  {r.seq_id:<32} {status}')
        for i in iss:
            print(f'      ! {i}')
    print('─' * 72)
    print(f'  {len(records)} record(s); '
          + ('all submission-ready.' if all_ready
             else 'some records are missing required modifiers.'))
    return all_ready


def mode_fix(records, out_path, in_path):
    if os.path.abspath(out_path) == os.path.abspath(in_path):
        print('ERROR: --fix output must differ from the input file.',
              file=sys.stderr)
        return False
    # copy sequence lines through, rewrite only deflines
    with open(in_path) as fin, open(out_path, 'w') as fout:
        ri = iter(records)
        for line in fin:
            if line.startswith('>'):
                fout.write(next(ri).canonical_defline() + '\n')
            else:
                fout.write(line)
    print(f'  Reformatted FASTA written: {out_path}')
    return True


def mode_table(records, out_path):
    # union of modifier keys across records, in canonical order
    present = set()
    for r in records:
        present.update(r.canonical_mods().keys())
    present -= TABLE_EXCLUDE
    cols = [k for k in CANON_ORDER if k in present]
    cols += sorted(k for k in present if k not in CANON_ORDER)
    header = ['Sequence_ID', 'Organism', 'mol_type'] + cols
    with open(out_path, 'w') as fh:
        fh.write('\t'.join(header) + '\n')
        for r in records:
            cm = r.canonical_mods()
            row = [r.seq_id, r.organism, r.mol_type] + [cm.get(c, '') for c in cols]
            fh.write('\t'.join(row) + '\n')
    print(f'  Source-modifier table written: {out_path}  '
          f'({len(records)} rows, {len(header)} columns)')
    return True


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def build_parser():
    p = argparse.ArgumentParser(
        prog='source_modifiers.py',
        description='Verify / reformat / export FASTA source modifiers for the '
                    'NCBI Submission Portal.',
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--nuc', required=True, metavar='FILE',
                   help='Nucleotide FASTA with [modifier=value] deflines.')
    p.add_argument('--check', action='store_true',
                   help='Print a source-modifier readiness report (default).')
    p.add_argument('--fix', default='', metavar='OUT',
                   help='Write a reformatted, portal-ready FASTA (non-destructive).')
    p.add_argument('--table', default='', metavar='OUT',
                   help='Export a tab-delimited Source Modifier table.')
    p.add_argument('--no-eukaryote', dest='eukaryote', action='store_false',
                   help='Do not require eukaryote source modifiers in --check.')
    p.set_defaults(eukaryote=True)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not os.path.isfile(args.nuc):
        print(f'ERROR: FASTA not found: {args.nuc}', file=sys.stderr)
        return 2

    records = read_records(args.nuc)
    if not records:
        print('ERROR: no FASTA deflines found.', file=sys.stderr)
        return 2

    do_check = args.check or not (args.fix or args.table)
    ready = True
    if do_check:
        ready = mode_check(records, eukaryote=args.eukaryote)
    if args.fix:
        if not mode_fix(records, args.fix, args.nuc):
            return 2
    if args.table:
        mode_table(records, args.table)

    return 0 if ready else 1


if __name__ == '__main__':
    sys.exit(main())

#!/usr/bin/env python3
"""
validate_bankit.py
==================
Standalone validator for NCBI Submission Portal / BankIt submission files.

Severity: ERROR (blocks PASS) · CRITICAL (loud warning, does not hard-fail unless
--strict) · WARNING · INFO. Each finding maps to an NCBI error class.

Validates:
  1. Feature table (.tbl)   – format, coordinates, qualifiers; MixedStrand,
                              SeqLocOrder
  2. Nucleotide FASTA       – modifiers, IUPAC, no duplicates; eukaryote required
                              fields, MultipleIsolates, geo_loc_name/BadGeoLocName,
                              collection_date, DEFINITION-vs-organism
  3. Protein FASTA          – amino acids, internal stop, start M
  4. Cross-file consistency – SeqID matching, CDS/3, InternalStop, translation vs
                              protein FASTA, CDSmRNArange/CDSwithNoMRNA, splice GT-AG

Usage
-----
    python validate_bankit.py \\
        --tbl    output_feature_table.tbl \\
        --nuc    output_nucleotide.fasta \\
        [--prot  output_protein.fasta] \\
        [--verbose] \\
        [--report output_validation_report.txt]

Arguments
---------
  --tbl    FILE  Feature table file (.tbl) – required.
  --nuc    FILE  Nucleotide FASTA file – required.
  --prot   FILE  Protein FASTA file – optional but recommended.
  --report FILE  Save validation report to this file.
  --verbose      Print detailed error messages.
  --relax        Downgrade eukaryote required-field ERRORs to warnings.
  --no-eukaryote Skip eukaryote required source-modifier checks.
  --strict       Promote CRITICAL warnings to errors (fail PASS). For CI.

Exit codes
----------
  0 – All checks passed (no errors). Files may be submitted to BankIt.
  1 – One or more errors found. Fix issues before submission.
  2 – A required file was not found.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lib.ncbi_validator import (
    validate_feature_table,
    validate_nucleotide_fasta,
    validate_protein_fasta,
    validate_cross_consistency,
    run_all_validations,
)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog        = 'validate_bankit.py',
        description = 'Validate NCBI BankIt submission files.',
        formatter_class = argparse.RawDescriptionHelpFormatter,
        epilog      = (
            'Examples:\n'
            '  python validate_bankit.py --tbl output.tbl --nuc output_nuc.fasta\n'
            '  python validate_bankit.py --tbl a.tbl --nuc a.fasta --prot a_prot.fasta '
            '--report validation.txt'
        ),
    )
    p.add_argument('--tbl',     required=True, metavar='FILE',
                   help='BankIt feature table (.tbl).')
    p.add_argument('--nuc',     required=True, metavar='FILE',
                   help='Nucleotide FASTA file.')
    p.add_argument('--prot',    default='',    metavar='FILE',
                   help='Protein FASTA file (optional).')
    p.add_argument('--report',  default='',    metavar='FILE',
                   help='Save report to file.')
    p.add_argument('--verbose', action='store_true',
                   help='Print detailed messages.')
    p.add_argument('--relax', action='store_true',
                   help='Downgrade eukaryote required-field ERRORs to warnings.')
    p.add_argument('--no-eukaryote', dest='eukaryote', action='store_false',
                   help='Skip eukaryote required source-modifier checks.')
    p.add_argument('--strict', action='store_true',
                   help='Promote CRITICAL warnings to errors (fail PASS). For CI.')
    p.set_defaults(eukaryote=True)
    return p


def main(argv=None):
    parser = build_parser()
    args   = parser.parse_args(argv)

    # ── Check files exist ─────────────────────────────────────────────────
    for label, path in [('Feature table', args.tbl),
                         ('Nucleotide FASTA', args.nuc)]:
        if not os.path.isfile(path):
            print(f'ERROR: {label} not found: {path}', file=sys.stderr)
            return 2

    if args.prot and not os.path.isfile(args.prot):
        print(f'WARNING: Protein FASTA not found: {args.prot}', file=sys.stderr)
        args.prot = ''

    # ── Run validation ────────────────────────────────────────────────────
    passed = run_all_validations(
        tbl_path        = args.tbl,
        nuc_fasta_path  = args.nuc,
        prot_fasta_path = args.prot or None,
        verbose         = True,
        eukaryote       = args.eukaryote,
        relax           = args.relax,
        strict          = args.strict,
    )

    # ── Save report ───────────────────────────────────────────────────────
    if args.report:
        import io
        import contextlib

        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            run_all_validations(
                tbl_path        = args.tbl,
                nuc_fasta_path  = args.nuc,
                prot_fasta_path = args.prot or None,
                verbose         = True,
            )
        report_text = buf.getvalue()
        with open(args.report, 'w') as fh:
            fh.write(report_text)
        print(f'\nValidation report saved to: {args.report}')

    return 0 if passed else 1


if __name__ == '__main__':
    sys.exit(main())

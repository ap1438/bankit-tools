# NCBI Submission Toolkit — annotations → GenBank/Submission-Portal files
Note-Community tool; not affiliated with NCBI.

Prepare NCBI GenBank submissions from genome annotations: convert AUGUSTUS / GenBank / GFF3 / GTF into Submission-Portal-ready feature tables and FASTA, validate against NCBI rules, and export source-modifier tables.

---

## Overview

Submitting genomic sequences with gene annotations to NCBI GenBank requires three files:

| File | Description |
|------|-------------|
| `*_nucleotide.fasta` | Genomic FASTA with source-modifier deflines |
| `*_feature_table.tbl` | 5-column tab-delimited feature table (INSDC format) |
| `*_protein.fasta` | Protein sequences (reference/validation) |

> **NCBI Submission Portal:** legacy BankIt has been folded into the
> [Submission Portal](https://submit.ncbi.nlm.nih.gov/) (GenBank). The output
> files here — `.tbl` + FASTA with `[modifier=value]` deflines — are accepted by
> the current Submission Portal *and* legacy BankIt; the Portal reads source
> modifiers straight from the FASTA deflines.

This toolkit provides **two conversion tools**, a **validator**, and an optional
**source-modifier assistant**:

```
augustus2bankit.py   →  AUGUSTUS HTML/GFF output  →  submission files
genbank2bankit.py    →  GenBank / GFF3 / GTF      →  submission files
validate_bankit.py   →  Check output files before submission
source_modifiers.py  →  Verify / reformat / export FASTA source modifiers (optional)
```

---

## Tools

### 1. `augustus2bankit.py` — AUGUSTUS → BankIt

Parses the HTML output from the [AUGUSTUS web server](https://bioinf.uni-greifswald.de/augustus/)
(or plain AUGUSTUS GFF text) and generates BankIt submission files.

**What it extracts from AUGUSTUS HTML:**
- Gene coordinates (all exons, strand)
- CDS intervals and phases
- Coding nucleotide sequences (inline in HTML)
- Protein sequences (inline in HTML)
- Partiality flags (no start/stop codon → `<`/`>` notation)

**What you provide:**
- The original genomic FASTA that was submitted to AUGUSTUS
- Organism name and BankIt source modifiers

```bash
python augustus2bankit.py \
    --augustus  augustus_predictions.html \
    --fasta     my_sequences.fasta \
    --organism  "Arabidopsis halleri subsp. halleri" \
    --isolate   "my_isolate" \
    --product   "Zn/Cd P(IB)-type ATPase" \
    --outdir    bankit_output/
```

---

### 2. `genbank2bankit.py` — GenBank/GFF/GTF → BankIt  *(reverse tool)*

Extracts gene models from existing annotation files and reformats them
as BankIt submission files. Supports:

| Format | File extensions | Notes |
|--------|----------------|-------|
| GenBank flat file | `.gb`, `.genbank`, `.gbk`, `.txt` | Full sequence + features |
| GFF3 | `.gff3`, `.gff` | Embedded or separate FASTA |
| GTF  | `.gtf` | Separate FASTA required |
| GFF2 | `.gff`, `.gff2` | Fallback parsing |

```bash
# From GenBank file (extract specific genes)
python genbank2bankit.py \
    --input     my_annotation.gb \
    --format    genbank \
    --organism  "Arabidopsis halleri subsp. halleri" \
    --clone     "my_clone" \
    --gene-list "Gene1,Gene2" \
    --outdir    bankit_output/

# From GFF3 + separate FASTA
python genbank2bankit.py \
    --input     my_annotation.gff3 \
    --fasta     my_sequences.fasta \
    --organism  "Arabidopsis halleri subsp. halleri" \
    --outdir    bankit_output/
```

---

### 3. `validate_bankit.py` — Pre-submission Validator

Runs a comprehensive validation suite before you upload. The output files
(`.tbl` + FASTA with `[modifier=value]` deflines) are accepted both by the
current **NCBI Submission Portal** (GenBank) and by legacy BankIt.

```bash
python validate_bankit.py \
    --tbl   output_feature_table.tbl \
    --nuc   output_nucleotide.fasta \
    --prot  output_protein.fasta \
    --report validation_report.txt
```

**Severity levels:** `ERROR` blocks PASS · `CRITICAL` is a loud warning that
does *not* hard-fail (rare edge-case biology stays possible) · `WARNING` ·
`INFO`. Use `--strict` to promote CRITICAL → ERROR in CI.

**Checks performed (v1.2.0 — each maps to an NCBI error class):**

| Category | Checks |
|----------|--------|
| Feature table | Tab structure, INSDC keys, coordinates, required qualifiers; **MixedStrand** (CRITICAL); **SeqLocOrder** (WARNING) |
| Nucleotide FASTA | `[organism=]`/`[mol_type=]`, IUPAC, no duplicates; **eukaryote required modifiers** (organism, collection_date, geo_loc_name, unique-id — ERROR, `--relax`/`--no-eukaryote` to relax); **MultipleIsolates**; **geo_loc_name / BadGeoLocNameCode**; **collection_date** format; **DEFINITION vs organism** mismatch; identical-source advisory |
| Protein FASTA | Starts with M, internal stop codons, valid amino acids |
| Cross-file | SeqID matching, CDS length ÷3, coord within length; **InternalStop** (CRITICAL); **translated CDS vs protein FASTA**; **CDSmRNArange / CDSwithNoMRNA**; **NotSpliceConsensus** (GT-AG) |

**Flags:** `--relax` (downgrade eukaryote-required errors) · `--no-eukaryote`
(skip those checks) · `--strict` (CRITICAL → ERROR).

**Exit codes:** `0` = pass, `1` = errors found, `2` = file not found.

---

### 4. `source_modifiers.py` — FASTA source-modifier assistant *(optional)*

The Submission Portal reads source modifiers (`[organism=]`, `[isolate=]`,
`[geo_loc_name=]`, `[collection_date=]`, …) straight from the FASTA deflines.
This optional, non-destructive helper verifies, reformats, and exports them.
Nothing in the conversion pipeline depends on it.

```bash
# 1. Readiness report (default): which required modifiers are present/missing
python source_modifiers.py --nuc seqs.fasta

# 2. Reformat deflines to portal-ready form (country->geo_loc_name, space after
#    colon, collection_date month title-cased) — writes a NEW file
python source_modifiers.py --nuc seqs.fasta --fix seqs.ready.fasta

# 3. Export the portal's Source Modifiers table (upload it at that step)
python source_modifiers.py --nuc seqs.fasta --table srcmods.tsv
```

Modes combine freely; `--check` is the default. Exit code `0` = all records
submission-ready, `1` = a required modifier is missing.

---

## Testing

```bash
pip install -e ".[dev]"          # installs pytest
pytest -q                        # synthetic suite (no data needed)

# Optional golden regression against your own accepted packages:
BANKIT_GOLDEN_DIR=/path/to/packages pytest tests/test_golden_regression.py
```

The suite uses synthetic fixtures only — no submission data is committed. See
`KNOWN_ISSUES.md` for current limitations.

---

## Installation (v1.2)

Runtime remains standard-library only; packaging has been modernized for easier installs.

### Option A — pip (recommended)

```bash
# Clone the repository
git clone https://github.com/ap1438/bankit-tools.git
cd bankit-tools

# Install package (Python 3.8+)
pip install .

# Optional: install development/test dependencies
pip install -e '.[dev]'
```

### Option B — one-command local setup

```bash
./scripts/quickstart.sh
# or development mode
./scripts/quickstart.sh --dev
```

### Option C — Conda environment

```bash
conda env create -f conda/environment.yml
conda activate bankit-tools
```

---

## Quick Start

### Example 1: AUGUSTUS web report → BankIt

```bash
# 1. Run AUGUSTUS on your sequences at https://bioinf.uni-greifswald.de/augustus/
#    Save the HTML result page (File → Save As...).

# 2. Convert
python augustus2bankit.py \
    --augustus  "augustus_predictions.html" \
    --fasta     "my_sequences.fasta" \
    --organism  "Arabidopsis halleri subsp. halleri" \
    --isolate   "my_isolate" \
    --sub-species "halleri" \
    --country   "Germany: Harz mountains, Langelsheim" \
    --date      "2024" \
    --product   "Zn/Cd P(IB)-type ATPase" \
    --locus-tag "AhHMA4" \
    --outdir    "bankit_output/" \
    --prefix    "my_sample_genes" \
    --primary-only

# 3. Validate
python validate_bankit.py \
    --tbl   bankit_output/my_sample_genes_feature_table.tbl \
    --nuc   bankit_output/my_sample_genes_nucleotide.fasta \
    --prot  bankit_output/my_sample_genes_protein.fasta

# 4. Upload the .tbl and _nucleotide.fasta to https://www.ncbi.nlm.nih.gov/WebSub/
```

### Example 2: GenBank file → extract specific genes → new BankIt files

```bash
python genbank2bankit.py \
    --input     my_annotation.gb \
    --organism  "Arabidopsis halleri subsp. halleri" \
    --gene-list "Gene1,Gene2" \
    --clone     "my_clone" \
    --outdir    bankit_output/ \
    --prefix    my_resubmission
```

---

## NCBI Submission Rules Implemented

The same feature-table + FASTA rules apply to the NCBI Submission Portal and
legacy BankIt. This toolkit follows:
- [INSDC Feature Table Documentation](https://www.insdc.org/submitting-standards/feature-table-documentation/)
- [NCBI Submission Portal](https://submit.ncbi.nlm.nih.gov/) (GenBank)
- [geo_loc_name (country) list](https://www.ncbi.nlm.nih.gov/genbank/collab/country/)

### Feature Table Format Rules

```
>Feature SeqID
start   stop    gene
                gene    GeneName
start   stop    mRNA
cont1   cont1
cont2   cont2
                product protein product name
start   stop    CDS
cont1   cont1
cont2   cont2
                product protein product name
                gene    GeneName
```

Key rules:
- **Tab-delimited**: start `\t` stop `\t` feature_key
- **Qualifiers**: exactly **3 leading tabs** then qualifier_key `\t` qualifier_value
- **Continuation intervals**: just start `\t` stop (no feature key)
- **Minus strand**: first coordinate > second coordinate
- **Multi-exon minus strand**: listed in 5'→3' transcript order (descending genomic position)
- **5'-partial**: `<` before the 5'-most coordinate
- **3'-partial**: `>` before the 3'-most coordinate
- **SeqID**: must exactly match the FASTA defline identifier (no spaces)

### Nucleotide FASTA Format Rules

```
>SeqID [organism=Scientific name] [mol_type=genomic DNA] [isolate=name] description
ACGTACGTACGT...
ACGTACGTACGT...
```

Required modifiers: `[organism=]` `[mol_type=]`
Sequence lines: 60 characters (NCBI standard).

### Supported Feature Qualifiers

| Qualifier | Where | Notes |
|-----------|-------|-------|
| `gene` | gene, mRNA, CDS | Gene symbol |
| `locus_tag` | gene, mRNA, CDS | Unique locus identifier |
| `product` | mRNA, CDS | Protein product description (**required for CDS**) |
| `protein_id` | CDS | Format: `accession.version` |
| `codon_start` | CDS | 1, 2, or 3 (for 5'-partial CDS) |
| `note` | any | Free text note |
| `pseudo` | gene | Boolean – marks pseudogene |

---

## Project Structure

```
augustus_bankit_toolkit/
├── README.md                  ← This file
├── LICENSE
├── CHANGELOG.md               ← Release history / backtrace log
├── KNOWN_ISSUES.md            ← Open/resolved limitations
├── requirements.txt
├── setup.py
├── pyproject.toml             ← Modern packaging metadata (PEP 621)
│
├── augustus2bankit.py         ← Tool 1: AUGUSTUS → submission files
├── genbank2bankit.py          ← Tool 2: GenBank/GFF/GTF → submission files
├── validate_bankit.py         ← Tool 3: Validation
├── source_modifiers.py        ← Tool 4: source-modifier assistant (optional)
│
├── scripts/
│   └── quickstart.sh          ← One-command local setup
├── conda/
│   └── environment.yml        ← Optional conda environment
│
├── lib/
│   ├── __init__.py
│   ├── models.py              ← GeneModel, CDSInterval, SequenceRecord
│   ├── fasta_utils.py         ← FASTA I/O, translation, reverse complement
│   ├── geo_loc_names.py       ← geo_loc_name helpers (curated + heuristics)
│   ├── augustus_parser.py     ← AUGUSTUS HTML/GFF parser
│   ├── genbank_parser.py      ← GenBank flat file parser
│   ├── gff_parser.py          ← GFF2/GFF3/GTF parser
│   ├── feature_writer.py      ← Feature table + FASTA writer
│   └── ncbi_validator.py      ← Validation suite (feature model + checks)
│
└── tests/                     ← pytest suite (synthetic fixtures)
```

---

## Command-Line Reference

### `augustus2bankit.py`

```
Required:
  --augustus FILE     AUGUSTUS HTML or plain GFF output
  --fasta    FILE     Genomic FASTA (submitted to AUGUSTUS)
  --organism STR      Scientific name

Source modifiers:
  --mol-type    STR   Molecule type (default: "genomic DNA")
  --isolate     STR   Isolate name
  --strain      STR   Strain name
  --clone       STR   Clone identifier
  --country     STR   "Country: Region" (emitted as [geo_loc_name=]; --geo-loc-name also accepted)
  --date        STR   Collection date (e.g. "2007"; month case auto-normalised)
  --sub-species STR   Sub-species
  --genotype    STR   Genotype

Annotation overrides:
  --gene-name  STR    Gene name for all models
  --product    STR    Product description for all CDS
  --locus-tag  STR    Locus tag prefix (models get -1, -2, ...)
  --gene-list  FILE   List of gene IDs to include

Output:
  --outdir  DIR       Output directory (default: .)
  --prefix  STR       File prefix (default: output)

Flags:
  --primary-only      Keep only first isoform per gene
  --no-validate       Skip validation
  --verbose           Verbose output
```

### `genbank2bankit.py`

```
Required:
  --input    FILE     Annotation file (GenBank/GFF3/GTF/GFF2)
  --organism STR      Scientific name

Input options:
  --fasta    FILE     Separate FASTA (for GFF without embedded sequences)
  --format   STR      auto|genbank|gff3|gtf|gff2 (default: auto)

Filtering:
  --gene-list STR     Comma-separated gene names or file path

(Same source modifiers and output options as augustus2bankit.py)
```

### `validate_bankit.py`

```
Required:
  --tbl  FILE     Feature table (.tbl)
  --nuc  FILE     Nucleotide FASTA

Optional:
  --prot   FILE   Protein FASTA
  --report FILE   Save report to file
  --verbose       Detailed output
  --relax         Downgrade eukaryote required-field ERRORs to warnings
  --no-eukaryote  Skip eukaryote required source-modifier checks
  --strict        Promote CRITICAL warnings to errors (fail PASS); for CI

Exit codes: 0=pass, 1=errors, 2=file missing
```

### `source_modifiers.py` *(optional)*

```
Required:
  --nuc  FILE     Nucleotide FASTA with [modifier=value] deflines

Modes (combine freely; --check is default):
  --check         Per-record source-modifier readiness report
  --fix    OUT    Write portal-ready FASTA (country->geo_loc_name, date norm.)
  --table  OUT    Export the portal's tab-delimited Source Modifier table
  --no-eukaryote  Do not require eukaryote modifiers in --check

Exit codes: 0=all ready, 1=missing required modifier, 2=file missing
```

---

## Troubleshooting

### "No gene models found in AUGUSTUS output"

- Make sure the HTML file was saved completely (not just the visible portion)
- Try saving the AUGUSTUS result page as "Web Page, Complete" or "HTML only"
- The HTML must contain a `<pre class="result">` block

### "SeqID in feature table has no matching sequence in FASTA"

- The sequence names in your FASTA must exactly match those in the AUGUSTUS output
- Check the first token of each FASTA defline (before the first space)

### "CDS total length X bp is not divisible by 3"

- This is a genuine annotation error — coordinate boundaries may be off by one
- Check your AUGUSTUS settings (species model, min exon prob)
- For partial genes, ensure `--partial` handling is correct in AUGUSTUS

### Feature table shows wrong strand

- AUGUSTUS minus-strand genes have CDS on the reverse complement
- The BankIt feature table uses `c1 > c2` convention for minus strand
- Verify AUGUSTUS GFF shows `-` in column 7

---

## Citation

If you use this toolkit, please cite:

> AUGUSTUS: Stanke, M., Diekhans, M., Baertsch, R. & Haussler, D. (2008).
> Using native and syntenically mapped cDNA alignments to improve de novo gene finding.
> *Bioinformatics* 24, 637–644. doi:10.1093/bioinformatics/btn013

For the HMA4 gene annotation (training data):

> Hanikenne, M. et al. (2008). Evolution of metal hyperaccumulation required
> cis-regulatory changes and triplication of HMA4.
> *Nature* 453, 391–395. doi:10.1038/nature06877

---

## License

MIT License. See [LICENSE](LICENSE) for details.

---

## Contributing

Pull requests are welcome. Please:
1. Add tests for any new features
2. Run `pytest` before submitting
3. Follow PEP 8 code style
4. Update this README for any new CLI options

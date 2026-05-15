# CREATE — TE Training Data Cleaning Pipeline

A reproducible pipeline for building high-quality transposable element (TE) training libraries from RepBase and Dfam. Cleaned sequences are intended as input to the [CREATE](https://github.com/yangqi-cs/CREATE) classifier.

**Scope:** This repository covers only the **data cleaning** workflow (stages 1–4 below). Model training and evaluation use the original CREATE project.

---

## Overview

The core idea: neither TEsorter (protein-domain evidence) nor header-text parsing alone reliably labels all sequences. By requiring **consensus between the two classifiers**, we retain only sequences where domain evidence and nomenclature agree, reducing label noise in the training set.

```
RepBase FASTA ─┐
               ├─► TEsorter (×4 databases) ─► merge ─► text validate ─► CREATE-format FASTA
Dfam FASTA    ─┘
```

| Stage | Script | Output |
|-------|--------|--------|
| 1. TEsorter | `TEsorter` (external) | `results/01_tesorter/{source}_{db}.cls.tsv` |
| 2. Merge | `scripts/merge_tesorter_results.py` | `results/02_merged/{source}_merged.cls.tsv` |
| 3. Validate | `box_classifier/validate_tesorter.py` | `results/03_validate/{source}/*_agree.tsv`, `*_disagree.tsv`, … |
| 4a. Prepare | `scripts/prepare_create_training.py` | `results/04_training/{source}_create.fa` |
| 4b. Combine | — | `results/04_training/combined_create.fa` |

---

## Requirements

### Data (not included in this repository)

| File | Source | Notes |
|------|--------|-------|
| `data/raw/RepBase30.12_full.fa` | [RepBase](https://www.girinst.org/repbase/) | Requires institutional license |
| `data/raw/dfam_selected.fa` | [Dfam 3.9](https://dfam.org/releases/Dfam_3.9/) | See *Data Preparation* below |
| `data/raw/dfam_acc2kw.tsv` | Dfam EMBL `DE` fields | Accession → description mapping; needed for text classifier |

### Software

```bash
conda env create -f environment.yml
conda activate create
```

Key dependencies: `snakemake ≥ 7.32`, `tesorter ≥ 1.4`, `pandas`, `scikit-learn`, `matplotlib`.

---

## Data Preparation

**RepBase** — Download `RepBase30.12_full.fa` directly from the RepBase portal (license required).

**Dfam** — `dfam_selected.fa` is extracted from the Dfam 3.9 release using [FamDB](https://github.com/Dfam-consortium/FamDB) (included as a submodule in `data/dfam/FamDB/`). *(Exact extraction command TBD — update this section.)*

**`dfam_acc2kw.tsv`** — Mapping from Dfam `DF*` accessions to keyword descriptions, derived from the `DE` field of the Dfam EMBL file. Required so the text classifier can interpret bare accession IDs. *(Add generation command here.)*

> **Note:** `data/dfam/convert_dfam_embl_to_fasta.py` converts `Dfam-curated_only-1.embl` to `box_classifier/dfam_curated.fa` for internal validation use. This is **separate** from `dfam_selected.fa`.

---

## Quick Start

```bash
# 1. Clone and set up environment
git clone <repo-url>
cd CREATE
conda env create -f environment.yml
conda activate create

# 2. Place raw data files under data/raw/ (see Data Preparation above)

# 3. Dry run — preview the full DAG without executing
snakemake -s workflow/Snakefile --configfile config/pipeline.yaml --cores 1 -n

# 4. Run the cleaning pipeline
snakemake -s workflow/Snakefile --configfile config/pipeline.yaml \
    --cores 16 training_data
```

The final output is `results/04_training/combined_create.fa`, ready to use as training input for [CREATE](https://github.com/yangqi-cs/CREATE).

---

## Configuration

All parameters are in `config/pipeline.yaml`:

```yaml
sources:
  repbase:
    fasta: "data/raw/RepBase30.12_full.fa"
    fmt:   "repbase"
  dfam:
    fasta: "data/raw/dfam_selected.fa"
    fmt:   "dfam"
    id_map: "data/raw/dfam_acc2kw.tsv"

tesorter_dbs:       # databases run per source; affects merge priority
  - rexdb-plant
  - rexdb-pnas
  - rexdb-line
  - sine

tesorter:
  threads: 8
```

---

## Repository Structure

```
CREATE/
├── workflow/
│   ├── Snakefile
│   └── rules/
│       ├── 01_tesorter.smk
│       ├── 02_merge.smk
│       ├── 03_validate.smk
│       ├── 04_prepare.smk
│       └── 05_evaluate.smk     # evaluation rules (requires original CREATE models)
├── scripts/
│   ├── merge_tesorter_results.py   # multi-db merge with priority rules
│   ├── prepare_create_training.py  # TEsorter TSV → CREATE-format FASTA
│   ├── prepare_test_fasta.py       # testdata.tsv → test FASTA
│   ├── evaluate_create.py          # hierarchical LCPN evaluation
│   └── plot_training_results.py    # training metrics visualization
├── box_classifier/
│   ├── boxes_config.py             # hierarchical node definitions + token matching
│   ├── te_box_classifier_segmented.py
│   └── validate_tesorter.py        # cross-validation: domain vs. text classifier
├── config/
│   └── pipeline.yaml
├── data/
│   ├── raw/                        # raw input FASTAs (not tracked in git)
│   ├── dfam/                       # Dfam conversion utilities + FamDB submodule
│   └── test/                       # test labels (testdata.tsv)
├── results/                        # pipeline outputs (not tracked in git)
├── environment.yml
└── README.md
```

---

## Output Format

**Training FASTA header:** `>ID|TE@ClassI@LTR@Gypsy|Species`

**Validation split files** (under `results/03_validate/{source}/`):

| File suffix | Contents |
|-------------|----------|
| `*_agree.tsv` | Both classifiers agree — primary training source |
| `*_text_unknown.tsv` | Text classifier unknown; kept if domain evidence exists |
| `*_disagree.tsv` | Classifiers conflict — excluded from training, kept for review |
| `*_non_te_by_text.tsv` | Text classifier identifies as non-TE — excluded |
| `*_tesorter_unknown.tsv` | TEsorter unknown — excluded |
| `*_both_unknown.tsv` | Both unknown — excluded |

---

## Merge Priority Rules

When a sequence appears in multiple TEsorter databases, the best annotation is selected by:

1. **Fewest unknown fields** across Order / Superfamily / Clade
2. **Order-specialized database** wins among ties (e.g., LINE → `rexdb-line` takes priority)
3. **Most domains annotated** as final tiebreaker

See `scripts/merge_tesorter_results.py` for the full priority table.

---

## Reference

This pipeline prepares training data for:

> Yang Q, et al. *CREATE: A Deep Learning-Based Hierarchical Transposable Element Classifier.* GitHub: [yangqi-cs/CREATE](https://github.com/yangqi-cs/CREATE)

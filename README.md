# IRIS Fungal Library

ITS2-based fungal identification system. Identifies filamentous fungi from Sanger sequencing data using NCBI ITS RefSeq + UNITE reference databases, a phylogenetic close-clade detection model, and Biolog confidence scoring rules.

## Quick start

```bash
# Launch the interactive menu
bash iris.sh
```

Options:
1. **Identify a sample** — trim → BLAST → report with close-clade notes
2. **Run benchmark** — score accuracy against the labeled ITS2 test dataset
3. **Rebuild reference library** — recompile databases and retrain the model

## Requirements

| Tool | Version | Purpose |
|------|---------|---------|
| Docker | ≥ 20 | Runs BLAST and cutadapt |
| Python | ≥ 3.9 | Pipeline analysis |
| pip packages | see below | BioPython, scikit-learn, pandas, matplotlib |

```bash
pip install biopython scikit-learn pandas matplotlib joblib
```

## Repository structure

```
IRIS-fungal-library/
├── iris.sh                  ← root TUI
│
├── id_pipeline/
│   ├── run.sh               ← interactive sample identification
│   ├── run.py               ← Python analysis runner
│   └── pipeline.py          ← shared library (all core functions)
│
├── benchmark/
│   ├── run.sh               ← interactive benchmark runner
│   ├── benchmark.py         ← process blast XML against ground truth
│   └── evaluate.py          ← score results by confidence-level rules
│
├── lib_prep/
│   ├── run.sh               ← interactive library prep menu
│   └── train_model.py       ← train close-clade LR model
│
├── models/                  ← pre-trained close-clade model (committed)
│   ├── logistic_regression_model.pkl
│   └── logistic_regression_scaler.pkl
│
├── notebooks/               ← original research notebooks (reference)
│
└── data/                    ← gitignored reference data
    └── README.md            ← instructions for populating data/
```

## Configuration

All pipelines respect the following environment variables:

| Variable | Default | Description |
|----------|---------|-------------|
| `IRIS_DATA_DIR` | `./data` | Path to reference data directory |
| `IRIS_TREE` | `$DATA_DIR/phylo/test_tree_fasttree.nwk` | FastTree Newick file |
| `IRIS_DB` | `$DATA_DIR/ITS_RefSeq_Fungi/ITS_RefSeq_Fungi` | BLAST database prefix |
| `IRIS_THREADS` | `4` | BLAST thread count |
| `ENTREZ_EMAIL` | *(required)* | Email for NCBI Entrez queries |

Set them in your shell before running, or export them from a `.env` file:

```bash
export ENTREZ_EMAIL="your_email@example.com"
export IRIS_DATA_DIR="/path/to/your/data"
bash iris.sh
```

## Pipeline overview

### 1. Sample identification (`id_pipeline/`)

```
Input FASTA
    │
    ▼ cutadapt (Docker)
ITS2-trimmed FASTA
    │
    ▼ BLASTn vs ITS RefSeq (Docker, word_size=8)
BLAST XML
    │
    ▼ pipeline.py
    ├─ Biolog confidence rules (4-rule system, pct identity thresholds)
    ├─ Taxonomy name correction (NCBI taxid lookup + change notes)
    └─ Close-clade LR model (6 phylogenetic distance features)
    │
    ▼
Report CSV
```

**Confidence levels:**
| Level | Rule |
|-------|------|
| `species` | ≥99% identity, single genus in top hits |
| `species_closely_related` | ≥97% identity, single genus |
| `genus` | ≥95% identity |
| `no_id` | below threshold |

**Close-clade detection:** A logistic regression model trained on a reciprocal BLAST of the reference database predicts whether phylogenetic distances indicate an ambiguous identification. When flagged, a note is appended to the report.

### 2. Benchmark (`benchmark/`)

Evaluates pipeline accuracy against ~400 labeled ITS2 sequences from the Fungal Barcoding dataset (Schoch et al., PNAS 2012).

Scoring rules:
- `species` confidence → genus **and** species must match ground truth
- `species_closely_related` / `genus` → genus must match
- `no_id` → correct when no reliable match exists

Reports accuracy at three stages: baseline → +taxonomy corrections → +LR close-clade model.

### 3. Library preparation (`lib_prep/`)

One-time setup to rebuild the reference library from scratch:

| Step | Where | Description |
|------|-------|-------------|
| 1 | Local | Merge ITS RefSeq + UNITE reference FASTA |
| 2 | Local | Trim to ITS2 region (cutadapt) |
| 3 | Local | Build BLAST database (makeblastdb) |
| 4 | Local | Reciprocal BLAST (reference vs itself) |
| 5 | **VPS** | Multiple sequence alignment (MAFFT) |
| 6 | **VPS** | Phylogenetic tree (FastTree) |
| 7 | Local | Train + save close-clade LR model |

Steps 5 and 6 require a VPS because the alignment of ~20,000 ITS2 sequences is computationally intensive. The resulting `.nwk` tree file is transferred back and placed in `data/phylo/`.

## Reference databases

| Database | Source | Version used |
|----------|--------|-------------|
| ITS RefSeq Fungi | NCBI Targeted Loci Project | Sept 2025 |
| UNITE reference release | unite.ut.ee | Feb 19, 2025 dynamic release |

## Citation

If using this pipeline, please cite:
- UNITE: Nilsson et al. (2023) *Nucleic Acids Research* doi:10.1093/nar/gkad1039
- NCBI ITS RefSeq: [ncbi.nlm.nih.gov/refseq/targetedloci](https://www.ncbi.nlm.nih.gov/refseq/targetedloci/)
- Fungal barcoding benchmark: Schoch et al. (2012) *PNAS* doi:10.1073/pnas.1117018109

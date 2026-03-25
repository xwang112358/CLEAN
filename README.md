# CLEAN — Data Branch

This branch contains the data files and data processing scripts for **CLEAN** (Contrastive Learning enabled Enzyme ANnotation), a system for predicting Enzyme Commission (EC) numbers from protein sequences using contrastive learning.

> Yu et al. "Enzyme function prediction using contrastive learning." *Science* 2023, 379(6639):1358–1363.

---

## Data Sources

### 1. SwissProt (UniProt Reviewed)

All training data originates from **SwissProt**, the manually curated, expertly reviewed section of the UniProt protein database.

- **URL**: https://www.uniprot.org/uniprotkb?query=reviewed:true
- **Contents**: Proteins with experimentally validated Enzyme Commission (EC) annotations
- **Total sequences used**: ~227,363 (full dataset in `split100.csv`)
- **EC numbers covered**: ~5,242 unique EC numbers

Only proteins with at least one EC annotation were included. Each protein is represented by its UniProt entry ID, EC number(s), and amino acid sequence.

### 2. PRICE Halogenase Benchmark

A curated benchmark dataset of **halogenase enzymes** used for evaluation.

- **Source**: Bhatt et al. (2019), Precursor-Remodeling Adenylation Enzymes
- **Files**: `app/data/inputs/price.fasta`, `app/data/datasets/price.csv`
- **Contents**: 61 halogenase sequences with known EC annotations

### 3. Halogenase Dataset

An additional halogenase test set included for inference examples.

- **File**: `app/data/datasets/halogenase.csv`

---

## Data Format

### CSV Format (training and inference input)

All CSV data files use the following three-column format:

| Column | Description | Example |
|--------|-------------|---------|
| `Entry` | UniProt protein ID | `Q9RYA6` |
| `EC number` | Enzyme Commission number | `3.5.2.6` |
| `Sequence` | Amino acid sequence (one-letter code) | `MKTLL...` |

### FASTA Format (inference input)

Standard FASTA format with UniProt entry ID as the header:

```
>Q9RYA6
MKTLLLTLVVVTIVCLDLGYTAKKNIILAHDLSSNKSVTDIYNRLNEEDISPDGKFTITF...
```

### Inference Output Format

Inference results are written to CSV with the following format:

```
Entry,EC predictions
Q9RYA6,EC:5.1.1.20/7.4553
O24527,EC:2.7.11.1/5.8561
Q5TZ07,EC:3.6.1.43/8.0610,EC:3.1.3.4/8.0627
```

Each predicted EC number is followed by `/score` (the separation score; higher = more confident). Multiple EC predictions may appear per entry.

---

## Dataset Files

| File | Size | Rows | Description |
|------|------|------|-------------|
| `app/data/split10.csv` | 3.5 MB | 7,758 | 10% random subset of SwissProt enzymes |
| `app/data/split30.csv` | 4.3 MB | 9,764 | 30% random subset of SwissProt enzymes |
| `app/data/split50.csv` | 12 MB | 29,431 | 50% random subset of SwissProt enzymes |
| `app/data/split70.csv` | 29 MB | 74,488 | 70% random subset of SwissProt enzymes |
| `app/data/split100.csv` | 86 MB | 227,363 | Full SwissProt enzyme dataset |
| `app/data/new.csv` | 186 KB | 392 | Example proteins for inference |
| `app/data/new.fasta` | 182 KB | 392 | FASTA version of `new.csv` |
| `app/data/inputs/price.fasta` | 61 KB | 61 | PRICE halogenase benchmark (FASTA) |
| `app/data/inputs/init.fasta` | — | — | Sample initialization FASTA |
| `app/data/datasets/price.csv` | 61 KB | 61 | PRICE halogenase benchmark (CSV) |
| `app/data/datasets/halogenase.csv` | 15 KB | — | Additional halogenase test cases |
| `app/results/inputs/price_maxsep.csv` | — | — | Sample inference output (max-separation) |

For 5-fold cross-validation splits, download from the project's Google Drive (see original paper supplementary).

---

## Data Processing Pipeline

The data flows through six sequential steps from raw sequences to EC predictions.

### Step 1: CSV → FASTA Conversion

**Script**: `app/src/CLEAN/utils.py` — `csv_to_fasta()`

Converts the CSV training/inference data into FASTA format required by the ESM-1b embedding model.

```python
from CLEAN.utils import csv_to_fasta
csv_to_fasta("data/split100.csv", "data/split100.fasta")
```

### Step 2: ESM-1b Embedding Generation

**Script**: `app/src/CLEAN/utils.py` — `retrive_esm1b_embedding()`

Runs Facebook's ESM-1b protein language model on each sequence to generate a 1280-dimensional embedding vector per protein. These embeddings capture evolutionary and structural information.

```python
from CLEAN.utils import retrive_esm1b_embedding
retrive_esm1b_embedding("split100")  # reads data/split100.fasta
# Output: data/esm_data/split100/*.pt  (one .pt file per protein)
```

- **Model**: ESM-1b (`esm1b_t33_650M_UR50S`), ~650M parameters
- **Output dimension**: 1,280 per sequence
- **Output location**: `data/esm_data/<split_name>/`

### Step 3: Distance Map Precomputation

**Script**: `app/src/CLEAN/distance_map.py` and `utils.py` — `compute_esm_distance()`

Precomputes pairwise Euclidean distances between all protein embeddings and aggregates them by EC class for efficient training.

```python
from CLEAN.utils import compute_esm_distance
compute_esm_distance("split100")
# Output: data/distance_map/split100.pkl
```

- **Output location**: `data/distance_map/<split_name>.pkl`

### Step 4: Model Training

**Scripts**: `app/train-triplet.py` or `app/train-supconH.py`

Trains the CLEAN neural network (a layer-normalized MLP) using contrastive loss to produce EC-discriminative embeddings.

**Triplet margin loss** (recommended for larger datasets ≥ split50):
```bash
python train-triplet.py --split split100 --epochs 2000
```

**SupCon-Hard loss** (recommended for smaller datasets):
```bash
python train-supconH.py --split split10 --epochs 1500
```

- **Architecture**: LayerNormNet (defined in `src/CLEAN/model.py`)
- **Output**: `data/model/<split_name>_<loss_type>.pth`
- **Recommended epochs**: 1500 (split10), 2000 (split50/100)

### Step 5: EC Number Inference

**Script**: `app/src/CLEAN/infer.py` — `infer_maxsep()` or `infer_pvalue()`

Assigns EC numbers to query sequences by comparing their embeddings to the training EC cluster centroids.

**Max-separation algorithm** (recommended — deterministic, no hyperparameters):
```bash
python CLEAN_infer_fasta.py -i data/inputs/price.fasta -o results/ --split split100 --maxsep
```

**P-value algorithm** (tunable via `--p_value` and `--nk_random`):
```bash
python CLEAN_infer_fasta.py -i data/inputs/price.fasta -o results/ --split split100 --p_value 1e-5
```

- **Output**: `results/<input_name>_maxsep.csv` or `results/<input_name>_pvalue.csv`

### Step 6: Confidence Estimation

**Script**: `app/gmm.py`

Trains an ensemble of Gaussian Mixture Models (GMMs) on the separation scores from Step 5 to convert raw scores into calibrated confidence values.

```bash
python gmm.py --split split100
# Output: data/gmm_test/<split_name>/  (fitted GMM models)
```

The GMM assigns each prediction a reliability score, allowing users to filter high-confidence annotations.

---

## Repository Structure (this branch)

```
├── README.md                          # This file
├── .gitignore
└── app/
    ├── requirements.txt               # Python dependencies
    ├── CLEAN_infer_fasta.py           # Inference entry point (FASTA input)
    ├── CLEAN_inference.py             # Extended inference utilities
    ├── CLEAN_inference.sh             # Bash inference wrapper
    ├── train-triplet.py               # Training: triplet margin loss
    ├── train-supconH.py               # Training: SupCon-Hard loss
    ├── gmm.py                         # Confidence estimation (GMM ensemble)
    ├── data/
    │   ├── split10.csv                # Training data (10%)
    │   ├── split30.csv                # Training data (30%)
    │   ├── split50.csv                # Training data (50%)
    │   ├── split70.csv                # Training data (70%)
    │   ├── split100.csv               # Training data (100%)
    │   ├── new.csv                    # Example inference data
    │   ├── new.fasta                  # Example inference data (FASTA)
    │   ├── inputs/
    │   │   ├── price.fasta            # PRICE halogenase benchmark
    │   │   └── init.fasta             # Sample initialization input
    │   └── datasets/
    │       ├── price.csv              # PRICE halogenase benchmark (CSV)
    │       └── halogenase.csv         # Additional halogenase examples
    ├── results/
    │   └── inputs/
    │       └── price_maxsep.csv       # Sample inference output
    └── src/CLEAN/
        ├── utils.py                   # CSV↔FASTA, ESM embedding, EC mapping
        ├── dataloader.py              # PyTorch data loaders
        ├── infer.py                   # Inference algorithms
        ├── distance_map.py            # Pairwise distance computation
        └── evaluate.py                # Evaluation metrics (precision, recall, F1)
```

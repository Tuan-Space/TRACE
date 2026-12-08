# Transcriptomics-based Cytotoxicity Prediction

## Overview

**Script:** `TRACE.py` (uploaded research script, preserved without code changes).

This script trains a random-forest classifier using drug-induced gene-expression profiles and continuous `LN_IC50` values, evaluates it using nested stratified cross-validation, and ranks independent test samples by predicted high-cytotoxicity probability.

It performs 20-gene feature selection by absolute Pearson correlation with continuous `LN_IC50`, reselecting features inside each inner training fold to reduce data leakage.

## Provided Datasets

The `data/` directory contains four data files:

- **`data/train_DEMO.csv`** — An example of `train.csv`, containing a subset of the original training dataset for demonstrating model training and evaluation.
- **`data/test_DEMO.csv`** — An example of `test.csv`, provided for demonstrating model prediction and sample ranking.
- **`data/SMILES.csv`** — Molecular structures in a standard format (SMILES) corresponding to the complete training dataset.
- **`data/HCS_48h.csv`** — Experimental cell viability data for 604 traditional Chinese medicines following 48 hours of treatment.

## Input and Configuration

- **`train.csv`**: Rows are training samples; the first column is the sample identifier (CSV index); gene-expression columns are features; `LN_IC50` is the continuous response and must be the final column because the script takes `train.iloc[:, :-1]` as features.
- **`test.csv`**: Rows are samples to rank; the first column is the sample identifier; its feature columns must include the genes selected from training. No `LN_IC50` column is required.
- Edit `ROOT = "*"` in `TRACE.py` to point to the directory containing these files before running. The code is intentionally retained as provided; the asterisk is a placeholder, not a ready-to-use path.
- The classification rule is:
  - `LN_IC50 < 1.6` → high cytotoxicity (class 1).
  - Otherwise → class 0.

  The predicted probability refers to class 1.

## Evaluation and Outputs

- **Outer 5-fold stratified cross-validation** estimates generalization performance using out-of-fold (OOF) predictions.
- **Inner 4-fold stratified cross-validation** performs gene reselection and hyperparameter search, with mean ROC-AUC as the selection criterion.
- Reported metrics include:
  - ROC-AUC
  - Average precision (AP)
  - Accuracy
  - Balanced accuracy
  - Matthews correlation coefficient (MCC)
  - Per-class precision, recall, and F1
  - Brier score
  - Calibration statistics
- Gene-selection frequency and chosen hyperparameters are recorded for each outer fold.
- Finally, the script tunes and fits a model using the full input training set and produces a ranked test-set prediction table.

Generated Excel tables and a PDF calibration plot are written to `<ROOT>/nested_cv/`. These are generated results, not bundled datasets.

## Requirements and Usage

### Python Requirements

- `numpy`
- `pandas`
- `scikit-learn`
- `matplotlib`
- `openpyxl`

### Usage

To run the script using the provided demonstration datasets:

1. Copy `data/train_DEMO.csv` and `data/test_DEMO.csv` to the working data directory and rename them to `train.csv` and `test.csv`, respectively.
2. Edit `ROOT` in `TRACE.py` to point to the directory containing these input files.
3. Run the script using the following command:

   ```bash
   python TRACE.py
   ```

The `SMILES.csv` and `HCS_48h.csv` files are provided as supplementary research data and are not required as direct inputs to `TRACE.py`.

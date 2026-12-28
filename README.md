# Transcriptomics-based cytotoxicity prediction

**Script:** [`TRACE.py`](https://anonymous.4open.science/r/TRACE-C47F/TRACE.py)

This script trains a random-forest classifier using drug-induced transcriptomic profiles and continuous `LN_IC50` values, evaluates it using nested stratified cross-validation, and ranks independent test samples by predicted high-cytotoxicity probability. It performs **20-gene feature selection by absolute Pearson correlation with continuous `LN_IC50`**, reselecting features inside each inner training fold to reduce data leakage. Cross-validation groups samples by `pert_id` parsed from their identifiers, so samples with the same `pert_id` remain in the same fold.

### Provided datasets

The `data/` directory contains five files:

- `data/train.csv` — Training data, used for model training and evaluation.
- `data/test.csv` — Test data, used for model prediction and sample ranking.
- `data/SMILES.csv` — Molecular structures in a standard format (SMILES) corresponding to the complete training dataset.
- `data/HCS_48h.csv` — Experimental cell viability data for 604 traditional Chinese medicines following 48 hours of treatment.
- `data/SDF.rar` — RAR archive containing the standard SDF files for the 24 compounds described in the article.

### Input and configuration

- `train.csv`: rows are training samples; the first column is the sample identifier (CSV index); transcriptomic columns are features; `LN_IC50` is the continuous response and **must be the final column** because the script takes `train.iloc[:, :-1]` as features. The script extracts `pert_id` with the pattern `BRD-[A-Z0-9]+` from the training sample identifiers; at least 95% must contain a match, or it raises an error.
- `test.csv`: rows are samples to rank; the first column is the sample identifier; its feature columns must include the genes selected from training. No `LN_IC50` column is required.
- Edit `ROOT = "*"` in `TRACE.py` to point to the directory containing these files **before running**. The asterisk is a placeholder, not a ready-to-use path.
- The classification rule is `LN_IC50 < 1.6` → high cytotoxicity (class 1); otherwise class 0. The predicted probability refers to class 1.

### Evaluation and outputs

- Outer **5-fold stratified group** cross-validation estimates generalization performance using out-of-fold (OOF) predictions.
- Inner **4-fold stratified group** cross-validation performs gene reselection and hyperparameter search, with mean ROC-AUC as the selection criterion.
- Reported metrics include ROC-AUC, PRAUC, accuracy, balanced accuracy, MCC, per-class precision/recall/F1, Brier score, and calibration statistics.
- Gene-selection frequency and chosen hyperparameters are recorded for each outer fold. The outputs also include a sample-to-`pert_id` map and the `pert_id` values held out in each outer fold.
- Finally, the script tunes and fits a model using the full input training set and produces a ranked test-set prediction table.

Generated Excel tables and a PDF calibration plot are written to `<ROOT>/nested_cv/`.
### Requirements and usage

**Python requirements:** `numpy`, `pandas`, `scikit-learn`, `matplotlib`, and `openpyxl`.

To run the script using the provided demonstration datasets:

1. Copy `data/train.csv` and `data/test.csv` to the working data directory and rename them to `train.csv` and `test.csv`, respectively.
2. Edit `ROOT` in `TRACE.py` to point to the directory containing these input files.
3. Run the script using the following command:

   ```bash
   python TRACE.py
   ```

The `SMILES.csv` and `HCS_48h.csv` files are provided as supplementary research data and are not required as direct inputs to `TRACE.py`.

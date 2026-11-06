# TRACE: Transcriptomic and Chemical profiling for Explainable analysis of botanical extracts

Code accompanying the TRACE research framework for prioritizing bioactive botanical extracts and investigating their constituent chemical substructures. The repository includes two complementary workflows: transcriptomics-based cytotoxicity prediction and molecular substructure mining.

## Transcriptomics-based cytotoxicity prediction

**Script:** [`TRACE.py`](TRACE.py) (uploaded research script, preserved without code changes).

This script trains a random-forest classifier using drug-induced gene-expression profiles and continuous `LN_IC50` values, evaluates it using nested stratified cross-validation, and ranks independent test samples by predicted high-cytotoxicity probability. It performs **20-gene feature selection by absolute Pearson correlation with continuous `LN_IC50`**, reselecting features inside each inner training fold to reduce leakage.

### Input and configuration

- `train.csv`: rows are training samples; the first column is the sample identifier (CSV index); gene-expression columns are features; `LN_IC50` is the continuous response and **must be the final column** because the script takes `train.iloc[:, :-1]` as features.
- `test.csv`: rows are samples to rank; the first column is the sample identifier; its feature columns must include the genes selected from training. No `LN_IC50` column is required.
- Edit `ROOT = "*"` in `TRACE.py` to point to the directory containing these files **before running**. The code is intentionally retained as provided; the asterisk is a placeholder, not a ready-to-use path.
- The classification rule is `LN_IC50 < 1.6` → high cytotoxicity (class 1); otherwise class 0. The predicted probability refers to class 1.

### Evaluation and outputs

- Outer **5-fold** stratified cross-validation estimates generalization performance using out-of-fold (OOF) predictions.
- Inner **4-fold** stratified cross-validation performs gene reselection and hyperparameter search, with mean ROC-AUC as the selection criterion.
- Reported metrics include ROC-AUC, average precision (PR-AUC/AP), accuracy, balanced accuracy, MCC, per-class precision/recall/F1, Brier score, and calibration statistics.
- Gene-selection frequency and chosen hyperparameters are recorded for each outer fold.
- Finally, the script tunes and fits a model using the full training set and produces a ranked test-set prediction table.

Generated Excel tables and a PDF calibration plot are written to `<ROOT>/nested_cv/`. These are generated results, not bundled datasets.

**Additional Python requirements:** `numpy`, `pandas`, `scikit-learn`, `matplotlib`, and `openpyxl`. With the input CSV files in place and `ROOT` configured, run:

```bash
python TRACE.py
```

**Reproducibility note:** The script selects genes by absolute correlation with continuous `LN_IC50`; the accompanying manuscript describes 20-gene selection based on random-forest importance ranking. These should not be described as identical selection procedures. The repository does not currently include the training/test CSV datasets or a fully automated end-to-end manuscript reproduction pipeline.

## Molecular substructure mining

A research-oriented toolkit for mining, processing, organizing, visualizing, and classifying molecular substructures.

This repository contains workflow scripts and the MoSS mining program.

## Overview

The numbered files form a staged molecular substructure mining workflow:

1. Construct analysis groups and prepare molecular representations.
2. Convert molecular records into the input format required by MoSS.
3. Run frequent and discriminative molecular substructure mining with MoSS.
4. Process MoSS results and map discovered fragments back to molecules.
5. Generate and organize molecular structure representations.
6. Arrange, classify, and visualize molecular structures.
7. Produce classification summaries and descriptive visualizations.

Stage 3 is implemented by the shell script `3_moss.command`; therefore, there is no `3_*.py` file.

## Repository Structure

- `1_get_two_groups.py` — group construction, molecular preprocessing, and dimensionality-reduction preparation.
- `2_data_preparation.py` — creation of MoSS-compatible input files.
- `3_moss.command` — command-line workflow for running two MoSS mining jobs.
- `moss.jar` — MoSS Molecular Substructure Miner.
- `4_1_process_results.py` — processing and filtering of mined substructures.
- `4_2_umap_and_to_smiles.py` — mapping of fragments to molecules and visualization support.
- `5_get_mol_struc.py` — generation and organization of molecular structure representations.
- `6_1_arrange_data.py`, `6_2_arrange_data.py`, and `6_3_umap.py` — data arrangement and UMAP visualization.
- `6_classification.py` — structural classification utilities.
- `7_basic_stats.py`, and `7_class_stats.py` — descriptive statistics and summary visualizations.

## Requirements

- Python 3
- A Java Runtime Environment with the `java` command available
- A Unix-like shell for `3_moss.command` (Linux, macOS, or WSL)

Main Python packages used by the workflow include:

- pandas
- NumPy
- RDKit
- Matplotlib
- Seaborn
- NetworkX
- UMAP-learn
- joblib
- tqdm
- openpyxl

A possible Conda-based installation is:

```bash
conda create -n substructure-mining -c conda-forge \
  python pandas numpy rdkit matplotlib seaborn networkx \
  umap-learn joblib tqdm openpyxl

conda activate substructure-mining
```

## Usage

Run the scripts from the repository root because the workflow uses predefined relative paths. Review the input and output paths near the beginning of each script and adapt them to your local project layout before execution.

A typical workflow starts with:

```bash
python 1_get_two_groups.py
python 2_data_preparation.py
bash 3_moss.command
```

After MoSS finishes, run the relevant stage 4–7 scripts for result processing, structure generation, classification, and visualization.

## MoSS Configuration

`3_moss.command` starts two background MoSS jobs using:

```bash
java -cp moss.jar moss.Miner [options] <input> <substructure-output> <identifier-output>
```

The configured options control:

- Minimum and maximum fragment size
- Support thresholds for the focus and complement groups
- Aromaticity matching
- Ring detection for five- and six-membered rings
- Full-ring extensions
- Exclusion of fragments with incomplete marked rings
- Inversion of the focus/complement split for the second mining job

Detailed option descriptions and file formats are available in the [official MoSS documentation](https://borgelt.net/doc/moss/moss.html).

## Notes

- The repository intentionally excludes datasets and generated results.
- The scripts are workflow-oriented rather than a packaged command-line application.
- Several scripts use predefined relative paths and may require local path adjustments.
- Plotting scripts may require an installed Arial-compatible font or local font configuration.
- MoSS input is expected to follow the format documented by the original software.

## MoSS License and Attribution

MoSS is distributed under the MIT License (also known as the Expat License).

Copyright (c) 2002-2014 Christian Borgelt

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

See the [official MoSS documentation and license](https://borgelt.net/doc/moss/moss.html#license) for additional information.

No separate open-source license is assigned to the original Python workflow scripts in this repository.

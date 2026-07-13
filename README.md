# Molecular Substructure Mining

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

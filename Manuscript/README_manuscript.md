# A Nasal Microbiome Wellness Index for Health-Referenced Scoring Across Heterogeneous 16S rRNA Gene Amplicon Datasets

**Barrera-Suarez, M.A., et al. — manuscript under review**

The **Nasal Microbiome Wellness Index (NMWI)** is a continuous, health-referenced score that summarizes how strongly a nasal microbiome profile resembles microbiome configurations observed in healthy versus non-healthy individuals.

The NMWI was developed from multi-study 16S rRNA gene amplicon data using **L1-regularized (LASSO) logistic regression**. The model uses taxonomic relative abundances and returns the fitted **log-odds of the healthy/control state**:

- **NMWI > 0:** more healthy-like microbiome configuration
- **NMWI < 0:** more non-healthy-like microbiome configuration
- **|NMWI|:** strength of the model prediction

A score of zero is the model-derived decision boundary and should not be interpreted as a universal biological or clinical cutoff. For research use only; not for diagnosis.

> **Scope of this folder:** curated metadata, processed taxonomic feature tables, derived analysis outputs, model-analysis code, and notebooks used to reproduce the NMWI manuscript analyses and figures.

---

## Study overview

The NMWI development cohort contains:

- **1,654 nasal microbiome samples**
- **589 healthy/control samples**
- **1,065 non-healthy/case samples**
- **27 studies**
- **7 chronic disease categories**
- **184 retained taxonomic features**

The independent validation cohort contains **350 samples from 11 studies**.

The final NMWI model retains **24 non-zero taxonomic coefficients** from the 184-feature input space:

- **14 positive coefficients**
- **10 negative coefficients**
- **160 coefficients shrunk to zero**

---

## NMWI model

The final NMWI is implemented with scikit-learn logistic regression using:

```python
LogisticRegression(
    penalty="l1",
    solver="liblinear",
    class_weight="balanced",
    C=0.9375,
    max_iter=2000,
    random_state=42
)
```

The model is fit to the **184 relative-abundance features without additional transformation or standardization**. The NMWI score for a sample is obtained using the model's `decision_function`, corresponding to the fitted log-odds of the healthy/control class.

---

## Reproduce the study

### Folder structure

```text
NMWI/
├── Manuscript/
│   ├── Codes/
│   │   ├── Auxiliary_files/
│   │   │   ├── 10x10cv.py
│   │   │   ├── Generate_data_index.py
│   │   │   ├── make_Table_S7.py
│   │   │   ├── nested_LOSO.py
│   │   │   ├── NMWI.py
│   │   │   ├── PCoA_analysis_.R
│   │   │   └── Supplementary_R_codes.R
│   │   │
│   │   └── Manuscript-Figures/
│   │       ├── Table1.ipynb
│   │       ├── Figure1.ipynb
│   │       ├── Figure2.ipynb
│   │       ├── Figure3.ipynb
│   │       ├── Figure4.ipynb
│   │       └── Figure5.ipynb
│   │
│   ├── Data/
│   │   ├── Input/
│   │   │   ├── Additional file 1.xlsx
│   │   │   └── AlphaDiversity_metrics.csv
│   │   │
│   │   └── Output/
│   │       ├── 10x10_cutoff_fold_results.csv
│   │       ├── 10x10_cutoff_summary.csv
│   │       ├── 10x10_oof_predictions.csv
│   │       ├── Genus_level_raw_count_featureTable.tsv
│   │       ├── nested_loso_coefficients.tsv
│   │       ├── nested_loso_oof_predictions.tsv
│   │       ├── nested_loso_summary.tsv
│   │       ├── NMWI_coefficients_v1.0.csv
│   │       ├── NMWI_sample_scores.csv
│   │       ├── Table_S7.csv
│   │       └── training_set.tsv
│   │
│   ├── Feature_tables/
│   │   └── Final__<BioProject>_final_table_depth.tsv
│   │
│   ├── environment.yml
│   └── README_manuscript.md
│
├── CITATION.cff
└── LICENSE
```

All paths in this README are relative to `Manuscript/`, unless noted otherwise.

`Data/Input/` contains the source files used by the analysis code, and `Data/Output/` contains the derived results read by the notebooks; see [Data and outputs](#data-and-outputs) for a description of each file.
`Feature_tables/` contains the processed BioProject-level taxonomic feature tables.

### Software requirements

The Python analyses were developed and tested using the versions specified in [`environment.yml`](environment.yml):

```text
Python: 3.12.2
pandas: 2.3.2
numpy: 2.2.6
scipy: 1.16.2
scikit-learn: 1.7.2
matplotlib: 3.10.6
seaborn: 0.13.2
openpyxl: 3.1.5
jupyter: 1.1.1
```

The R analyses are in two scripts in `Codes/Auxiliary_files/` and use:

```text
vegan: 2.7-1
ade4: 1.7-23
ggplot2: 3.5.2
lme4: 1.1-37
lmerTest
dplyr
broom
```

### How to reproduce the notebooks

#### 1. Clone the repository

```bash
git clone https://github.com/mabarrera12/NMWI.git
cd NMWI/Manuscript
```

#### 2. Create and activate the Python environment

```bash
conda env create -f environment.yml
conda activate nmwi
```

Then start Jupyter:

```bash
jupyter notebook
```

### Run the notebooks

Run the manuscript notebooks in:

```text
Codes/Manuscript-Figures/
```

Each notebook reproduces the corresponding manuscript figure or table and calls the required auxiliary code when needed. Computationally intensive analyses, including nested LOSO and repeated 10×10 cross-validation, have already been run. Their outputs are stored in:

```text
Data/Output/
```

To reduce runtime, the notebooks read these precomputed CSV/TSV files rather than rerunning the analyses.

### Data and outputs

#### `Data/Input/`

- `Additional file 1.xlsx` — study- and sample-level metadata used to define the development and validation cohorts.
- `AlphaDiversity_metrics.csv` — alpha-diversity metrics computed using QIIME 2 and exported to CSV for downstream analyses.

#### `Data/Output/`

Derived results read by the manuscript notebooks. Each file is written by the script or notebook named below.

- `NMWI_coefficients_v1.0.csv` — the complete, canonical NMWI model: intercept and all 184 feature coefficients, including zero-weight features. Written by `Codes/Manuscript-Figures/Figure2.ipynb`.
- `NMWI_sample_scores.csv` — NMWI score and sample metadata (disease, sex, age, sampling location, 16S region) for the 1,654 development samples. Written by `Figure2.ipynb`.
- `Table_S7.csv` — Supplementary Table S7: the model coefficients with their taxonomy. Written by `make_Table_S7.py` from `NMWI_coefficients_v1.0.csv`.
- `training_set.tsv` — relative abundances of the 184 features with study- and sample-level metadata for the 1,654 development samples. Written by `Generate_data_index.py`.
- `Genus_level_raw_count_featureTable.tsv` — raw genus-level read counts of the 184 features for the same samples. Written by `Generate_data_index.py`.
- `nested_loso_oof_predictions.tsv`, `nested_loso_summary.tsv`, `nested_loso_coefficients.tsv` — nested leave-one-study-out (LOSO) validation: held-out predictions for each sample, performance and selected `C` per fold, and coefficients per fold. Written by `nested_LOSO.py`.
- `10x10_oof_predictions.csv`, `10x10_cutoff_fold_results.csv`, `10x10_cutoff_summary.csv` — repeated 10×10 cross-validation: out-of-fold predictions, and performance across score cutoffs per fold and summarized. Written by `10x10cv.py`.

### Reproducibility notes

- Run notebooks **top to bottom in a fresh kernel** from the `Manuscript/` folder.

---

## Citation

Citation metadata are provided in [`CITATION.cff`](../CITATION.cff). GitHub's **Cite this repository** option can also be used.

The preferred citation is the associated manuscript:

> Barrera-Suarez, M.A., et al. *A Nasal Microbiome Wellness Index for Health-Referenced Scoring Across Heterogeneous 16S rRNA Gene Amplicon Datasets* Manuscript under review.

The citation metadata will be updated with the final journal and DOI after publication.

---

## License

This repository is distributed under the **MIT License**. See [`LICENSE`](../LICENSE) for details.

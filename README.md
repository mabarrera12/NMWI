# A Nasal Microbiome Wellness Index for Health-Referenced Scoring Across Heterogeneous 16S rRNA Gene Amplicon Datasets

**Barrera-Suarez, M.A., et al. — manuscript under review**

The **Nasal Microbiome Wellness Index (NMWI)** is a continuous, health-referenced score that summarizes how strongly a nasal microbiome profile resembles microbiome configurations observed in healthy versus non-healthy individuals.

The NMWI was developed from multi-study 16S rRNA gene amplicon data using **L1-regularized (LASSO) logistic regression**. The model uses taxonomic relative abundances and returns the fitted **log-odds of the healthy/control state**:

- **NMWI > 0:** more healthy-like microbiome configuration
- **NMWI < 0:** more non-healthy-like microbiome configuration
- **|NMWI|:** strength of the model prediction

A score of zero is the model-derived decision boundary and should not be interpreted as a universal biological or clinical cutoff. For research use only; not for diagnosis.

> **Repository scope:** this repository contains curated metadata, processed taxonomic feature tables, derived analysis outputs, model-analysis code, and notebooks used to reproduce the NMWI manuscript analyses and figures. It also includes a pipeline to score new samples from FASTQ files.
>
> - **Want to reproduce the manuscript analyses and figures?** See [Part 1: Reproduce the study](#part-1-reproduce-the-study).
> - **Want to score your own samples?** See [Part 2: Score your own samples](#part-2-score-your-own-samples).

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

## Part 1: Reproduce the study

### Repository structure

```text
NMWI/
├── Codes/
│   ├── Auxiliary_files/
│   │   ├── 10x10cv.py
│   │   ├── Generate_data_index.py
│   │   ├── make_Table_S7.py
│   │   ├── nested_LOSO.py
│   │   ├── NMWI.py
│   │   ├── PCoA_analysis_.R
│   │   └── Supplementary_R_codes.R
│   │
│   └── Manuscript-Figures/
│       ├── Table1.ipynb
│       ├── Figure1.ipynb
│       ├── Figure2.ipynb
│       ├── Figure3.ipynb
│       ├── Figure4.ipynb
│       └── Figure5.ipynb
│
├── Data/
│   ├── Input/
│   │   ├── Additional file 1.xlsx
│   │   └── AlphaDiversity_metrics.csv
│   │
│   └── Output/
│       ├── 10x10_cutoff_fold_results.csv
│       ├── 10x10_cutoff_summary.csv
│       ├── 10x10_oof_predictions.csv
│       ├── Genus_level_raw_count_featureTable.tsv
│       ├── nested_loso_coefficients.tsv
│       ├── nested_loso_oof_predictions.tsv
│       ├── nested_loso_summary.tsv
│       ├── NMWI_coefficients_v1.0.csv
│       ├── NMWI_sample_scores.csv
│       ├── Table_S7.csv
│       └── training_set.tsv
│
├── Feature_tables/
│   └── Final__<BioProject>_final_table_depth.tsv
│
├── pipeline/
│   ├── qiime_to_NMWI.sh
│   ├── classify_blocks.py
│   ├── clean_genus_table.py
│   ├── convert_classifier_to_blocks.py
│   ├── download_blocks.sh
│   ├── NMWI_coefficients.csv
│   ├── NMWI_pipeline_workflow.png
│   └── blocks.sha256
│
├── example/
│   ├── ERR10221163_1.fastq.gz
│   ├── SRR7234798_1.fastq.gz
│   └── SRR29054514_1.fastq.gz
│
├── .github/workflows/docker.yml
├── .dockerignore
├── .gitignore
├── CITATION.cff
├── Dockerfile
├── environment.yml
├── LICENSE
└── README.md
```

`Data/Input/` contains the source files used by the analysis code, and `Data/Output/` contains the derived results read by the notebooks; see [Data and outputs](#data-and-outputs) for a description of each file.
`Feature_tables/` contains the processed BioProject-level taxonomic feature tables.
`pipeline/` contains the workflow that computes the NMWI from a FASTQ file (see [Part 2](#part-2-score-your-own-samples)). `pipeline/NMWI_coefficients.csv` is an identical copy of `Data/Output/NMWI_coefficients_v1.0.csv`, kept next to the script so the pipeline and the Docker image use the same final model. `Dockerfile` and `.github/workflows/docker.yml` build the Docker image of that workflow.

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
cd NMWI
```

All commands below assume the repository root (`NMWI/`) is the working directory.

#### 2. Create and activate the Python environment

```bash
conda env create -f environment.yml
conda activate nmwi
```

Start Jupyter with:

```bash
jupyter notebook
```

### Run the notebooks

Run the manuscript notebooks in:

```text
Codes/Manuscript-Figures/
```

Each notebook reproduces the corresponding manuscript figure or table and calls the required auxiliary code when needed. This environment is only for the notebooks. To score FASTQ files, see [Part 2](#part-2-score-your-own-samples). Computationally intensive analyses, including nested LOSO and repeated 10×10 cross-validation, have already been run. Their outputs are stored in:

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

- Run notebooks **top to bottom in a fresh kernel** from the repository root (`NMWI/`).

---

## Part 2: Score your own samples

![NMWI scoring pipeline](pipeline/NMWI_pipeline_workflow.png)

The `pipeline/` folder contains a workflow that takes **one 16S rRNA FASTQ file** and returns its **NMWI score**. It uses QIIME 2 2024.10 and the same processing used to build the model:

1. Denoising with DADA2 (`--p-trim-left 15 --p-trunc-len 0 --p-trunc-q 20`)
2. Taxonomic classification with a SILVA 138 naive Bayes classifier (confidence 0.7)
3. Removal of unassigned, chloroplast, mitochondria, eukaryote and archaea reads
4. Collapse to genus level and taxonomy cleaning (the same cleaning as the training code)
5. Relative abundance over the 184 NMWI features, then the score from `NMWI_coefficients.csv`

**Notes:**

- The classifier is stored in 15 blocks that are loaded one at a time. This gives results identical to `qiime feature-classifier classify-sklearn` but needs about 1 GB of memory for taxonomy instead of about 20 GB.
- Samples are processed one at a time here, while in the manuscript DADA2 was run per BioProject. Scores can therefore differ slightly from those in `Data/Output/NMWI_sample_scores.csv`.
- The pipeline does not overwrite results. To rerun a sample, choose another `-o` folder or delete the old one.

There are two ways to run it: with **Docker** (our recommendation) or **without Docker**. See [Choose how to run it](#choose-how-to-run-it).

### Requirements

**Input:** one FASTQ file per sample (`.fastq` or `.fastq.gz`): single-end reads, or the forward reads (`_1`) of paired-end data. Reverse reads (`_2`) are not used.

The computer requirements depend on the option you choose below.

### Choose how to run it

Both options run the same pipeline.


| Option                                            | Best for                                    | You need                                                                                                  |
| --------------------------------------------------- | --------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| [**A. Docker**](#option-a-docker) (recommended)   | Your own computer (Windows, macOS or Linux) | Docker, 8 GB of RAM, about 20 GB of free disk space                                                       |
| [**B. Without Docker**](#option-b-without-docker) | Computers where you cannot install Docker   | QIIME 2 2024.10 (amplicon distribution), at least 4 GB of available memory, about 7 GB of free disk space |

Option A downloads about 11 GB the first time, and QIIME 2 is included. Option B downloads 4.6 GB, and you install QIIME 2 yourself.

### NMWI command

The pipeline settings are the same in both options. Only the start of the command and the file paths change:


| Option                | Command                                                                               |
| ----------------------- | --------------------------------------------------------------------------------------- |
| **A. Docker**         | `docker run … nmwi -i /data/fastq/sampleA.fastq.gz -o /data/results`                 |
| **B. Without Docker** | `bash pipeline/qiime_to_NMWI.sh -i fastq/sampleA.fastq.gz -o results -b silva_blocks` |

Each command reads one FASTQ file and writes that sample's NMWI score to the output folder. The `…` stands for the Docker settings, explained in [Option A](#option-a-docker).

**Settings:**


| Setting     | Meaning                                                                                                                                                                                                                        |
| ------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `-i FILE`   | **Required.** The input FASTQ file (`.fastq` or `.fastq.gz`): single-end reads or the forward (`_1`) reads.                                                                                                                    |
| `-o FOLDER` | Output folder. It is created if it does not exist, including any folders inside it (for example `-o results/batch1`). Each sample gets its own subfolder, `FOLDER/<sample>/`. Default: the current folder (`/data` in Docker). |
| `-b FOLDER` | Folder with the SILVA classifier blocks. Only needed in [Option B](#option-b-without-docker); the Docker image already includes them.                                                                                          |
| `-h`        | Show the help and exit.                                                                                                                                                                                                        |
| `-v`        | Show the pipeline version and exit.                                                                                                                                                                                            |

### Option A: Docker

#### Step 1. Install Docker

- **Windows or macOS:** install [Docker Desktop](https://www.docker.com/products/docker-desktop/), open it, and wait until it says Docker is running. In Docker Desktop, go to **Settings → Resources** and set **Memory** to at least 8 GB, or as close as your computer allows. On Windows, accept the WSL 2 installation if it is offered.
- **Linux:** install [Docker Engine](https://docs.docker.com/engine/install/). To run Docker without `sudo`, follow the [post-installation steps](https://docs.docker.com/engine/install/linux-postinstall/).

Check that Docker works:

```bash
docker run --rm hello-world
```

#### Step 2. Download the NMWI image

```bash
docker pull ghcr.io/mabarrera12/nmwi:dev
```

**Mac with Apple Silicon (M-series):** the image is built for Intel/AMD processors, because QIIME 2 2024.10 is not available for ARM. Add `--platform linux/amd64` to both `docker pull` and `docker run`:

```bash
docker pull --platform linux/amd64 ghcr.io/mabarrera12/nmwi:dev
```

Docker then runs the image through emulation. If your Docker Desktop has the option **Use Rosetta for x86_64/amd64 emulation on Apple Silicon** (under **Settings → General**), turning it on makes it faster.

#### Step 3. Organize your files

Docker only sees the folder you share with it (see `-v` below), so keep your FASTQ files and results together in one project folder. For example:

```text
my_project/
├── fastq/                  <- put your FASTQ files here
│   ├── sampleA.fastq.gz
│   └── sampleB.fastq.gz
└── results/                <- created automatically by nmwi
    ├── sampleA/
    └── sampleB/
```

You don't have to create `results/`: nmwi creates the output folder if it does not exist, plus one subfolder per sample. The sample name is the file name without `.fastq` or `.fastq.gz`; for example, `SRR14705857_1.fastq.gz` becomes `SRR14705857_1`.

#### Step 4. Run the NMWI

Run these from the project folder (`my_project`). **Why `/data`?** Docker can't see your computer's folders unless you share them. The commands below share your project folder, and inside Docker it is called `/data`. You don't need to create a `/data` folder.


| On your computer                    | In the command                 |
| ------------------------------------- | -------------------------------- |
| `my_project/fastq/sampleA.fastq.gz` | `/data/fastq/sampleA.fastq.gz` |
| `my_project/results`                | `/data/results`                |

Change only the file name, and keep `/data/` at the start.

**macOS / Linux:**

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":/data ghcr.io/mabarrera12/nmwi:dev \
  nmwi -i /data/fastq/sampleA.fastq.gz -o /data/results
```

**Mac with Apple Silicon:** the same, with `--platform linux/amd64` right after `docker run --rm`:

```bash
docker run --rm --platform linux/amd64 -u $(id -u):$(id -g) -v "$PWD":/data ghcr.io/mabarrera12/nmwi:dev \
  nmwi -i /data/fastq/sampleA.fastq.gz -o /data/results
```

**Windows (PowerShell):**

```powershell
docker run --rm -v "${PWD}:/data" ghcr.io/mabarrera12/nmwi:dev nmwi -i /data/fastq/sampleA.fastq.gz -o /data/results
```

##### Docker settings

Everything before `nmwi` only tells Docker how to start the pipeline and is the same for every run. The settings after `nmwi` are explained in [NMWI command](#nmwi-command).

- `-v "$PWD":/data` shares the folder you are in (`$PWD`) with Docker, under the name `/data`. This is why you must run the command from `my_project`.
- `--rm` deletes the container after the run. Your results are kept, because they are written to your own folder.
- `-u $(id -u):$(id -g)` (**macOS / Linux**) makes you the owner of the result files, so you can edit or delete them. Not needed on Windows.
- `--platform linux/amd64` (**Apple Silicon Macs only**) runs the Intel/AMD version of the image.
- `ghcr.io/mabarrera12/nmwi:dev` is the NMWI image and its version tag (`dev`).

Show the help with:

```bash
docker run --rm ghcr.io/mabarrera12/nmwi:dev nmwi -h
```

(add `--platform linux/amd64` on Apple Silicon).

##### For several samples (macOS / Linux)

```bash
for f in fastq/*.fastq.gz; do
  docker run --rm -u $(id -u):$(id -g) -v "$PWD":/data ghcr.io/mabarrera12/nmwi:dev \
    nmwi -i "/data/$f" -o /data/results
done
```

`$f` takes each file name in turn (for example `fastq/sampleA.fastq.gz`), so `/data/$f` is its path inside the container. For paired-end data, loop over the forward files only: `fastq/*_1.fastq.gz`.  On Apple Silicon, add `--platform linux/amd64` right after `docker run --rm`.

#### Step 5. Read the results

At the end, nmwi prints the score and `Done. Results in: /data/results/<sample>`. That is the container's name for `my_project/results/<sample>` on your computer.

Each sample folder contains:


| File                                             | Content                                                                                                                                   |
| -------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| `<sample>_NMWI_score.tsv`                        | **The NMWI score**                                                                                                                        |
| `<sample>_NMWI_features.tsv`                     | Relative abundance of the 184 NMWI features                                                                                               |
| `<sample>_genus.tsv`, `<sample>_genus_clean.tsv` | Genus-level counts before and after taxonomy cleaning                                                                                     |
| `1_…` to `7_….qza`                             | QIIME 2 intermediate files (`4_…_stats_single.qza` holds the DADA2 read counts); open them at [view.qiime2.org](https://view.qiime2.org) |

### Option B: Without Docker

You need **QIIME 2 2024.10 (amplicon distribution)**; other versions will not work. If you don't have it, install it with conda from the [QIIME 2 website](https://library.rachis.org/install/qiime2), selecting version 2024.10. On Windows, use WSL2.

Then download the necessary scripts and classifier files:

```bash
mkdir -p NMWI_tool/pipeline; cd NMWI_tool
(
  set -e
  for f in qiime_to_NMWI.sh classify_blocks.py clean_genus_table.py NMWI_coefficients.csv blocks.sha256; do
    curl -fL --retry 3 \
      -o "pipeline/$f" \
      "https://raw.githubusercontent.com/mabarrera12/NMWI/main/pipeline/$f"
  done
)
```

```bash
mkdir -p silva_blocks

(
  set -e
  cd silva_blocks
  while read -r checksum filename; do
    curl -fL --retry 3 \
      -o "$filename" \
      "https://github.com/mabarrera12/NMWI/releases/download/v1.0/$filename"
  done < ../pipeline/blocks.sha256
)

(cd silva_blocks && shasum -a 256 -c ../pipeline/blocks.sha256)
```

Do not continue unless every file reports OK. These model downloads are approximately 4.6 GB and happen once, not for every sample.

From the `NMWI_tool` folder, activate QIIME 2 (use the name of your environment):

```Shell
conda activate qiime2-amplicon-2024.10 # or the name of your environment
```

Then run one sample: 

```bash
bash pipeline/qiime_to_NMWI.sh \
  -i path/to/sampleA.fastq.gz \
  -o results \
  -b silva_blocks
```

For several samples, put the files in a folder called `fastq` inside `NMWI_tool` and run:

```bash
for f in fastq/*.fastq.gz; do
  bash pipeline/qiime_to_NMWI.sh -i "$f" -o results -b silva_blocks
done
```

Here `-b silva_blocks` tells the script where the blocks are. The other settings are explained in [NMWI command](#nmwi-command).

The output files are explained in [Read the results](#step-5-read-the-results).

### Compare with example samples

To check that everything works, download the files from [`example/`](example/) and run them with the option you chose above. You should get these scores (rounded to four decimals):


| File                     | Group                        | Expected NMWI score |
| -------------------------- | ------------------------------ | --------------------- |
| `ERR10221163_1.fastq.gz` | Chronic rhinosinusitis (CRS) | -2.3458             |
| `SRR29054514_1.fastq.gz` | Cystic fibrosis (CF)         | -3.1731             |
| `SRR7234798_1.fastq.gz`  | Healthy                      | 2.1277              |

## Citation

Citation metadata are provided in [`CITATION.cff`](CITATION.cff). GitHub's **Cite this repository** option can also be used.

The preferred citation is the associated manuscript:

> Barrera-Suarez, M.A., et al. *A Nasal Microbiome Wellness Index for Health-Referenced Scoring Across Heterogeneous 16S rRNA Gene Amplicon Datasets* Manuscript under review.

The citation metadata will be updated with the final journal and DOI after publication.

---

## License

This repository is distributed under the **MIT License**. See [`LICENSE`](LICENSE) for details.

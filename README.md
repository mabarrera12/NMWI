# NMWI: Nasal Microbiome Wellness Index

![NMWI scoring pipeline](pipeline/NMWI_pipeline_workflow.png)

## Description

The **Nasal Microbiome Wellness Index (NMWI)** is a health-referenced score that summarizes how closely a nasal microbiome resembles those of healthy versus non-healthy individuals.

From **one 16S rRNA gene FASTQ file**, this command-line tool performs three major steps:

1. **Read processing:** denoising with DADA2 in QIIME 2 2024.10
2. **Taxonomy:** classification with a SILVA 138 naive Bayes classifier, removal of non-bacterial and unassigned reads, and collapse to genus level
3. **NMWI score:** relative abundance of the 184 NMWI features, scored with a LASSO-penalized logistic regression model trained on 1,654 nasal samples from 27 studies

**NMWI > 0** means a more healthy-like microbiome, and **NMWI < 0** a more non-healthy-like one. Zero is the decision boundary of the model, not a clinical cutoff. For research use only; not for diagnosis.

**To reproduce the manuscript analyses and figures,** see the [manuscript notebooks](Manuscript/README_manuscript.md).

If you use the NMWI, please cite:

> Barrera-Suarez, M.A., et al. *A Nasal Microbiome Wellness Index for Health-Referenced Scoring Across Heterogeneous 16S rRNA Gene Amplicon Datasets.* Manuscript under review.

## System requirements

There are two ways to run the NMWI. Both use the same pipeline.

| Option                                            | Best for                                    | You need                                                                                                  |
| --------------------------------------------------- | --------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| [**A. Docker**](#option-a-docker) (recommended)   | Your own computer (Windows, macOS or Linux) | Docker, 8 GB of RAM, about 20 GB of free disk space                                                       |
| [**B. Without Docker**](#option-b-without-docker) | Computers where you cannot install Docker   | QIIME 2 2024.10 (amplicon distribution), at least 4 GB of available memory, about 7 GB of free disk space |

Option A downloads about 11 GB the first time, and QIIME 2 is included. Option B downloads 4.6 GB, and you install QIIME 2 yourself.

## Installation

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

## Usage

**Input:** one FASTQ file per sample (`.fastq` or `.fastq.gz`): single-end reads, or the forward reads (`_1`) of paired-end data. Reverse reads (`_2`) are not used.

**Output:** the NMWI score of that sample.

### NMWI command

The pipeline settings are the same in both options. Only the start of the command and the file paths change:


| Option                | Command                                                                               |
| ----------------------- | --------------------------------------------------------------------------------------- |
| **A. Docker**         | `docker run … nmwi -i /data/fastq/sampleA.fastq.gz -o /data/results`                 |
| **B. Without Docker** | `bash pipeline/qiime_to_NMWI.sh -i fastq/sampleA.fastq.gz -o results -b silva_blocks` |

Each command reads one FASTQ file and writes that sample's NMWI score to the output folder. The `…` stands for the Docker settings, explained in [Docker settings](#docker-settings).

**Settings:**


| Setting     | Meaning                                                                                                                                                                                                                        |
| ------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `-i FILE`   | **Required.** The input FASTQ file (`.fastq` or `.fastq.gz`): single-end reads or the forward (`_1`) reads.                                                                                                                    |
| `-o FOLDER` | Output folder. It is created if it does not exist, including any folders inside it (for example `-o results/batch1`). Each sample gets its own subfolder, `FOLDER/<sample>/`. Default: the current folder (`/data` in Docker). |
| `-b FOLDER` | Folder with the SILVA classifier blocks. Only needed [without Docker](#run-without-docker); the Docker image already includes them.                                                                                          |
| `-h`        | Show the help and exit.                                                                                                                                                                                                        |
| `-v`        | Show the pipeline version and exit.                                                                                                                                                                                            |

### Run with Docker

#### Step 1. Organize your files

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

#### Step 2. Run the NMWI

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

#### Several samples (macOS / Linux)

```bash
for f in fastq/*.fastq.gz; do
  docker run --rm -u $(id -u):$(id -g) -v "$PWD":/data ghcr.io/mabarrera12/nmwi:dev \
    nmwi -i "/data/$f" -o /data/results
done
```

`$f` takes each file name in turn (for example `fastq/sampleA.fastq.gz`), so `/data/$f` is its path inside the container. For paired-end data, loop over the forward files only: `fastq/*_1.fastq.gz`.  On Apple Silicon, add `--platform linux/amd64` right after `docker run --rm`.

#### Docker settings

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

### Run without Docker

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

### Output files

At the end, the pipeline prints the score and the results folder. With Docker, `/data/results/<sample>` is `my_project/results/<sample>` on your computer.

Each sample folder contains:


| File                                             | Content                                                                                                                                   |
| -------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| `<sample>_NMWI_score.tsv`                        | **The NMWI score**                                                                                                                        |
| `<sample>_NMWI_features.tsv`                     | Relative abundance of the 184 NMWI features                                                                                               |
| `<sample>_genus.tsv`, `<sample>_genus_clean.tsv` | Genus-level counts before and after taxonomy cleaning                                                                                     |
| `1_…` to `7_….qza`                             | QIIME 2 intermediate files (`4_…_stats_single.qza` holds the DADA2 read counts); open them at [view.qiime2.org](https://view.qiime2.org) |

**Notes:**

- The pipeline does not overwrite results. To rerun a sample, choose another `-o` folder or delete the old one.
- Samples are processed one at a time here, while in the manuscript DADA2 was run per BioProject. Scores can therefore differ slightly from those in `Manuscript/Data/Output/NMWI_sample_scores.csv`.

### Example samples

To check that everything works, download the files from [`example/`](example/) and run them with the option you chose above. You should get these scores (rounded to four decimals):


| File                     | Group                        | Expected NMWI score |
| -------------------------- | ------------------------------ | --------------------- |
| `ERR10221163_1.fastq.gz` | Chronic rhinosinusitis (CRS) | -2.3458             |
| `SRR29054514_1.fastq.gz` | Cystic fibrosis (CF)         | -3.1731             |
| `SRR7234798_1.fastq.gz`  | Healthy                      | 2.1277              |

## License

This repository is distributed under the **MIT License**. See [`LICENSE`](LICENSE) for details.

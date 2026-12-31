#!/bin/bash
# =============================================================================
# nmwi.sh - Computes the NMWI score from one 16S FASTQ file, using QIIME 2.
# =============================================================================
set -euo pipefail

VERSION="0.1.0"
QIIME_VERSION="2024.10"
MIN_RAM_GB=4
MIN_TMP_GB=2

# -----------------------------------------------------------------------------
# PART 1. Helper functions
# -----------------------------------------------------------------------------
usage() {
  cat <<HELP
Usage: nmwi.sh -i FASTQ [-o OUTPUT_DIR] [-b BLOCKS_DIR]

  -i  input reads, single-end or forward (.fastq or .fastq.gz)  [required]
  -o  output folder                         [default: current folder]
  -b  SILVA classifier blocks (folder)      [default: silva_blocks next to this script;
                                             downloaded on the first run (4.6 GB)]
  -h  show this help
  -v  show the version
HELP
}

die()  { echo "ERROR: $*" >&2; exit 1; }
warn() { echo "WARNING: $*" >&2; }
abs_path() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }

# -----------------------------------------------------------------------------
# PART 2. Find the files that come with the script
# -----------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NMWI_COEF="$SCRIPT_DIR/NMWI_coefficients.csv"
DEFAULT_BLOCKS="$SCRIPT_DIR/silva_blocks"
BLOCKS="$DEFAULT_BLOCKS"
DOWNLOAD="$SCRIPT_DIR/download_blocks.sh"
CLASSIFY="$SCRIPT_DIR/classify_blocks.py"
CLEAN="$SCRIPT_DIR/clean_genus_table.py"

# -----------------------------------------------------------------------------
# PART 3. Read the flags
# -----------------------------------------------------------------------------
FASTQ=""
OUT_DIR="."

while getopts ":i:o:b:hv" opt; do
  case "$opt" in
    i) FASTQ="$OPTARG" ;;
    o) OUT_DIR="$OPTARG" ;;
    b) BLOCKS="$OPTARG" ;;
    h) usage; exit 0 ;;
    v) echo "nmwi $VERSION"; exit 0 ;;
    :) die "-$OPTARG needs a value (see -h)" ;;
    *) die "unknown option -$OPTARG (see -h)" ;;
  esac
done
shift $((OPTIND - 1))

[ $# -eq 0 ]     || die "unexpected argument: $1 (see -h)"
[ -n "$FASTQ" ]  || { usage >&2; die "-i is required"; }

# -----------------------------------------------------------------------------
# PART 4. Checks before starting
# -----------------------------------------------------------------------------
# Files
[ -f "$FASTQ" ]      || die "FASTQ not found: $FASTQ"
[ -f "$CLASSIFY" ]   || die "classify_blocks.py not found: $CLASSIFY"
[ -f "$NMWI_COEF" ]  || die "coefficients not found: $NMWI_COEF"
[ -f "$CLEAN" ]      || die "clean_genus_table.py not found: $CLEAN"

case "$FASTQ" in
  *.fastq)    READER="cat" ;;
  *.fastq.gz) READER="gzip -cd" ;;
  *)          die "input must end in .fastq or .fastq.gz: $FASTQ" ;;
esac

# The first record must look like FASTQ: @name / sequence / + / quality
{ read -r name; read -r seq; read -r plus; read -r qual; } < <($READER "$FASTQ" 2>/dev/null) || true
if [[ "$name" != @* || "$plus" != +* || -z "$seq" || ${#seq} -ne ${#qual} ]]; then
  die "not a valid FASTQ file: $FASTQ"
fi

# Programs
command -v qiime >/dev/null || die "qiime not found. Activate QIIME 2 $QIIME_VERSION first."
command -v biom  >/dev/null || die "biom not found. It is part of the QIIME 2 environment."
command -v python >/dev/null || die "python not found. It is part of the QIIME 2 environment."

# Memory (warning only)
RAM_GB=""
if [ -n "${SLURM_MEM_PER_NODE:-}" ]; then
  RAM_GB=$((SLURM_MEM_PER_NODE / 1024))
elif [ -r /proc/meminfo ]; then
  RAM_GB=$(awk '/^MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)
fi
if [ -n "$RAM_GB" ] && [ "$RAM_GB" -lt "$MIN_RAM_GB" ]; then
  warn "${RAM_GB} GB of RAM available; ${MIN_RAM_GB} GB recommended. Taxonomy may be killed."
fi

# Temporary disk space (warning only)
TMP_PATH="${TMPDIR:-/tmp}"
[ -d "$TMP_PATH" ] || die "temporary folder does not exist: $TMP_PATH"
TMP_GB=$(df -Pk "$TMP_PATH" | awk 'NR==2 {print int($4 / 1048576)}')
if [ "$TMP_GB" -lt "$MIN_TMP_GB" ]; then
  warn "${TMP_GB} GB free in $TMP_PATH; ${MIN_TMP_GB} GB recommended. Set TMPDIR to a larger disk."
fi

# Writable settings and cache folders. Inside a read-only container
# (Apptainer) QIIME 2 cannot write to its default folders, so use the
# usual ones in $HOME or, if those are not writable, folders in TMP_PATH.
writable() { mkdir -p "$1" 2>/dev/null && [ -w "$1" ]; }
first_writable() {
  local d
  for d in "$@"; do writable "$d" && { echo "$d"; return 0; }; done
  echo "ERROR: none of these folders is writable: $*" >&2; return 1
}
CONF_DIR=$(first_writable "${XDG_CONFIG_HOME:-$HOME/.config}" "$HOME/.config" "$TMP_PATH/nmwi-$(id -u)/config")
CACHE_DIR=$(first_writable "${XDG_CACHE_HOME:-$HOME/.cache}" "$HOME/.cache" "$TMP_PATH/nmwi-$(id -u)/cache")
export XDG_CONFIG_HOME="$CONF_DIR" XDG_CACHE_HOME="$CACHE_DIR"

# QIIME 2 needs a qiime2_config.toml. If none exists and it cannot create its
# default one, write QIIME 2's own default file to the settings folder.
Q2_CONF="$XDG_CONFIG_HOME/qiime2/qiime2_config.toml"
if [ -z "${QIIME2_CONFIG:-}" ] && [ -n "${CONDA_PREFIX:-}" ] && [ ! -f "$Q2_CONF" ] \
   && [ ! -f "$CONDA_PREFIX/etc/qiime2_config.toml" ] && [ ! -w "$CONDA_PREFIX/etc" ]; then
  mkdir -p "$(dirname "$Q2_CONF")"
  python -c 'import sys, tomlkit; from qiime2.sdk.parallel_config import VENDORED_CONFIG
with open(sys.argv[1], "w") as fh: tomlkit.dump(VENDORED_CONFIG, fh)' "$Q2_CONF"
fi

# QIIME 2 version
FOUND_VERSION=$(qiime --version)
[[ "$FOUND_VERSION" == *"version $QIIME_VERSION."* ]] \
  || die "QIIME 2 $QIIME_VERSION is required, found: $FOUND_VERSION"

# -----------------------------------------------------------------------------
# PART 5. Sample name and output folder
# -----------------------------------------------------------------------------
FASTQ=$(abs_path "$FASTQ")
SAMPLE=$(basename "$FASTQ" .gz)
SAMPLE=$(basename "$SAMPLE" .fastq)

[[ "$SAMPLE" != *_2 ]] || warn "$SAMPLE looks like a reverse read (_2); forward reads are expected."

SAMPLE_DIR="$OUT_DIR/$SAMPLE"
SCORE_FILE="$SAMPLE_DIR/${SAMPLE}_NMWI_score.tsv"
[ ! -e "$SCORE_FILE" ] || die "results already exist: $SCORE_FILE (choose another -o)"

# Classifier blocks. Every file in the list must be there. If some are missing
# from the default folder, download them (only the first time). A folder given
# with -b is never changed.
blocks_ok() {
  local sums file
  [ -f "$BLOCKS/blocks.json" ] || return 1
  sums="$SCRIPT_DIR/blocks.sha256"
  [ -f "$sums" ] || sums="$BLOCKS/blocks.sha256"   # its place in the Docker image
  [ -f "$sums" ] || return 0
  while read -r _ file; do
    [ -z "$file" ] || [ -f "$BLOCKS/$file" ] || return 1
  done < "$sums"
}
if ! blocks_ok; then
  [ "$BLOCKS" = "$DEFAULT_BLOCKS" ] \
    || die "classifier blocks missing or incomplete: $BLOCKS (download them there with: nmwi-download-db -o \"$BLOCKS\")"
  [ -f "$DOWNLOAD" ] \
    || die "classifier blocks missing or incomplete: $BLOCKS (download them, or use -b)"
  echo "SILVA classifier not found. Downloading it (4.6 GB, only the first time)..."
  bash "$DOWNLOAD" || die "the classifier could not be downloaded. Run the same command again to resume."
  blocks_ok || die "classifier blocks still incomplete: $BLOCKS"
fi

mkdir -p "$SAMPLE_DIR"

# Intermediate files go to a temporary folder, deleted at the end (also if a
# step fails). Only the score and the features are saved in SAMPLE_DIR.
WORK=$(mktemp -d "$TMP_PATH/nmwi.XXXXXX")
trap 'rm -rf "$WORK"; rmdir "$SAMPLE_DIR" 2>/dev/null || true' EXIT

# If any step fails, say which one
STEP="setup"
trap 'echo "ERROR: failed at step: $STEP" >&2' ERR
step() { STEP="$1"; echo "$1..."; }

# -----------------------------------------------------------------------------
# PART 6. QIIME 2 pipeline (same commands and settings as before)
# -----------------------------------------------------------------------------
step "Importing"
printf "sample-id\tabsolute-filepath\n%s\t%s\n" "$SAMPLE" "$FASTQ" > "$WORK/manifest.tsv"
qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path "$WORK/manifest.tsv" \
  --output-path "$WORK/1_${SAMPLE}_sequence_single.qza" \
  --input-format SingleEndFastqManifestPhred33V2

step "Denoising"
qiime dada2 denoise-single \
  --i-demultiplexed-seqs "$WORK/1_${SAMPLE}_sequence_single.qza" \
  --p-trunc-len 0 \
  --p-trim-left 15 \
  --p-trunc-q 20 \
  --o-table "$WORK/2_${SAMPLE}_table_single.qza" \
  --o-representative-sequences "$WORK/3_${SAMPLE}_rep-seqs_single.qza" \
  --o-denoising-stats "$WORK/4_${SAMPLE}_stats_single.qza"

step "Assigning taxonomy"
# Low-memory classifier: same model and same QIIME 2 code as
# classify-sklearn, but loads the model one block at a time.
rm -f "$WORK/5_${SAMPLE}_taxonomy_single.qza"
python "$CLASSIFY" \
  --blocks "$BLOCKS" \
  --reads "$WORK/3_${SAMPLE}_rep-seqs_single.qza" \
  --out "$WORK/5_${SAMPLE}_taxonomy_single.qza"

step "Filtering taxa"
qiime taxa filter-table \
  --i-table "$WORK/2_${SAMPLE}_table_single.qza" \
  --i-taxonomy "$WORK/5_${SAMPLE}_taxonomy_single.qza" \
  --p-mode contains \
  --p-include 'p__' \
  --p-exclude 'p__;,Chloroplast,Mitochondria,d__Eukaryota,d__Archaea' \
  --o-filtered-table "$WORK/6_${SAMPLE}_filtered_table_single.qza"

step "Collapsing to genus"
qiime taxa collapse \
  --i-table "$WORK/6_${SAMPLE}_filtered_table_single.qza" \
  --i-taxonomy "$WORK/5_${SAMPLE}_taxonomy_single.qza" \
  --p-level 6 \
  --o-collapsed-table "$WORK/7_${SAMPLE}_collapse_genus.qza"

step "Exporting"
qiime tools export \
  --input-path "$WORK/7_${SAMPLE}_collapse_genus.qza" \
  --output-path "$WORK/export"
biom convert --to-tsv \
  -i "$WORK/export/feature-table.biom" \
  -o "$WORK/${SAMPLE}_genus.tsv"

step "Cleaning taxonomy"
# Same taxonomy cleaning and contaminant removal as the NMWI training code
python "$CLEAN" "$WORK/${SAMPLE}_genus.tsv" "$WORK/${SAMPLE}_genus_clean.tsv"

# -----------------------------------------------------------------------------
# PART 7. NMWI features and score (same formulas as the NMWI training code)
# -----------------------------------------------------------------------------
step "Extracting NMWI features"
awk -F'[,\t]' -v s="$SAMPLE" '
  NR==FNR { if ($1!="Feature" && $1!="Intercept") { n++; f[n]=$1; nmwi[$1]=1 }; next }
  ($1 in nmwi) { c[$1]=$2; total+=$2 }
  END {
    if (total == 0) { print "ERROR: no genera match the NMWI features" > "/dev/stderr"; exit 1 }
    print "Feature\t" s
    for (i=1; i<=n; i++) printf "%s\t%.17g\n", f[i], c[f[i]]/total
  }
' "$NMWI_COEF" "$WORK/${SAMPLE}_genus_clean.tsv" > "$WORK/${SAMPLE}_NMWI_features.tsv"

step "Computing NMWI score"
awk -F'[,\t]' -v s="$SAMPLE" '
  NR==FNR { coef[$1]=$2; next }
  FNR>1   { score += coef[$1] * $2 }
  END     { print "sample\tNMWI_score"; printf "%s\t%.17g\n", s, score + coef["Intercept"] }
' "$NMWI_COEF" "$WORK/${SAMPLE}_NMWI_features.tsv" > "$WORK/${SAMPLE}_NMWI_score.tsv"

step "Saving results"
# The score is saved last, so a score file always means a complete run
mv "$WORK/${SAMPLE}_NMWI_features.tsv" "$SAMPLE_DIR/"
mv "$WORK/${SAMPLE}_NMWI_score.tsv" "$SCORE_FILE"

cat "$SCORE_FILE"
echo "Done. Results in: $SAMPLE_DIR"
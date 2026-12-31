#!/bin/bash
# =============================================================================
# download_blocks.sh - Downloads and checks the SILVA classifier blocks.
# Installed by the conda package as "nmwi-download-db".
# Safe to run again: finished files are skipped, partial ones are resumed.
# =============================================================================
set -euo pipefail

RELEASE="${NMWI_RELEASE:-v1.0}"
BASE_URL="${NMWI_BLOCKS_URL:-https://github.com/mabarrera12/NMWI/releases/download/$RELEASE}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUMS="$SCRIPT_DIR/blocks.sha256"
DEFAULT_DIR="$SCRIPT_DIR/silva_blocks"
OUT="$DEFAULT_DIR"

usage() {
  cat <<HELP
Usage: nmwi-download-db [-o FOLDER]

Downloads the SILVA classifier blocks (4.6 GB) and checks every file.

  -o  where to save the blocks  [default: $DEFAULT_DIR]
      If you change it, run nmwi with -b FOLDER.
  -h  show this help
HELP
}
die() { echo "ERROR: $*" >&2; exit 1; }

while getopts ":o:h" opt; do
  case "$opt" in
    o) OUT="$OPTARG" ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value (see -h)" ;;
    *) die "unknown option -$OPTARG (see -h)" ;;
  esac
done
shift $((OPTIND - 1))
[ $# -eq 0 ] || die "unexpected argument: $1 (see -h)"

[ -f "$SUMS" ] || die "checksum list not found: $SUMS"
command -v curl >/dev/null || die "curl not found"
if command -v sha256sum >/dev/null; then
  sha256() { sha256sum < "$1" | awk '{print $1}'; }
elif command -v shasum >/dev/null; then
  sha256() { shasum -a 256 < "$1" | awk '{print $1}'; }
else
  die "sha256sum or shasum not found"
fi

# Behind some institutional networks, conda's curl does not trust the network's
# certificate but the system's curl does. Use the first one that can connect.
# Certificates are always verified.
CURL=curl
if ! curl -fsSL -m 30 -o /dev/null "$BASE_URL/blocks.json" 2>/dev/null \
   && [ -x /usr/bin/curl ] \
   && /usr/bin/curl -fsSL -m 30 -o /dev/null "$BASE_URL/blocks.json" 2>/dev/null; then
  CURL=/usr/bin/curl
fi

mkdir -p "$OUT" && [ -w "$OUT" ] || die "cannot write to $OUT (choose another folder with -o)"
OUT="$(cd "$OUT" && pwd)"

# Only one download at a time in the same folder
LOCK="$OUT/.downloading"
mkdir "$LOCK" 2>/dev/null \
  || die "another download is using $OUT. Wait for it to finish. If none is running, delete $LOCK"
trap 'rmdir "$LOCK" 2>/dev/null || true' EXIT

TOTAL=$(awk 'NF {n++} END {print n}' "$SUMS")
N=0
while read -r want file; do
  [ -n "$file" ] || continue
  N=$((N + 1))
  if [ -f "$OUT/$file" ] && [ "$(sha256 "$OUT/$file")" = "$want" ]; then
    echo "[$N/$TOTAL] $file already downloaded"
    continue
  fi
  echo "[$N/$TOTAL] $file"
  part="$OUT/$file.part"
  # A complete .part file can be left behind if the last run was interrupted
  if [ ! -f "$part" ] || [ "$(sha256 "$part")" != "$want" ]; then
    "$CURL" -fL --retry 5 -C - --progress-bar -o "$part" "$BASE_URL/$file" </dev/null \
      || die "download failed: $file. Run the same command again to resume."
  fi
  if [ "$(sha256 "$part")" != "$want" ]; then
    rm -f "$part"
    die "checksum does not match: $file. Run the same command again."
  fi
  mv "$part" "$OUT/$file"
done < "$SUMS"

echo "Done. All $TOTAL files are correct: $OUT"
[ "$OUT" = "$DEFAULT_DIR" ] || echo "Run nmwi with: -b \"$OUT\""

#!/bin/bash
# Copies the files into the package. conda replaces $PREFIX with the folder of
# the environment where the user installs it.
set -euo pipefail

SHARE="$PREFIX/share/nmwi"
mkdir -p "$SHARE/silva_blocks" "$SHARE/example" "$PREFIX/bin"

# 1. Scripts and model
for f in qiime_to_NMWI.sh classify_blocks.py clean_genus_table.py \
         NMWI_coefficients.csv blocks.sha256; do
  install -m 644 "pipeline/$f" "$SHARE/$f"
done

# 2. Classifier blocks: exactly the files listed in blocks.sha256
while read -r _ f; do
  install -m 644 "silva_blocks/$f" "$SHARE/silva_blocks/$f"
done < pipeline/blocks.sha256

# 3. Example samples
install -m 644 example/*.fastq.gz "$SHARE/example/"

# 4. The "nmwi" command: starts the script from the folder above
cat > "$PREFIX/bin/nmwi" <<'WRAPPER'
#!/bin/bash
exec bash "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/share/nmwi/qiime_to_NMWI.sh" "$@"
WRAPPER
chmod 755 "$PREFIX/bin/nmwi"

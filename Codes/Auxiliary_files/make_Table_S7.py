# -----------------------------------------------------------------------------
# make_Table_S7.py
# Function:
#   - Build Table S7 (intercept and all 184 NMWI coefficients) directly from
#     the canonical model export, so the table and the code can never disagree.
#
# Usage (from any directory):
#     python Codes/Auxiliary_files/make_Table_S7.py
#
# Input:  Data/Output/NMWI_coefficients_v1.0.csv   (canonical model)
# Output: Data/Output/Table_S7.csv
#
# Columns:
#   feature_id   exact feature string used by the code; join on this column
#   taxonomy     the same taxon with empty ranks written with their rank
#                prefix (e.g. f__;g__ instead of __;__), for reading only
#   coefficient  full-precision coefficient; the intercept is the last row
#
# Row order: positive coefficients (largest first), zero coefficients
# (alphabetical by taxonomy), negative coefficients (closest to zero first),
# then the intercept.
# -----------------------------------------------------------------------------

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MODEL = ROOT / "Data" / "Output" / "NMWI_coefficients_v1.0.csv"
OUT = ROOT / "Data" / "Output" / "Table_S7.csv"

RANKS = ["d", "p", "c", "o", "f", "g"]
INTERCEPT = "Intercept"


def readable(feature_id):
    """Write each empty rank ("__") with its rank prefix ("f__", "g__", ...)."""
    parts = feature_id.split(";")
    if len(parts) != len(RANKS):
        raise ValueError(f"expected {len(RANKS)} ranks, got {len(parts)}: {feature_id}")
    return ";".join(f"{r}__" if p == "__" else p for r, p in zip(RANKS, parts))


model = pd.read_csv(MODEL, float_precision="round_trip")  # exact, no last-digit drift
model.columns = ["feature_id", "coefficient"]

is_icpt = model["feature_id"] == INTERCEPT
if is_icpt.sum() != 1:
    raise ValueError(f"expected exactly one {INTERCEPT} row in {MODEL}")
taxa = model[~is_icpt].copy()
icpt = model[is_icpt].copy()

if taxa["feature_id"].duplicated().any():
    raise ValueError("duplicate feature IDs in the model export")
taxa["taxonomy"] = taxa["feature_id"].map(readable)
if taxa["taxonomy"].duplicated().any():
    raise ValueError("two feature IDs map to the same readable taxonomy")
icpt["taxonomy"] = INTERCEPT

pos = taxa[taxa["coefficient"] > 0].sort_values("coefficient", ascending=False)
zero = taxa[taxa["coefficient"] == 0].sort_values("taxonomy")
neg = taxa[taxa["coefficient"] < 0].sort_values("coefficient", ascending=False)

table = pd.concat([pos, zero, neg, icpt])[["feature_id", "taxonomy", "coefficient"]]

# The table must reproduce the model exactly.
check = table.set_index("feature_id")["coefficient"]
assert check.equals(model.set_index("feature_id")["coefficient"].loc[check.index])
assert len(table) == len(model)

table.to_csv(OUT, index=False)  # shortest exact (round-trip) float form
print(
    f"Wrote {OUT.relative_to(ROOT)}: {len(taxa)} taxa "
    f"({len(pos)} positive, {len(zero)} zero, {len(neg)} negative) + intercept"
)

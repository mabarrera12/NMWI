#!/usr/bin/env python
"""
clean_genus_table.py

Cleans the taxonomy names of a genus table exactly as the original NMWI
training code did (Codes/Auxiliary_files/Generate_data_index.py in
https://github.com/mabarrera12/NMWI):

  1. simplify_taxonomy: uninformative labels ("uncultured", "Unknown_Family",
     a genus ending in -ceae/-ales, ...) become "__";
  2. rows that end up with the same name are added together;
  3. four contaminant genera are removed.

  python clean_genus_table.py SAMPLE_genus.tsv SAMPLE_genus_clean.tsv
"""
import sys

# -----------------------------------------------------------------------------
# Copied unchanged from Generate_data_index.py (NMWI repository)
# -----------------------------------------------------------------------------
BAD_LABELS = {"__", "uncultured", "Unknown_Family"}

def has_bad_token(x):
    x = x.strip()
    return (
        x == ""
        or x == "__"
        or any(b.lower() in x.lower() for b in BAD_LABELS if b != "__")
    )

def simplify_taxonomy(tax):
    parts = [p.strip() for p in str(tax).split(";")]
    rank_vals = {}
    for p in parts:
        if "__" in p:
            rank, val = p.split("__", 1)
            rank_vals[rank] = val.strip()

    # Clean mislabeling.
    g_val = rank_vals.get("g", "")
    genus_bad = (has_bad_token(g_val) or g_val.endswith("ceae") or g_val.endswith("ales"))
    genus_known = not genus_bad

    # pass 2: clean
    cleaned = []
    for p in parts:
        if "__" in p:
            rank, val = p.split("__", 1)
            v = val.strip()

            is_bad = (has_bad_token(v)
                or (rank == "g" and (v.endswith("ceae") or v.endswith("ales")))
                or (rank == "f" and v.endswith("ales") and not genus_known)
            )
            cleaned.append("__" if is_bad else p)
        else:
            cleaned.append("__" if has_bad_token(p) else p)

    return ";".join(cleaned)

# Manual filter of contaminants; identified in environmental control samples across several studies.
OTU_IDS_TO_EXCLUDE = {
    "d__Bacteria;p__Acidobacteriota;c__Acidobacteriae;o__Subgroup_2;f__Subgroup_2;g__Subgroup_2",
    "d__Bacteria;p__Firmicutes;c__Bacilli;o__Mycoplasmatales;f__Mycoplasmataceae;g__Ureaplasma",
    "d__Bacteria;p__Fusobacteriota;c__Fusobacteriia;o__Fusobacteriales;f__Fusobacteriaceae;g__Cetobacterium",
    "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;f__Weeksellaceae;g__Cloacibacterium"
}
# -----------------------------------------------------------------------------


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: python clean_genus_table.py IN_genus.tsv OUT_genus_clean.tsv")
    infile, outfile = sys.argv[1], sys.argv[2]

    header = None
    counts = {}                      # cleaned name -> count (insertion order kept)
    with open(infile) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#OTU ID"):
                header = line
                continue
            if line.startswith("#"):
                continue
            name, value = line.split("\t")[:2]
            name = simplify_taxonomy(name)
            counts[name] = counts.get(name, 0.0) + float(value)

    if header is None:
        sys.exit(f"ERROR: no '#OTU ID' header in {infile}")

    with open(outfile, "w") as out:
        out.write("# Cleaned with simplify_taxonomy (NMWI)\n")
        out.write(header + "\n")
        for name, value in counts.items():
            if name in OTU_IDS_TO_EXCLUDE:
                continue
            out.write(f"{name}\t{value}\n")


if __name__ == "__main__":
    main()
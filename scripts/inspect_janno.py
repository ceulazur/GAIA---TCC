"""STEP 3: look at the downloaded .janno files before anything else.
Usage:  python scripts/inspect_janno.py data/raw/*.janno
"""
import _bootstrap  # noqa: F401
import glob
import sys

from gaia.gold import read_janno_files
from gaia.schema import load_schema
from gaia.textutil import clean, is_blank


def main(args):
    paths = []
    for a in args:                      # the Windows terminal does not expand "*"; done here
        paths += sorted(glob.glob(a)) if "*" in a else [a]
    if not paths:
        print("Give the .janno files, e.g. python scripts/inspect_janno.py data/raw/*.janno")
        return
    raw = read_janno_files(paths)
    schema = load_schema("config/fields.yaml")
    print(f"\n{len(raw)} rows, {len(raw.columns)} columns, {len(paths)} file(s)\n")
    print("COLUMNS FOUND:\n  " + ", ".join(raw.columns) + "\n")
    print("FIELDS OF config/fields.yaml:")
    for f in schema.fields:
        if f.name not in raw.columns:
            print(f"  [MISSING] {f.name}  <- check the column name and adjust fields.yaml")
            continue
        filled = sum(1 for v in raw[f.name] if not is_blank(v))
        print(f"  {f.name:<20} filled in {filled}/{len(raw)} ({100 * filled / len(raw):.0f}%)")
    for f in schema.fields:
        if f.name in raw.columns and f.kind in ("enum", "country", "ontology"):
            top = raw[f.name].map(clean).value_counts().head(15)
            print(f"\nMost common values of {f.name}:")
            for v, n in top.items():
                print(f"  {n:>6}  {v!r}")
    for name in ("Date_BC_AD_Median", "Latitude", "Longitude"):
        if name in raw.columns:
            print(f"\nExamples of {name}: {list(raw[name].head(8))}")


if __name__ == "__main__":
    main(sys.argv[1:])

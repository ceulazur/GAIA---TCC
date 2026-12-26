
from pathlib import Path

import pandas as pd


PATH = Path("data/raw/aadr/AADR_v66_p1_1240K.janno")

df = pd.read_csv(
    PATH,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

print("\n=== OVERVIEW ===")
print(f"Records: {len(df)}")
print(f"Columns: {len(df.columns)}")

print("\n=== COLUMNS ===")

for column in df.columns:

    values = df[column].str.strip()

    empty = values.eq("")
    filled = ~empty

    print(f"\nField: {column}")
    print(f"  Empty: {empty.sum()}")
    print(f"  Filled: {filled.sum()}")
    print(f"  Distinct values: {values[filled].nunique()}")

    print("  Most frequent values:")

    for value, count in values[filled].value_counts().head(5).items():
        print(f"    {count}: {str(value)[:150]}")

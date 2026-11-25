
from pathlib import Path

import pandas as pd


PATH = Path("data/raw/aadr/AADR_v66_p1_1240K.janno")

df = pd.read_csv(
    PATH,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

print("\n=== INFORMACOES GERAIS ===")
print(f"Registros: {len(df)}")
print(f"Colunas: {len(df.columns)}")

print("\n=== PERFIL DAS COLUNAS ===")

for column in df.columns:

    values = df[column].str.strip()

    empty = values.eq("")
    filled = ~empty

    print(f"\nCampo: {column}")
    print(f"  Vazios: {empty.sum()}")
    print(f"  Preenchidos: {filled.sum()}")
    print(f"  Valores distintos: {values[filled].nunique()}")

    print("  Valores mais frequentes:")

    for value, count in values[filled].value_counts().head(5).items():
        print(f"    {count}: {str(value)[:150]}")

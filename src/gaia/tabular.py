"""Leitura/escrita de tabelas (TSV/CSV) sempre como TEXTO, sem converter 'NA' em vazio."""
from pathlib import Path

import pandas as pd


def read_table(path) -> pd.DataFrame:
    sep = "," if str(path).lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8")


def write_table(df: pd.DataFrame, path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    sep = "," if str(path).lower().endswith(".csv") else "\t"
    df.to_csv(path, sep=sep, index=False, encoding="utf-8")

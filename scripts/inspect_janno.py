"""PASSO 3: olhar os .janno baixados antes de qualquer coisa.
Uso:  python scripts/inspect_janno.py data/raw/*.janno
"""
import _bootstrap  # noqa: F401
import glob
import sys

from gaia.gold import read_janno_files
from gaia.schema import load_schema
from gaia.textutil import clean, is_blank


def main(args):
    paths = []
    for a in args:                      # no Windows o terminal não expande "*"; fazemos aqui
        paths += sorted(glob.glob(a)) if "*" in a else [a]
    if not paths:
        print("Informe os arquivos .janno. Ex.: python scripts/inspect_janno.py data/raw/*.janno")
        return
    raw = read_janno_files(paths)
    schema = load_schema("config/fields.yaml")
    print(f"\n{len(raw)} linhas, {len(raw.columns)} colunas, {len(paths)} arquivo(s)\n")
    print("COLUNAS ENCONTRADAS:\n  " + ", ".join(raw.columns) + "\n")
    print("CAMPOS DO config/fields.yaml:")
    for f in schema.fields:
        if f.name not in raw.columns:
            print(f"  [FALTA] {f.name}  <- confira o nome da coluna e ajuste o fields.yaml")
            continue
        filled = sum(1 for v in raw[f.name] if not is_blank(v))
        print(f"  {f.name:<20} preenchido em {filled}/{len(raw)} ({100 * filled / len(raw):.0f}%)")
    for f in schema.fields:
        if f.name in raw.columns and f.kind in ("enum", "country", "ontology"):
            top = raw[f.name].map(clean).value_counts().head(15)
            print(f"\nValores mais comuns de {f.name}:")
            for v, n in top.items():
                print(f"  {n:>6}  {v!r}")
    for name in ("Date_BC_AD_Median", "Latitude", "Longitude"):
        if name in raw.columns:
            print(f"\nExemplos de {name}: {list(raw[name].head(8))}")


if __name__ == "__main__":
    main(sys.argv[1:])

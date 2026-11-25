"""PASSO 5: gera a entrada limpa (D1) e as três versões suja ("Lama") com erros conhecidos.
Uso:  python scripts/make_lama.py --gold data/processed/gold.tsv --out-dir data/processed
"""
import _bootstrap  # noqa: F401
import argparse

from gaia.perturb import perturb_dataset
from gaia.schema import load_schema
from gaia.tabular import read_table, write_table

LEVELS = {"leve": 0.10, "medio": 0.30, "grave": 0.60}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gold", default="data/processed/gold.tsv")
    ap.add_argument("--config", default="config/fields.yaml")
    ap.add_argument("--out-dir", default="data/processed")
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    schema = load_schema(a.config)
    gold = read_table(a.gold)
    write_table(gold[[schema.id_column] + schema.names()], f"{a.out_dir}/clean.tsv")
    print(f"clean.tsv: {len(gold)} registros (entrada já correta: mede se o sistema NÃO estraga dados bons)")
    for name, sev in LEVELS.items():
        dirty, log = perturb_dataset(gold, schema, sev, a.seed)
        write_table(dirty, f"{a.out_dir}/lama_{name}.tsv")
        write_table(log, f"{a.out_dir}/lama_{name}_erros.tsv")
        print(f"lama_{name}.tsv: severidade {sev:.0%}, {len(log)} erros injetados -> {log.error_type.value_counts().to_dict()}")


if __name__ == "__main__":
    main()

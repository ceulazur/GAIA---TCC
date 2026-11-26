"""PASSO 4: monta o gabarito (D1) a partir dos .janno.

1ª vez (sem tabela de tecidos): gera data/processed/tissue_template.csv e para.
   -> Preencha a coluna uberon_id (e uberon_label) à mão e salve como data/processed/tissue_map.csv
2ª vez: gera data/processed/gold.tsv
"""
import _bootstrap  # noqa: F401
import argparse
import glob
import json
from pathlib import Path

import pandas as pd

from gaia.gold import build_gold, read_janno_files, tissue_template
from gaia.ontology import load_obo
from gaia.schema import load_schema
from gaia.tabular import read_table, write_table


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="data/raw/*.janno")
    ap.add_argument("--config", default="config/fields.yaml")
    ap.add_argument("--tissue-map", default="data/processed/tissue_map.csv")
    ap.add_argument("--obo", default="", help="arquivo OBO da Uberon, para conferir os IDs do tissue_map")
    ap.add_argument("--out", default="data/processed/gold.tsv")
    ap.add_argument("--n", type=int, default=400)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    schema = load_schema(a.config)
    paths = sorted(glob.glob(a.raw))
    if not paths:
        raise SystemExit(f"Nenhum arquivo encontrado em {a.raw}")
    raw = read_janno_files(paths)
        # Adaptação dos atributos do AADR ao esquema experimental.
    aliases = {
        "AADR_Skeletal_Element": "Source_Tissue",
        "Source_Material": "Source_Tissue",
        "Country_ISO": "Country",
        "AADR_Political_Entity": "Country",
        "AADR_Lat": "Latitude",
        "AADR_Long": "Longitude",
    }

    for source, target in aliases.items():
        if source in raw.columns and target not in raw.columns:
            raw[target] = raw[source]

    # Verifica a disponibilidade dos atributos experimentais.
    required = [schema.id_column] + [
        field.name for field in schema.fields
    ]

    missing = [
        column for column in required
        if column not in raw.columns
    ]

    if missing:
        raise SystemExit(
            f"Colunas necessárias ausentes: {missing}"
        )

    if not Path(a.tissue_map).exists():
        tpl = tissue_template(raw, schema)
        write_table(tpl, "data/processed/tissue_template.csv")
        print("Criei data/processed/tissue_template.csv com os textos de tecido mais comuns.\n"
              "Preencha uberon_id (procure no site do EBI OLS ou no Uberon) e salve como "
              f"{a.tissue_map}; depois rode este script de novo.")
        return

    tmap_df = read_table(a.tissue_map)
    tmap = {r["text"]: r["uberon_id"].strip() for _, r in tmap_df.iterrows() if r["uberon_id"].strip()}
    if a.obo:
        onto = load_obo(a.obo)
        bad = [(t, i) for t, i in tmap.items() if not onto.has(i)]
        if bad:
            print("ATENÇÃO: IDs que não existem na ontologia:", bad)
    gold, report = build_gold(raw, schema, tmap, n=a.n, seed=a.seed)
    write_table(gold, a.out)
    Path("data/processed/gold_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"\nGabarito salvo em {a.out}  (dev={sum(gold.split == 'dev')}, test={sum(gold.split == 'test')})")


if __name__ == "__main__":
    main()

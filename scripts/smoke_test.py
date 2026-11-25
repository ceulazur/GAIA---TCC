"""Teste preliminar de integração do GAIA com o AADR."""

import _bootstrap
import json

from gaia.ingestion import read_table
from gaia.schema import load_schema
from gaia.mapping import load_vocabulary
from gaia.pipeline import run_pipeline_detailed, CONDITIONS


def main():

    print("Carregando metadados...", flush=True)

    df = read_table(
        "data/raw/aadr/AADR_v66_p1_1240K.janno"
    )

    print(f"Registros: {len(df)}")
    print(f"Colunas: {len(df.columns)}")

    print("Carregando configurações...", flush=True)

    schema = load_schema("config/fields.yaml")

    vocabulary = load_vocabulary(
        "config/vocabulary.yaml"
    )

    print("Executando pipeline...", flush=True)

    result = run_pipeline_detailed(
        df,
        schema,
        cfg=CONDITIONS["B2"],
        vocabulary=vocabulary,
    )

    print("\n=== EXECUCAO INTEGRADA ===")

    print(json.dumps(
        result.metadata,
        indent=2,
        ensure_ascii=False,
    ))

    print("\n=== DIAGNOSTICO ANTES ===")

    print(json.dumps(
        result.diagnostics_before["summary"],
        indent=2,
        ensure_ascii=False,
    ))

    print("\n=== DIAGNOSTICO DEPOIS ===")

    print(json.dumps(
        result.diagnostics_after["summary"],
        indent=2,
        ensure_ascii=False,
    ))

    print("\n=== ALTERACOES APLICADAS ===")

    applied = [
        change
        for change in result.changes
        if change.original != change.final
        and change.origin in {"rule", "llm"}
    ]

    for change in applied[:10]:

        print(
            f"{change.record_id} | "
            f"{change.field} | "
            f"{change.original} -> {change.final}"
        )

    print("\nExecução concluída.")


if __name__ == "__main__":
    main()
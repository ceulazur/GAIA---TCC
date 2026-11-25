
"""Inspeção e reconhecimento de esquemas de metadados."""

import _bootstrap

import argparse
import json
import time

from pathlib import Path
from collections import Counter

import pandas as pd

from dotenv import load_dotenv

from gaia.mapping import (
    load_vocabulary,
    match_columns,
    apply_mapping,
    diagnose_mapping_conflicts,
    resolve_mapping_conflicts
)

from gaia.visualization import generate_schema_plots
from gaia.llm import LLM


def save_json(data, path):
    """Exporta resultados estruturados."""

    Path(path).write_text(
        json.dumps(
            data,
            indent=2,
            ensure_ascii=False
        ),
        encoding="utf-8"
    )


def main():

    load_dotenv()

    print("Iniciando reconhecimento de esquema...")

    # 1. Argumentos de execução.

    parser = argparse.ArgumentParser(
        description="Reconhecimento de esquemas pelo GAIA."
    )

    parser.add_argument(
        "--input",
        required=True
    )

    parser.add_argument(
        "--llm",
        choices=["gemini", "ollama"],
        default=None
    )

    parser.add_argument(
        "--out",
        default="data/processed/schema_mapping.json"
    )

    args = parser.parse_args()

    start = time.perf_counter()

    # 2. Leitura dos metadados.

    path = Path(args.input)

    separator = (
        "," if path.suffix.lower() == ".csv"
        else "\t"
    )

    df = pd.read_csv(
        path,
        sep=separator,
        dtype=str,
        keep_default_na=False
    )

    # 3. Configuração do vocabulário e do LLM.

    vocabulary = load_vocabulary()

    llm = (
        LLM(backend=args.llm)
        if args.llm else None
    )

    # 4. Reconhecimento das correspondências.

    matches = match_columns(
        df,
        vocabulary,
        llm=llm
    )

    initial_matches = [
        match.copy() for match in matches
    ]

    # 5. Diagnóstico de conflitos.

    conflicts = diagnose_mapping_conflicts(
        df,
        matches,
        vocabulary
    )

    # 6. Resolução de redundâncias.

    matches = resolve_mapping_conflicts(
        matches,
        conflicts
    )

    # 7. Aplicação das correspondências autorizadas.

    mapped = apply_mapping(df, matches)

    # 8. Verificação da preservação dos dados.

    assert len(mapped) == len(df), (
        "A quantidade de registros foi alterada."
    )

    assert mapped[df.columns].equals(df), (
        "Os metadados originais foram alterados."
    )

    elapsed = time.perf_counter() - start

    # 9. Exibição das correspondências.

    print("\n=== MAPEAMENTO DE ESQUEMA ===")

    for match in matches:

        print(
            f"{match['source']} -> "
            f"{match['target']} "
            f"[{match['status']}]"
        )

    # 10. Exportação dos resultados.

    output = Path(args.out)

    output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    save_json(matches, output)

    initial_output = output.with_name(
        output.stem + "_initial.json"
    )

    save_json(
        initial_matches,
        initial_output
    )

    mapped.to_csv(
        output.with_suffix(".tsv"),
        sep="\t",
        index=False
    )

    conflict_output = output.with_name(
        output.stem + "_conflicts.json"
    )

    save_json(
        conflicts,
        conflict_output
    )

    # 11. Resumo dos diagnósticos.

    print("\n=== DIAGNÓSTICO DE CONFLITOS ===")

    for conflict in conflicts:

        print(
            f"\n{conflict['source_a']} × "
            f"{conflict['source_b']}"
        )

        print("Conceito:", conflict["target"])
        print("Status:", conflict["status"])
        print("Iguais:", conflict["equal"])
        print("Equivalentes:", conflict["equivalent"])
        print("Diferentes:", conflict["different"])
        print("Apenas A:", conflict["only_a"])
        print("Apenas B:", conflict["only_b"])
        print("Ambos ausentes:", conflict["both_missing"])
        print("Concordância (%):", conflict["agreement_pct"])

    # 12. Métricas da execução.

    counts = Counter(
        match["status"] for match in matches
    )

    summary = {
        "input": str(path),
        "backend": args.llm or "rules",
        "records": len(df),
        "original_columns": len(df.columns),
        "output_columns": len(mapped.columns),
        "investigated_pairs": len(conflicts),
        "mapping_status": dict(counts),
        "original_data_preserved": True,
        "execution_seconds": round(elapsed, 4)
    }

    summary_output = output.with_name(
        output.stem + "_summary.json"
    )

    save_json(
        summary,
        summary_output
    )

    print("\n=== RESUMO ===")

    print("Registros:", len(df))
    print("Colunas originais:", len(df.columns))
    print("Colunas resultantes:", len(mapped.columns))
    print("Pares investigados:", len(conflicts))
    print("Conflitos pendentes:", counts["CONFLICT"])
    print("Colunas redundantes:", counts["REDUNDANT"])
    print("Colunas reconhecidas:", counts["MATCHED"])
    print("Revisão necessária:", counts["REVIEW_REQUIRED"])
    print("Não mapeadas:", counts["UNMAPPED"])
    print("Dados originais preservados: SIM")
    print(f"Tempo de processamento: {elapsed:.2f} s")

    # 13. Geração automática de gráficos.

    figures_dir = output.parent / (
        output.stem + "_figures"
    )

    generate_schema_plots(
        matches,
        conflicts,
        figures_dir
    )

    print("\nMapeamento salvo em:", output)
    print("Metadados salvos em:", output.with_suffix(".tsv"))
    print("Diagnósticos salvos em:", conflict_output)
    print("Resumo salvo em:", summary_output)
    print("Gráficos salvos em:", figures_dir)


if __name__ == "__main__":
    main()

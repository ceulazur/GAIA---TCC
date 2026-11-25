
"""Avaliação experimental do reconhecimento de esquemas."""

import _bootstrap

import argparse
import json

from pathlib import Path

from gaia.visualization import plot_model_comparison


def read_json(path):
    """Carrega um arquivo JSON."""

    return json.loads(
        Path(path).read_text(encoding="utf-8")
    )


def main():

    parser = argparse.ArgumentParser(
        description="Avaliação comparativa do GAIA."
    )

    parser.add_argument(
        "--expected",
        default="tests/fixtures/expected_mapping.json"
    )

    parser.add_argument(
        "--rules",
        default="data/processed/mapping_custom_rules.json"
    )

    parser.add_argument(
        "--gemma",
        default="data/processed/mapping_custom_gemma_v2.json"
    )

    parser.add_argument(
        "--gemini",
        default="data/processed/mapping_custom_gemini_v2.json"
    )

    parser.add_argument(
        "--out",
        default="results/schema_mapping/comparison"
    )

    args = parser.parse_args()

    expected = read_json(args.expected)

    predictions = {
        "Rules": read_json(args.rules),
        "Hybrid + Gemma": read_json(args.gemma),
        "Hybrid + Gemini": read_json(args.gemini)
    }

    print("Iniciando avaliação comparativa...")

    results = plot_model_comparison(
        expected,
        predictions,
        args.out
    )

    print("\n=== AVALIAÇÃO COMPARATIVA ===")

    print(
        results.to_string(
            index=False,
            float_format=lambda value: f"{value:.4f}"
        )
    )

    print("\nResultados salvos em:", args.out)


if __name__ == "__main__":
    main()

"""Executa o diagnostico estrutural dos metadados."""

import _bootstrap

import argparse
import json
from pathlib import Path

from gaia.gold import read_janno_files
from gaia.schema import load_schema
from gaia.diagnostics import diagnose_structure


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", required=True)

    parser.add_argument(
        "--config",
        default="config/fields.yaml"
    )

    parser.add_argument(
        "--out",
        default="data/processed/diagnosis.json"
    )

    args = parser.parse_args()

    df = read_janno_files([args.input])

    schema = load_schema(args.config)

    diagnostics = diagnose_structure(df, schema)

    result = {
        "records": len(df),
        "columns": len(df.columns),
        "total_diagnostics": len(diagnostics),
        "diagnostics": [
            item.to_dict()
            for item in diagnostics
        ]
    }

    output = Path(args.out)

    output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    output.write_text(
        json.dumps(
            result,
            ensure_ascii=False,
            indent=2
        ),
        encoding="utf-8"
    )

    print(f"Registros analisados: {len(df)}")
    print(f"Diagnosticos: {len(diagnostics)}")
    print(f"Relatorio salvo em: {output}")


if __name__ == "__main__":
    main()

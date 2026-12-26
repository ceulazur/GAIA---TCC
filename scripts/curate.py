"""Command line for metadata curation.

Runs GAIA on real files, without a reference dataset or a controlled experiment.
"""

import _bootstrap

import argparse
import json
import sys

from datetime import datetime, timezone
from pathlib import Path

from dotenv import load_dotenv

from gaia.ingestion import read_table
from gaia.schema import load_schema
from gaia.mapping import load_vocabulary
from gaia.ontology import load_obo
from gaia.llm import LLM
from gaia.pipeline import (
    CONDITIONS,
    run_pipeline_detailed,
)
from gaia.report import write_curation_result
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.agent import ConsistencyAuditorAgent, RawnessAuditorAgent
from gaia.rawness.consistency import ConsistencyAuditor, read_details, write_findings
from gaia.rawness.linker import read_links
from gaia.rawness.scout import read_records


# ============================================================
# Configuração
# ============================================================

ROOT = Path(__file__).resolve().parents[1]


def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "GAIA: multi-agent system for the "
            "curation of ancient DNA metadata."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Input metadata file.",
    )

    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Output folder for the results.",
    )

    parser.add_argument(
        "--config",
        type=Path,
        default=ROOT / "config" / "fields.yaml",
        help="Target field configuration.",
    )

    parser.add_argument(
        "--vocabulary",
        type=Path,
        default=ROOT / "config" / "vocabulary.yaml",
        help="Vocabulary for semantic column mapping.",
    )

    parser.add_argument(
        "--obo",
        type=Path,
        default=None,
        help="Local Uberon ontology file (OBO).",
    )

    parser.add_argument(
        "--llm",
        choices=["none", "gemini", "ollama", "llamacpp"],
        default="none",
        help="Language model used for curation.",
    )

    parser.add_argument(
        "--mapping-llm",
        action="store_true",
        help="Let the language model take part in column mapping.",
    )

    parser.add_argument(
        "--mapping-decisions",
        type=Path,
        default=None,
        help="JSON file with human mapping decisions.",
    )

    parser.add_argument(
        "--descriptions",
        type=Path,
        default=None,
        help="JSON file with column descriptions.",
    )

    parser.add_argument(
        "--license",
        default="",
        help="Optional: licence stated by the source.",
    )

    parser.add_argument(
        "--id-column",
        default=None,
        help="Explicit record identifier (its name after mapping).",
    )

    parser.add_argument(
        "--rawness-calls",
        type=Path,
        action="append",
        default=[],
        help=(
            "Rawness calls of the FASTQ files (rawness_tags.tsv from the "
            "Nextflow module, rawaudit, pilot v0, AADR or metadata screen). "
            "Repeatable. Turns on the rawness auditor agent."
        ),
    )

    parser.add_argument(
        "--rawness-dups",
        type=Path,
        action="append",
        default=[],
        help="Duplicate pairs (gaia-rawness dups, or duplicate_pairs_v0.tsv).",
    )

    parser.add_argument(
        "--rawness-links",
        type=Path,
        default=None,
        help=(
            "links.tsv from 'gaia-rawness link': the runs of each record, for "
            "tables without a run column. Needs --rawness-calls."
        ),
    )

    parser.add_argument(
        "--rawness-details",
        type=Path,
        action="append",
        default=[],
        help=(
            "--details table from 'gaia-rawness tag', or audit_summary.tsv "
            "(repeatable). Turns on the Consistency Auditor: UDG, capture, "
            "layout and FASTQ labels against the reads. Needs --rawness-calls."
        ),
    )

    parser.add_argument(
        "--rawness-records",
        type=Path,
        default=None,
        help=(
            "archive_records.tsv from 'gaia-rawness scout': also checks the "
            "labels of the public archive. Needs --rawness-calls."
        ),
    )

    parser.add_argument(
        "--run-column",
        default=None,
        help="Column with the ENA/SRA runs (default: detected).",
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Limit the number of records, for tests.",
    )

    return parser.parse_args()


# ============================================================
# Funções auxiliares
# ============================================================

def read_json_object(path):

    if path is None:
        return None

    with open(
        path,
        encoding="utf-8-sig",
    ) as file:

        data = json.load(file)

    if not isinstance(data, dict):

        raise ValueError(
            f"Expected a JSON object in: {path}"
        )

    return data


def validate_args(args):

    paths = [
        args.input,
        args.config,
        args.vocabulary,
        args.obo,
        args.mapping_decisions,
        args.descriptions,
        *args.rawness_calls,
        *args.rawness_dups,
        args.rawness_links,
        *args.rawness_details,
        args.rawness_records,
    ]

    for path in paths:

        if path is not None and not path.is_file():

            raise FileNotFoundError(
                f"File not found: {path}"
            )

    if args.rawness_links and not args.rawness_calls:
        raise ValueError("--rawness-links needs --rawness-calls.")

    if (args.rawness_details or args.rawness_records) and not args.rawness_calls:
        raise ValueError("--rawness-details and --rawness-records need --rawness-calls.")

    if args.limit is not None and args.limit <= 0:

        raise ValueError(
            "--limit must be greater than zero."
        )

    if args.mapping_llm and args.llm == "none":

        raise ValueError(
            "--mapping-llm needs a language model (--llm)."
        )


def resolve_output(args):

    if args.out is not None:

        out = args.out

    else:

        timestamp = datetime.now(
            timezone.utc
        ).strftime("%Y%m%d_%H%M%S_%f")

        out = (
            ROOT
            / "results"
            / "curation"
            / f"{args.input.stem}_{timestamp}"
        )

    if out.exists():

        if not out.is_dir():

            raise ValueError(
                f"The output path is not a folder: {out}"
            )

        if any(out.iterdir()):

            raise ValueError(
                "The output folder is not empty. "
                "Choose a new folder, so that "
                "earlier results are not overwritten."
            )

    return out


def print_stage(message):

    print(
        f"\n[GAIA] {message}",
        flush=True,
    )


# ============================================================
# Execução
# ============================================================

def execute(args):

    validate_args(args)

    out = resolve_output(args)

    load_dotenv(ROOT / ".env")

    # --------------------------------------------------------
    # 1. Ingestão
    # --------------------------------------------------------

    print_stage(
        "Loading metadata..."
    )

    df = read_table(args.input)

    total_records = len(df)

    if args.limit is not None:

        df = (
            df.head(args.limit)
            .copy()
            .reset_index(drop=True)
        )

    if df.empty:

        raise ValueError(
            "The file has no records."
        )

    print(f"File: {args.input}")
    print(f"Records in the file: {total_records}")
    print(f"Records selected: {len(df)}")
    print(f"Columns: {len(df.columns)}")

    # --------------------------------------------------------
    # 2. Configurações
    # --------------------------------------------------------

    print_stage(
        "Loading configuration..."
    )

    schema = load_schema(args.config)

    vocabulary = load_vocabulary(
        args.vocabulary
    )

    descriptions = read_json_object(
        args.descriptions
    )

    decisions = read_json_object(
        args.mapping_decisions
    )

    print(f"Target fields: {len(schema.fields)}")
    print(f"Vocabulary concepts: {len(vocabulary)}")

    # --------------------------------------------------------
    # 3. Ontologia
    # --------------------------------------------------------

    onto = None

    if args.obo is not None:

        print_stage(
            "Loading the Uberon ontology..."
        )

        onto = load_obo(args.obo)

        print(f"Ontology: {args.obo}")

    else:

        print_stage(
            "No ontology."
        )

    # --------------------------------------------------------
    # 4. Modelo de linguagem
    # --------------------------------------------------------

    llm = None

    if args.llm != "none":

        print_stage(
            f"Setting up the language model: {args.llm}"
        )

        llm = LLM(
            backend=args.llm,
            cache_dir=str(
                ROOT / "cache" / "llm"
            ),
        )

    else:

        print_stage(
            "Running without a language model."
        )

    # --------------------------------------------------------
    # 5. Pipeline
    # --------------------------------------------------------

    print_stage(
        "Running the curation pipeline..."
    )

    result = run_pipeline_detailed(
        df,
        schema,
        onto=onto,
        llm=llm,
        cfg=CONDITIONS["B2"],
        vocabulary=vocabulary,
        mapping_llm=(
            llm if args.mapping_llm else None
        ),
        descriptions=descriptions,
        mapping_decisions=decisions,
        dynamic_schema=True,
        id_column=args.id_column,
    )

    # --------------------------------------------------------
    # 5b. Auditoria de rawness dos FASTQ (opcional)
    # --------------------------------------------------------

    rawness_summary = None
    consistency_summary = None
    findings = []

    if args.rawness_calls:

        print_stage(
            "Auditing the provenance of the reads (rawness)..."
        )

        registry = RawnessRegistry()

        for path in args.rawness_calls:
            registry.load(path)

        for path in args.rawness_dups:
            registry.load_pilot_duplicates(path)

        links = read_links(args.rawness_links) if args.rawness_links else None

        rawness_summary = RawnessAuditorAgent(
            registry,
            run_column=args.run_column,
            links=links,
        ).apply_to_result(result)

        print(
            f"Runs with a call: {len(registry)} | "
            f"records with runs: "
            f"{rawness_summary['records_with_runs']} | "
            f"roles: {rawness_summary['roles']}"
        )

        if args.rawness_details or args.rawness_records:

            agent = ConsistencyAuditorAgent(
                ConsistencyAuditor(
                    registry,
                    details=read_details(args.rawness_details),
                    records=(
                        read_records(args.rawness_records)
                        if args.rawness_records
                        else None
                    ),
                ),
                run_column=args.run_column,
                links=links,
            )
            consistency_summary = agent.apply_to_result(result)
            findings = agent.findings

            print(
                f"Labels checked in {consistency_summary['runs']} runs | "
                f"with a conflict: {consistency_summary['runs_with_conflict']}"
            )

    # --------------------------------------------------------
    # 6. Metadados da execução
    # --------------------------------------------------------

    schema = result.operational_schema
    print(f"Record identifier: {schema.id_column}")
    print(f"Active fields: {schema.names()}")
    for warning in result.schema_resolution.get("warnings", []):
        print(f"[GAIA] Warning: {warning}")

    meta = {
        "condition": "curation",
        "schema_resolution": result.schema_resolution,
        "operational_id_column": schema.id_column,
        "requested_id_column": args.id_column,
        "input": str(args.input),
        "config": str(args.config),
        "vocabulary": str(args.vocabulary),
        "ontology": (
            str(args.obo)
            if args.obo is not None
            else None
        ),
        "license_declared": args.license,
        "llm_backend": args.llm,
        "model": (
            getattr(llm, "model", None)
            if llm is not None
            else None
        ),
        "llm_stats": (
            dict(llm.stats)
            if llm is not None
            else {}
        ),
        "mapping_llm_enabled": args.mapping_llm,
        "original_dataset_records": total_records,
        "record_limit": args.limit,
        "rawness": rawness_summary,
        "consistency": consistency_summary,
    }

    # --------------------------------------------------------
    # 7. Exportação
    # --------------------------------------------------------

    print_stage(
        "Collecting the FAIR evidence "
        "and writing the results..."
    )

    output = write_curation_result(
        out_dir=out,
        result=result,
        schema=schema,
        onto=onto,
        license_declared=args.license,
        meta=meta,
    )

    if consistency_summary is not None:
        write_findings(findings, Path(output) / "consistency.tsv")

    # --------------------------------------------------------
    # 8. Resumo
    # --------------------------------------------------------

    before = result.diagnostics_before[
        "summary"
    ]

    after = result.diagnostics_after[
        "summary"
    ]

    print_stage(
        "Done."
    )

    print(
        f"Records processed: "
        f"{result.metadata['records']}"
    )

    print(
        f"Pipeline time: "
        f"{result.metadata['elapsed_seconds']} s"
    )

    print(
        f"Diagnostics before: "
        f"{before['total_diagnostics']}"
    )

    print(
        f"Diagnostics after: "
        f"{after['total_diagnostics']}"
    )

    print(
        f"Changes applied: "
        f"{result.metadata['applied_changes']}"
    )

    print(
        f"Provenance entries: "
        f"{len(result.changes)}"
    )

    print(
        f"Suggestions: "
        f"{len(result.suggestions)}"
    )

    print(
        f"\nResults written to:\n"
        f"{output.resolve()}"
    )

    return output


def main():

    args = parse_args()

    try:

        execute(args)

        return 0

    except (
        ValueError,
        FileNotFoundError,
        OSError,
    ) as error:

        print(
            f"\n[GAIA] Error: {error}",
            file=sys.stderr,
        )

        return 1

    except KeyboardInterrupt:

        print(
            "\n[GAIA] Interrupted.",
            file=sys.stderr,
        )

        return 130


if __name__ == "__main__":

    raise SystemExit(main())
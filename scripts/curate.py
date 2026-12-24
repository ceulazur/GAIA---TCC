"""Interface de linha de comando para curadoria de metadados.

Permite executar o GAIA sobre arquivos reais sem depender
de um dataset de referência ou de experimentos controlados.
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
            "GAIA — Sistema multiagente para "
            "curadoria de metadados de DNA antigo."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Arquivo de metadados de entrada.",
    )

    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Diretório de saída dos resultados.",
    )

    parser.add_argument(
        "--config",
        type=Path,
        default=ROOT / "config" / "fields.yaml",
        help="Configuração dos campos-alvo.",
    )

    parser.add_argument(
        "--vocabulary",
        type=Path,
        default=ROOT / "config" / "vocabulary.yaml",
        help="Vocabulário para mapeamento semântico.",
    )

    parser.add_argument(
        "--obo",
        type=Path,
        default=None,
        help="Arquivo local da ontologia Uberon.",
    )

    parser.add_argument(
        "--llm",
        choices=["none", "gemini", "ollama", "llamacpp"],
        default="none",
        help="Modelo de linguagem utilizado na curadoria.",
    )

    parser.add_argument(
        "--mapping-llm",
        action="store_true",
        help="Habilita LLM no mapeamento semântico.",
    )

    parser.add_argument(
        "--mapping-decisions",
        type=Path,
        default=None,
        help="Arquivo JSON com decisões humanas de mapeamento.",
    )

    parser.add_argument(
        "--descriptions",
        type=Path,
        default=None,
        help="Arquivo JSON com descrições das colunas.",
    )

    parser.add_argument(
        "--license",
        default="",
        help="Informação opcional sobre a licença declarada na fonte.",
    )

    parser.add_argument(
        "--id-column",
        default=None,
        help="Identificador operacional explícito (nome após mapeamento).",
    )

    parser.add_argument(
        "--rawness-calls",
        type=Path,
        action="append",
        default=[],
        help=(
            "Chamadas de rawness dos FASTQ (rawness_tags.tsv do módulo "
            "Nextflow, rawaudit, pilot v0, AADR ou triagem de metadados). "
            "Repetível. Habilita o agente de auditoria de rawness."
        ),
    )

    parser.add_argument(
        "--rawness-dups",
        type=Path,
        action="append",
        default=[],
        help="duplicate_pairs_v0.tsv (uploads duplicados).",
    )

    parser.add_argument(
        "--rawness-links",
        type=Path,
        default=None,
        help=(
            "links.tsv de 'gaia-rawness link': runs de cada registro, para "
            "tabelas sem coluna de runs. Exige --rawness-calls."
        ),
    )

    parser.add_argument(
        "--rawness-details",
        type=Path,
        action="append",
        default=[],
        help=(
            "Tabela --details de 'gaia-rawness tag' ou audit_summary.tsv "
            "(repetível). Habilita o Consistency Auditor: rótulos de UDG, "
            "captura, layout e FASTQ contra as leituras. Exige --rawness-calls."
        ),
    )

    parser.add_argument(
        "--rawness-records",
        type=Path,
        default=None,
        help=(
            "archive_records.tsv de 'gaia-rawness scout': confere também os "
            "rótulos do arquivo público. Exige --rawness-calls."
        ),
    )

    parser.add_argument(
        "--run-column",
        default=None,
        help="Coluna com os runs ENA/SRA (padrão: detecção automática).",
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Limita o número de registros para testes.",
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
            f"Esperado um objeto JSON em: {path}"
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
                f"Arquivo não encontrado: {path}"
            )

    if args.rawness_links and not args.rawness_calls:
        raise ValueError("--rawness-links exige --rawness-calls.")

    if (args.rawness_details or args.rawness_records) and not args.rawness_calls:
        raise ValueError("--rawness-details e --rawness-records exigem --rawness-calls.")

    if args.limit is not None and args.limit <= 0:

        raise ValueError(
            "--limit deve ser maior que zero."
        )

    if args.mapping_llm and args.llm == "none":

        raise ValueError(
            "--mapping-llm exige um LLM habilitado."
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
                f"O caminho de saída não é uma pasta: {out}"
            )

        if any(out.iterdir()):

            raise ValueError(
                "O diretório de saída não está vazio. "
                "Escolha uma nova pasta para evitar "
                "sobrescrever resultados anteriores."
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
        "Carregando metadados..."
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
            "O arquivo não contém registros."
        )

    print(f"Arquivo: {args.input}")
    print(f"Registros originais: {total_records}")
    print(f"Registros selecionados: {len(df)}")
    print(f"Colunas: {len(df.columns)}")

    # --------------------------------------------------------
    # 2. Configurações
    # --------------------------------------------------------

    print_stage(
        "Carregando configurações..."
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

    print(f"Campos-alvo: {len(schema.fields)}")
    print(f"Conceitos do vocabulário: {len(vocabulary)}")

    # --------------------------------------------------------
    # 3. Ontologia
    # --------------------------------------------------------

    onto = None

    if args.obo is not None:

        print_stage(
            "Carregando ontologia Uberon..."
        )

        onto = load_obo(args.obo)

        print(f"Ontologia: {args.obo}")

    else:

        print_stage(
            "Ontologia não habilitada."
        )

    # --------------------------------------------------------
    # 4. Modelo de linguagem
    # --------------------------------------------------------

    llm = None

    if args.llm != "none":

        print_stage(
            f"Configurando LLM: {args.llm}"
        )

        llm = LLM(
            backend=args.llm,
            cache_dir=str(
                ROOT / "cache" / "llm"
            ),
        )

    else:

        print_stage(
            "Executando sem LLM."
        )

    # --------------------------------------------------------
    # 5. Pipeline
    # --------------------------------------------------------

    print_stage(
        "Executando pipeline de curadoria..."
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
            "Auditando a proveniência das leituras (rawness)..."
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
            f"Runs com chamada: {len(registry)} | "
            f"registros com runs: "
            f"{rawness_summary['records_with_runs']} | "
            f"papéis: {rawness_summary['roles']}"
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
                f"Rótulos conferidos em {consistency_summary['runs']} runs | "
                f"com conflito: {consistency_summary['runs_with_conflict']}"
            )

    # --------------------------------------------------------
    # 6. Metadados da execução
    # --------------------------------------------------------

    schema = result.operational_schema
    print(f"Identificador operacional: {schema.id_column}")
    print(f"Campos ativos: {schema.names()}")
    for warning in result.schema_resolution.get("warnings", []):
        print(f"[GAIA] Aviso: {warning}")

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
        "Organizando evidências relacionadas ao FAIR "
        "e exportando resultados..."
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
        "Execução concluída."
    )

    print(
        f"Registros processados: "
        f"{result.metadata['records']}"
    )

    print(
        f"Tempo do pipeline: "
        f"{result.metadata['elapsed_seconds']} s"
    )

    print(
        f"Diagnósticos antes: "
        f"{before['total_diagnostics']}"
    )

    print(
        f"Diagnósticos depois: "
        f"{after['total_diagnostics']}"
    )

    print(
        f"Alterações aplicadas: "
        f"{result.metadata['applied_changes']}"
    )

    print(
        f"Entradas de rastreabilidade: "
        f"{len(result.changes)}"
    )

    print(
        f"Sugestões: "
        f"{len(result.suggestions)}"
    )

    print(
        f"\nResultados disponíveis em:\n"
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
            f"\n[GAIA] Erro: {error}",
            file=sys.stderr,
        )

        return 1

    except KeyboardInterrupt:

        print(
            "\n[GAIA] Execução interrompida.",
            file=sys.stderr,
        )

        return 130


if __name__ == "__main__":

    raise SystemExit(main())
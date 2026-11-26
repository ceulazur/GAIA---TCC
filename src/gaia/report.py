"""Exportação dos resultados de curadoria do GAIA.

Responsável por persistir metadados, diagnósticos,
mapeamentos, proveniência, indicadores FAIR e
métricas experimentais opcionais.
"""

import json
import subprocess

from collections import Counter
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from .tabular import write_table
from .fair import (
    describe_fair,
    fair_checks,
    compare_fair,
    evaluate_review_fair,
)

# ============================================================
# Funções auxiliares
# ============================================================

def _git_commit():

    try:

        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=5,
            check=True,
        )

        return result.stdout.strip()

    except (
        OSError,
        subprocess.SubprocessError,
    ):

        return ""


def _write_json(path, data):

    Path(path).write_text(
        json.dumps(
            data,
            ensure_ascii=False,
            indent=2,
            allow_nan=False,
        ),
        encoding="utf-8",
    )


def _write_changes(path, changes):

    with open(
        path,
        "w",
        encoding="utf-8",
    ) as file:

        for change in changes:

            file.write(
                json.dumps(
                    asdict(change),
                    ensure_ascii=False,
                    allow_nan=False,
                )
                + "\n"
            )


def _format_score(value):

    if value is None:
        return "Não avaliado"

    return f"{value * 100:.2f}%"


def _markdown_cell(value):

    return (
        str(value)
        .replace("|", "\\|")
        .replace("\r", " ")
        .replace("\n", " ")
    )


def _applied_changes(changes):

    return [
        change
        for change in changes
        if change.origin in {"rule", "llm", "human"}
        and change.original != change.final
    ]


def _prepare_output(out_dir):

    out = Path(out_dir)

    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    return out


# ============================================================
# Relatório textual
# ============================================================

def _build_report(
    df_out,
    changes,
    meta,
    metrics=None,
    fair_report=None,
    diagnostics=None,
    mapping=None,
    suggestions=None,
    fair_description=None,
):

    applied = _applied_changes(changes)

    lines = [
        "# Relatório de execução — GAIA",
        "",
        "## Informações gerais",
        "",
        f"- Condição: {meta.get('condition', '-')}",
        f"- Entrada: {meta.get('input', '-')}",
        f"- Registros: {len(df_out)}",
        f"- Colunas: {len(df_out.columns)}",
        f"- Modelo: {meta.get('model', '-')}",
        f"- Tempo: {meta.get('elapsed_seconds', '-')} s",
        f"- Commit: {meta.get('git_commit', '-')}",
        f"- Timestamp: {meta.get('timestamp_utc', '-')}",
        "",
        "## Resumo da curadoria",
        "",
        f"- Entradas de rastreabilidade: {len(changes)}",
        f"- Alterações aplicadas: {len(applied)}",
        f"- Sugestões: {len(suggestions or [])}",
    ]

    # --------------------------------------------------------
    # Mapeamento semântico
    # --------------------------------------------------------

    if mapping is not None:

        counts = Counter(
            item.get("status", "UNKNOWN")
            for item in mapping.get("matches", [])
        )

        lines.extend([
            "",
            "## Mapeamento semântico",
            "",
            "| Estado | Quantidade |",
            "|---|---:|",
        ])

        for status, count in sorted(counts.items()):

            lines.append(
                f"| {status} | {count} |"
            )

        lines.extend([
            "",
            "Colunas originais preservadas.",
            "",
            "Campos bloqueados para curadoria:",
            "",
        ])

        blocked = mapping.get(
            "blocked_fields",
            [],
        )

        if blocked:

            for field in blocked:

                lines.append(
                    f"- {_markdown_cell(field)}"
                )

        else:

            lines.append(
                "Nenhum campo bloqueado."
            )

    # --------------------------------------------------------
    # Diagnósticos
    # --------------------------------------------------------

    if diagnostics is not None:

        before = diagnostics.get(
            "before", {}
        ).get("summary", {})

        after = diagnostics.get(
            "after", {}
        ).get("summary", {})

        lines.extend([
            "",
            "## Diagnóstico dos metadados",
            "",
            "| Indicador | Antes | Depois |",
            "|---|---:|---:|",
            (
                "| Ocorrências diagnósticas | "
                f"{before.get('total_diagnostics', 0)} | "
                f"{after.get('total_diagnostics', 0)} |"
            ),
            (
                "| Registros afetados | "
                f"{before.get('affected_records', 0)} | "
                f"{after.get('affected_records', 0)} |"
            ),
            "",
            "### Ocorrências por código",
            "",
            "| Código | Antes | Depois |",
            "|---|---:|---:|",
        ])

        before_codes = before.get(
            "by_code", {}
        )

        after_codes = after.get(
            "by_code", {}
        )

        codes = sorted(
            set(before_codes)
            | set(after_codes)
        )

        for code in codes:

            lines.append(
                f"| {code} | "
                f"{before_codes.get(code, 0)} | "
                f"{after_codes.get(code, 0)} |"
            )

        lines.extend([
            "",
            "Ocorrências diagnósticas não equivalem "
            "necessariamente a erros científicos.",
        ])

    # --------------------------------------------------------
    # Alterações e proveniência
    # --------------------------------------------------------

    counts = Counter(
        (change.agent, change.origin)
        for change in changes
    )

    lines.extend([
        "",
        "## Rastreabilidade por agente",
        "",
        "| Agente | Origem | Quantidade |",
        "|---|---|---:|",
    ])

    for (agent, origin), count in sorted(
        counts.items()
    ):

        lines.append(
            f"| {_markdown_cell(agent)} | "
            f"{_markdown_cell(origin)} | "
            f"{count} |"
        )

    by_field = Counter(
        change.field
        for change in applied
    )

    lines.extend([
        "",
        "## Alterações aplicadas por campo",
        "",
        "| Campo | Quantidade |",
        "|---|---:|",
    ])

    for field, count in sorted(
        by_field.items()
    ):

        lines.append(
            f"| {_markdown_cell(field)} | {count} |"
        )

    if not applied:

        lines.extend([
            "",
            "Nenhuma alteração aplicada nesta etapa.",
        ])

    # --------------------------------------------------------
    # Indicadores FAIR
    # --------------------------------------------------------

    if fair_description is not None:
        lines.extend(["", "## Contribuições aos princípios FAIR", ""])
        for dimension in ("Findable", "Accessible", "Interoperable", "Reusable"):
            evidence = fair_description[dimension]
            lines.extend(["", f"### {dimension}", "", evidence["question"], ""])
            for key, value in evidence.items():
                if key in {"question", "limitation"}:
                    continue
                if isinstance(value, dict):
                    value = {k: v for k, v in value.items() if k != "score"}
                lines.append(f"- {key}: {_markdown_cell(value)}")
            lines.append(f"- Limitação: {evidence['limitation']}")
        lines.extend(["", fair_description["disclaimer"]])
        lines.append("Os resultados não constituem certificação FAIR.")

    # --------------------------------------------------------
    # Métricas experimentais
    # --------------------------------------------------------

    if metrics is not None:

        lines.extend([
            "",
            "## Métricas experimentais",
            "",
            "| Métrica | Valor |",
            "|---|---|",
        ])

        for key, value in metrics.get(
            "ALL", {}
        ).items():

            lines.append(
                f"| {_markdown_cell(key)} | "
                f"{_markdown_cell(value)} |"
            )

        if "ontology_hallucination_rate" in metrics:

            lines.append(
                "| ontology_hallucination_rate | "
                f"{metrics['ontology_hallucination_rate']} |"
            )

    return "\n".join(lines) + "\n"


# ============================================================
# Exportação compatível com os experimentos existentes
# ============================================================

def write_run(
    out_dir,
    df_out,
    changes,
    meta,
    metrics=None,
    fair_before=None,
    fair_after=None,
    *,
    diagnostics=None,
    mapping=None,
    suggestions=None,
    fair_description=None,
):

    """Exporta os resultados de uma execução.

    Mantém compatibilidade com os scripts experimentais.
    """

    out = _prepare_output(out_dir)

    meta = {
        **meta,
        "git_commit": _git_commit(),
        "timestamp_utc": datetime.now(
            timezone.utc
        ).isoformat(),
    }

    # Metadados

    write_table(
        df_out,
        out / "output.tsv",
    )

    _write_json(
        out / "output.json",
        df_out.to_dict("records"),
    )

    # Proveniência

    _write_changes(
        out / "changes.jsonl",
        changes,
    )

    _write_json(
        out / "run_meta.json",
        meta,
    )

    # Resultados opcionais

    if mapping is not None:

        _write_json(
            out / "schema_mapping.json",
            mapping,
        )

    if diagnostics is not None:

        _write_json(
            out / "diagnostics.json",
            diagnostics,
        )

    if suggestions is not None:

        _write_json(
            out / "suggestions.json",
            suggestions,
        )

    if metrics is not None:

        _write_json(
            out / "metrics.json",
            metrics,
        )

    # Indicadores FAIR

    fair_report = None

    if (
        fair_before is not None
        and fair_after is not None
    ):

        before_checks = fair_before["checks"]
        after_checks = fair_after["checks"]

        fair_report = {
            "before": before_checks,
            "after": after_checks,
            "comparison": compare_fair(
                before_checks,
                after_checks,
            ),
        }

        _write_json(
            out / "fair_report.json",
            fair_report,
        )

    if fair_description is not None:
        fair_description = dict(fair_description)
        fair_description["Accessible"] = {
            **fair_description["Accessible"],
            "exported_formats": ["TSV", "JSON"],
        }
        _write_json(out / "fair_description.json", fair_description)

    # Relatório textual

    report = _build_report(
        df_out,
        changes,
        meta,
        metrics=metrics,
        fair_report=fair_report,
        fair_description=fair_description,
        diagnostics=diagnostics,
        mapping=mapping,
        suggestions=suggestions,
    )

    (out / "report.md").write_text(
        report,
        encoding="utf-8",
    )

    return out


# ============================================================
# Exportação integrada do pipeline
# ============================================================

def write_curation_result(
    out_dir,
    result,
    schema,
    onto=None,
    license_declared="",
    metrics=None,
    meta=None,
):

    """Exporta um PipelineResult completo.

    Não depende de dataset de referência.
    """

    schema = getattr(result, "operational_schema", None) or schema
    blocked = result.blocked_fields

    before = fair_checks(
        result.mapped,
        schema,
        onto=onto,
        license_declared=license_declared,
        blocked_fields=blocked,
    )

    after = fair_checks(
        result.curated,
        schema,
        onto=onto,
        license_declared=license_declared,
        changes=result.changes,
        df_original=result.mapped,
        blocked_fields=blocked,
    )

    mapping = {
        "matches": result.mapping_matches,
        "conflicts": result.mapping_conflicts,
        "blocked_fields": blocked,
        "validation": result.mapping_validation,
    }

    diagnostics = {
        "before": result.diagnostics_before,
        "after": result.diagnostics_after,
    }

    execution_meta = {
        **(meta or {}),
        **result.metadata,
    }

    return write_run(
        out_dir=out_dir,
        df_out=result.curated,
        changes=result.changes,
        meta=execution_meta,
        metrics=metrics,
        fair_before={"checks": before},
        fair_after={"checks": after},
        diagnostics=diagnostics,
        mapping=mapping,
        suggestions=result.suggestions,
        fair_description=describe_fair(result, schema, onto),
    )
 
# ============================================================
# Exportação da revisão humana
# ============================================================

def write_review_result(
    out_dir,
    result,
    review,
    schema,
    onto=None,
    license_declared="",
    meta=None,
    *,
    automatic_dir=None,
):

    """Exporta os resultados da revisão humana.

    A revisão é armazenada separadamente da execução
    automática, preservando os resultados experimentais.

    changes.jsonl contém exclusivamente as alterações
    humanas realizadas entre T1 e T2.

    review_decisions.json contém todas as decisões
    concluídas, incluindo rejeições.

    review_fair.json contém a avaliação das três etapas:
    T0, T1 e T2.
    """

    out = Path(out_dir)

    # --------------------------------------------------------
    # Proteção dos resultados automáticos
    # --------------------------------------------------------

    if automatic_dir is not None:

        automatic_path = Path(
            automatic_dir
        ).resolve()

        review_path = out.resolve()

        if review_path == automatic_path:

            raise ValueError(
                "A revisão não pode sobrescrever "
                "a execução automática."
            )

    if out.exists():

        if not out.is_dir():

            raise ValueError(
                "O destino da revisão não é um diretório."
            )

        if any(out.iterdir()):

            raise ValueError(
                "O diretório da revisão não está vazio."
            )

    # --------------------------------------------------------
    # Avaliação FAIR por etapas
    # --------------------------------------------------------

    schema = getattr(result, "operational_schema", None) or schema
    evaluation = evaluate_review_fair(
        result,
        review,
        schema,
        onto=onto,
        license_declared=license_declared,
    )

    before = evaluation["stages"]["T1"]["checks"]

    after = evaluation["stages"]["T2"]["checks"]

    # --------------------------------------------------------
    # Mapeamento e diagnósticos
    # --------------------------------------------------------

    mapping = {
        "matches": result.mapping_matches,
        "conflicts": result.mapping_conflicts,
        "blocked_fields": result.blocked_fields,
        "validation": result.mapping_validation,
    }

    diagnostics = {
        "before": result.diagnostics_after,
        "after": review.diagnostics,
    }

    # --------------------------------------------------------
    # Metadados da execução
    # --------------------------------------------------------

    execution_meta = {
        **(meta or {}),
        **review.metadata,
        "condition": "human_review",
        "stage": "T2",
        "reference_stage": "T1",
        "license_declared": license_declared,
        "automatic_run_directory": (
            str(Path(automatic_dir).resolve())
            if automatic_dir is not None
            else None
        ),
        "automatic_run_metadata": result.metadata,
    }

    # --------------------------------------------------------
    # Exportação dos resultados revisados
    # --------------------------------------------------------

    out = write_run(
        out_dir=out,
        df_out=review.curated,
        changes=review.changes,
        meta=execution_meta,
        fair_before={"checks": before},
        fair_after={"checks": after},
        diagnostics=diagnostics,
        mapping=mapping,
        suggestions=review.pending,
        fair_description=describe_fair(result, schema, onto, review=review),
    )

    # --------------------------------------------------------
    # Registro das decisões humanas
    # --------------------------------------------------------

    _write_json(
        out / "review_decisions.json",
        review.decisions,
    )

    # --------------------------------------------------------
    # Avaliação completa das três etapas
    # --------------------------------------------------------

    _write_json(
        out / "review_fair.json",
        evaluation,
    )

    # --------------------------------------------------------
    # Complemento do relatório textual
    # --------------------------------------------------------

    lines = [
        "",
        "## Revisão humana — Human-in-the-Loop",
        "",
        "A revisão foi realizada sobre uma cópia "
        "dos metadados curados automaticamente.",
        "",
        "| Indicador | Quantidade |",
        "|---|---:|",
        (
            "| Sugestões disponíveis | "
            f"{review.metadata.get('total_suggestions', 0)} |"
        ),
        (
            "| Sugestões aprovadas | "
            f"{review.metadata.get('approved', 0)} |"
        ),
        (
            "| Sugestões editadas | "
            f"{review.metadata.get('edited', 0)} |"
        ),
        (
            "| Sugestões rejeitadas | "
            f"{review.metadata.get('rejected', 0)} |"
        ),
        (
            "| Sugestões pendentes | "
            f"{review.metadata.get('pending_suggestions', 0)} |"
        ),
        (
            "| Alterações humanas aplicadas | "
            f"{len(review.changes)} |"
        ),
        "",
        "### Decisões humanas",
        "",
        "| Registro | Campo | Decisão | Original | Final | Justificativa |",
        "|---|---|---|---|---|---|",
    ]

    for decision in review.decisions:

        values = [
            decision.get("record_id", ""),
            decision.get("field", ""),
            decision.get("decision", ""),
            decision.get("original", ""),
            decision.get("final", ""),
            decision.get("justification", ""),
        ]

        lines.append(
            "| "
            + " | ".join(
                _markdown_cell(value)
                for value in values
            )
            + " |"
        )

    if not review.decisions:

        lines.extend([
            "",
            "Nenhuma decisão humana concluída.",
        ])

    lines.extend([
        "", "### Etapas da curadoria", "",
        "- T0 → T1: Curadoria automática.",
        "- T1 → T2: Revisão humana.",
    ])

    lines.extend([
        "",
        "### Proveniência por etapa",
        "",
        "| Etapa | Alterações registradas | Total | Cobertura |",
        "|---|---:|---:|---:|",
    ])

    for key, label in [
        ("automatic", "Curadoria automática"),
        ("human_review", "Revisão humana"),
    ]:

        check = evaluation["provenance"][key]

        numerator = check["numerator"]

        denominator = check["denominator"]

        lines.append(
            f"| {label} | "
            f"{numerator if numerator is not None else '-'} | "
            f"{denominator if denominator is not None else '-'} | "
            f"{_format_score(check['score'])} |"
        )

    lines.extend([
        "",
        "### Limitações",
        "",
        "- A revisão humana não comprova automaticamente "
        "a correção científica das decisões.",
        "- Sugestões rejeitadas permanecem registradas, "
        "mas não representam alterações nos metadados.",
        "- Diagnósticos sem sugestões concretas podem "
        "exigir investigação e correção externa.",
        "- Os resultados revisados não substituem os "
        "resultados automáticos dos experimentos.",
        "- Os indicadores não constituem certificação FAIR.",
    ])

    with open(
        out / "report.md",
        "a",
        encoding="utf-8",
    ) as file:

        file.write(
            "\n".join(lines) + "\n"
        )

    return out
   
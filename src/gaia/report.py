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
from .fair import fair_checks, compare_fair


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
        if change.origin in {"rule", "llm"}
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
            "Nenhuma alteração automática aplicada.",
        ])

    # --------------------------------------------------------
    # Indicadores FAIR
    # --------------------------------------------------------

    if fair_report is not None:

        comparison = fair_report["comparison"]

        lines.extend([
            "",
            "## Indicadores relacionados ao FAIR",
            "",
            (
                "- Índice exploratório antes: "
                + _format_score(
                    comparison["score_before"]
                )
            ),
            (
                "- Índice exploratório depois: "
                + _format_score(
                    comparison["score_after"]
                )
            ),
            "",
            "| ID | Indicador | Antes | Depois |",
            "|---|---|---:|---:|",
        ])

        for item in comparison["comparisons"]:

            description = _markdown_cell(
                item["description"]
            )

            before = _format_score(
                item["before"]
            )

            after = _format_score(
                item["after"]
            )

            lines.append(
                f"| {item['id']} | "
                f"{description} | "
                f"{before} | {after} |"
            )

        lines.extend([
            "",
            "Indicadores operacionais locais.",
            "",
            "Os resultados não constituem "
            "certificação FAIR.",
        ])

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

    # Relatório textual

    report = _build_report(
        df_out,
        changes,
        meta,
        metrics=metrics,
        fair_report=fair_report,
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
    )
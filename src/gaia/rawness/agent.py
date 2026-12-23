"""Agente GAIA de auditoria de rawness (``RawnessAuditorAgent``).

Acrescenta aos registros curados a proveniência do dado de leitura,
sem alterar nenhum campo descritivo existente:

==========================  =================================================
coluna nova                 conteúdo
==========================  =================================================
``Read_Processing_Level``   pior nível entre os runs do registro (R0-R4, R?)
``Rawness_Tags``            tags controladas (``tags.RAWNESS_TAGS``)
``Eager_Role``              raw | export | blocked | undetermined | unaudited
``Rawness_Evidence``        fonte e força da evidência por run
==========================  =================================================

Cada valor gera um ``Change`` (agente ``rawness_auditor``, origem
``rule``) e, quando pertinente, um ``Diagnostic`` com códigos ``RW0x``
e uma sugestão ``REVIEW_REQUIRED``. Princípios do GAIA preservados:
nada é inferido sem evidência (run sem chamada = ``unaudited``) e
toda transformação fica registrada.
"""

from __future__ import annotations

import re

from collections import Counter

import pandas as pd

from ..diagnostics import Diagnostic
from .registry import RawnessRegistry
from .tags import ROLE_SEVERITY, worst_role

AGENT = "rawness_auditor"
RUN_COLUMNS = ("Run_ID", "run_accession", "Run", "run_accessions", "Run_Accession", "Genetic_ID_runs")
NEW_COLUMNS = ("Read_Processing_Level", "Rawness_Tags", "Eager_Role", "Rawness_Evidence")
LEVEL_ORDER = {"R0": 0, "R1": 1, "R2": 2, "R3": 3, "R4": 4}

DIAG = {
    "RW01": ("mixed_processing", "ERROR",
             "Runs of this record mix raw reads with mapped/processed exports.",
             "Merging them in nf-core/eager invalidates endogenous %, complexity, duplication, "
             "damage and contamination estimates.",
             "Process exports and raw runs as separate samples, or drop the exports."),
    "RW02": ("processed_export", "WARNING",
             "Reads deposited as a mapped/processed export, not raw reads.",
             "Off-target/unmapped reads are missing; complexity and screening are invalid.",
             "Request raw reads from the authors or use the archive's raw submission if any."),
    "RW03": ("blocked_reads", "ERROR",
             "Reads carry a blocking transformation (SRA Lite qualities, damage selection or duplicate upload).",
             "Quality-aware and authentication steps give wrong results.",
             "Download the original-quality data or exclude the run."),
    "RW04": ("undetermined_rawness", "INFO",
             "Processing level could not be decided from the available evidence.",
             "Unknown read provenance.",
             "Run the GAIA_RAWNESS Nextflow module with --bwa_index (or full mode)."),
    "RW05": ("unaudited_reads", "INFO",
             "No rawness call is available for this run.",
             "Read provenance not documented (FAIR R1.2).",
             "Run the GAIA_RAWNESS Nextflow module on the downloaded FASTQ."),
}


def _runs_of(row: dict, run_column: str | None) -> list[str]:
    cols = [run_column] if run_column else [c for c in RUN_COLUMNS if c in row]
    runs = []
    for c in cols:
        v = row.get(c)
        if v is None or (isinstance(v, float) and pd.isna(v)):
            continue
        runs += [t for t in re.split(r"[;,\s]+", str(v)) if re.match(r"^[EDS]RR\d+", t)]
    return list(dict.fromkeys(runs))


def _worst_level(levels) -> str:
    sure = [lv for lv in levels if lv in LEVEL_ORDER]
    if sure:
        return max(sure, key=LEVEL_ORDER.get) + ("?" if any(lv not in LEVEL_ORDER for lv in levels) else "")
    return next((lv for lv in levels if lv), "R?")


class RawnessAuditorAgent:
    """Agente determinístico: não usa LLM; só registra evidência de dados."""

    name = AGENT

    def __init__(self, registry: RawnessRegistry, run_column: str | None = None, links: dict | None = None):
        self.registry = registry
        self.links: dict = {}                    # indivíduo -> runs ligados pelo Linker
        for run, ind in (links or {}).items():
            self.links.setdefault(ind, []).append(run)
        self.run_column = run_column

    def annotate(self, df: pd.DataFrame, id_column: str | None = None):
        """Devolve (df_anotado, changes, diagnostics, suggestions, resumo)."""

        from ..agents import Change

        out = df.copy()
        for c in NEW_COLUMNS:
            if c in out.columns:
                raise ValueError(f"coluna {c} já existe: o agente não sobrescreve dados de origem")
        changes, diags, suggestions = [], [], []
        values = {c: [] for c in NEW_COLUMNS}
        roles_count: Counter = Counter()
        for pos, row in enumerate(out.to_dict("records"), start=1):
            rid = str(row.get(id_column, pos)) if id_column else str(pos)
            own = _runs_of(row, self.run_column)
            linked = [r for r in self.links.get(rid, []) if r not in own]
            runs = own + linked
            calls = [self.registry.get(r) for r in runs]
            found = [c for c in calls if c]
            if not runs:
                vals = ("", "", "", "")
            elif not found:
                vals = ("R?", "", "unaudited", f"no call for {';'.join(runs)}")
            else:
                roles = [c.eager_role for c in found] + (["unaudited"] if len(found) < len(runs) else [])
                role = worst_role(roles)
                if {"raw", "export"} <= set(roles):
                    role = "mixed"
                tags = list(dict.fromkeys(t for c in found for t in c.tags))
                ev = ";".join(f"{c.run_accession}={c.level}@{c.evidence_source}" for c in found)
                levels = [c.level for c in found] + (["R?"] if len(found) < len(runs) else [])
                missing = [r for r, c in zip(runs, calls) if c is None]
                if missing:
                    ev += ";no_call=" + ",".join(missing)
                vals = (_worst_level(levels), ";".join(tags), role, ev)
            if linked:
                vals = (*vals[:3], vals[3] + ";linked_by_name=" + ",".join(linked))
            for c, v in zip(NEW_COLUMNS, vals):
                values[c].append(v)
            if not runs:
                continue
            role = vals[2]
            roles_count[role] += 1
            for c, v in zip(NEW_COLUMNS, vals):
                changes.append(Change(
                    record_id=rid, field=c, original="", final=v, agent=AGENT, origin="rule",
                    rule_id=f"RAWNESS-{c}", confidence=None,
                    justification="read-level provenance from rawness calls; source data unchanged",
                    source_row=pos,
                ))
            code = {"mixed": "RW01", "export": "RW02", "blocked": "RW03",
                    "undetermined": "RW04", "unaudited": "RW05"}.get(role)
            if code:
                cat, sev, descr, impact, rec = DIAG[code]
                diags.append(Diagnostic(
                    code=code, category=cat, field="Eager_Role", description=descr,
                    scientific_impact=impact, capability="deterministic_rule", recommendation=rec,
                    record_id=rid, source_row=pos, original_value=";".join(runs), severity=sev,
                ))
                if code in ("RW01", "RW04"):
                    suggestions.append({
                        "record_id": rid, "source_row": pos, "field": "Eager_Role",
                        "original": ";".join(runs), "proposed": None, "agent": AGENT,
                        "justification": descr, "status": "REVIEW_REQUIRED",
                    })
        for c in NEW_COLUMNS:
            out[c] = values[c]
        n_with = sum(roles_count.values())
        audited = n_with - roles_count.get("unaudited", 0)
        summary = {
            "records_with_runs": n_with,
            "records_audited": audited,
            "read_provenance_coverage": round(audited / n_with, 4) if n_with else None,
            "roles": dict(roles_count),
            "registry": self.registry.summary(),
        }
        return out, changes, diags, suggestions, summary

    def apply_to_result(self, result):
        """Anota um ``PipelineResult`` do GAIA no lugar (curated, changes, diagnósticos)."""

        schema = getattr(result, "operational_schema", None)
        id_col = getattr(schema, "id_column", None)
        src = result.curated
        if not any(c in src.columns for c in RUN_COLUMNS) and self.run_column not in src.columns:
            # O mapeamento pode ter descartado a coluna de runs: usa a tabela original alinhada.
            for frame in (result.mapped, result.original):
                cols = [c for c in RUN_COLUMNS if c in frame.columns] or (
                    [self.run_column] if self.run_column in frame.columns else [])
                if cols and len(frame) == len(src):
                    src = src.copy()
                    for c in cols:
                        src[c] = frame[c].values
                    break
        annotated, changes, diags, sugg, summary = self.annotate(src, id_col)
        for c in NEW_COLUMNS:
            result.curated[c] = annotated[c].values
        result.changes.extend(changes)
        result.suggestions.extend(sugg)
        report = result.diagnostics_after or {}
        report.setdefault("diagnostics", [])
        report["diagnostics"].extend(d.to_dict() for d in diags)
        summ = report.get("summary")
        if isinstance(summ, dict) and isinstance(summ.get("total_diagnostics"), int):
            summ["total_diagnostics"] += len(diags)
        result.diagnostics_after = report
        result.metadata["rawness"] = summary
        return summary


def severity_rank(role: str) -> int:
    return ROLE_SEVERITY.get(role, 1)

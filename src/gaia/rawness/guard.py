"""Guarda pré-eager: bloqueia a combinação de exportações mapeadas com leituras brutas.

O nf-core/eager 2.x funde as bibliotecas pelo ``Sample_Name`` (e as
lanes pelo ``Library_ID``). Se uma amostra junta um FASTQ que é na
verdade uma exportação de leituras mapeadas (R3/R4, ou um BAM) com
leituras brutas recém-baixadas (R0-R2), as estatísticas de conteúdo
endógeno, complexidade (preseq), duplicação, dano e contaminação da
amostra fundida ficam silenciosamente erradas.

Regras (código, severidade padrão):

G1 MIXED_RAW_AND_EXPORT   erro    amostra com entrada ``raw`` e ``export``
G2 EXPORT_ONLY            erro    amostra só com exportações (aviso com allow_exports)
G3 BLOCKED_INPUT          erro    SRA Lite, PMD-selected ou upload duplicado
G4 UNAUDITED_INPUT        aviso   arquivo sem chamada no registro
G5 UNDETERMINED_INPUT     aviso   chamada R?/R1?/NA
                                  (G4 e G5 viram erro se a amostra também tem entrada
                                  ``raw`` ou ``export``, pois a fusão pode misturar os
                                  dois tipos, mesmo com allow_exports; ou em strict)
G6 DUPLICATE_RUN          erro    o mesmo run/arquivo aparece em duas linhas
G7 MIXED_RAW_LEVELS       aviso   R0 junto de R1/R2 na mesma amostra (pisos diferentes)
G8 SPLIT_INDIVIDUAL       aviso   o mesmo indivíduo aparece em vários Sample_Name
                                  com papéis diferentes (um deles é exportação)

Saída: relatório (TSV/JSON/MD) e código de saída 0 (passa) ou 2 (bloqueia).
"""

from __future__ import annotations

import csv
import json

from collections import defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .registry import RawnessRegistry
from .scan import run_accession_from_name
from .tags import worst_role

EAGER_COLUMNS = [
    "Sample_Name", "Library_ID", "Lane", "Colour_Chemistry", "SeqType", "Organism",
    "Strandedness", "UDG_Treatment", "R1", "R2", "BAM",
]
NA = {"", "NA", "na", "null", "None"}


@dataclass
class GuardIssue:
    code: str
    severity: str           # ERROR | WARNING
    sample: str
    message: str
    inputs: list = field(default_factory=list)


@dataclass
class GuardInput:
    row: int
    sample: str
    library: str
    kind: str               # fastq | bam
    files: list
    run_accession: str
    level: str
    role: str
    tags: list
    evidence_source: str
    individual: str


@dataclass
class GuardReport:
    passed: bool
    issues: list
    inputs: list
    policy: dict

    def to_json(self) -> str:
        return json.dumps(
            {"passed": self.passed, "policy": self.policy,
             "issues": [asdict(i) for i in self.issues],
             "inputs": [asdict(i) for i in self.inputs]},
            indent=2, ensure_ascii=False,
        )


def read_eager_tsv(path: str | Path) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if rows:
        missing = [c for c in ("Sample_Name", "Library_ID", "R1", "BAM") if c not in rows[0]]
        if missing:
            raise ValueError(f"TSV do eager sem colunas obrigatórias: {missing}")
    return rows


def _classify_input(i: int, r: dict, registry: RawnessRegistry) -> GuardInput:
    bam = (r.get("BAM") or "").strip()
    files = [f for f in (r.get("R1"), r.get("R2")) if f and f.strip() not in NA]
    kind = "fastq"
    if bam and bam not in NA:
        kind = "bam"
        files = [bam]
    run = ""
    for f in files:
        run = run_accession_from_name(f)
        if run:
            break
    calls = [c for c in (registry.get(f) for f in files) if c]
    if not calls and run:
        c = registry.get(run)
        calls = [c] if c else []
    if calls:
        role = worst_role(c.eager_role for c in calls)
        call = next(c for c in calls if c.eager_role == role)
        level, tags, src, ind = call.level, list(call.tags), call.evidence_source, call.individual
        run = run or call.run_accession
    else:
        level, tags, src, ind = "", [], "", ""
        role = "unaudited"
    if kind == "bam" and role in ("raw", "unaudited", "undetermined"):
        # Entrada BAM no eager é tratada como já mapeada (o mapeamento é pulado).
        role = "export"
        tags = tags + ["BAM_INPUT"]
    return GuardInput(
        row=i + 2, sample=r.get("Sample_Name", ""), library=r.get("Library_ID", ""),
        kind=kind, files=files, run_accession=run, level=level, role=role, tags=tags,
        evidence_source=src, individual=ind,
    )


def check_eager_input(
    rows: list[dict],
    registry: RawnessRegistry,
    allow_exports: bool = False,
    strict: bool = False,
    individuals: dict | None = None,
) -> GuardReport:
    """Avalia um TSV do eager contra o registro de rawness."""

    inputs = [_classify_input(i, r, registry) for i, r in enumerate(rows)]
    issues: list[GuardIssue] = []
    by_sample = defaultdict(list)
    for gi in inputs:
        by_sample[gi.sample].append(gi)

    def desc(gi):
        ident = gi.run_accession or (Path(gi.files[0]).name if gi.files else "")
        return f"row {gi.row} {gi.library} {ident} [{gi.level or '-'}:{gi.role}]"

    for sample, items in by_sample.items():
        roles = {g.role for g in items}
        raw = [g for g in items if g.role == "raw"]
        exp = [g for g in items if g.role == "export"]
        # Sem classificação, o arquivo pode ser do outro tipo: não o fundir com brutos nem exportações.
        unclear = "ERROR" if strict or raw or exp else "WARNING"
        merged = (" It would be merged with raw reads and may be a mapped export." if raw else
                  " It would be merged with a mapped export and may be raw reads." if exp else "")
        if raw and exp:
            issues.append(GuardIssue(
                "G1_MIXED_RAW_AND_EXPORT", "ERROR", sample,
                f"{len(exp)} mapped/processed export(s) would be merged with {len(raw)} raw input(s); "
                "eager statistics for this sample (endogenous %, complexity, duplication, damage, "
                "contamination) would be invalid. Drop the exports or run them as a separate sample.",
                [desc(g) for g in exp + raw],
            ))
        elif exp and not raw and roles <= {"export"}:
            issues.append(GuardIssue(
                "G2_EXPORT_ONLY", "WARNING" if allow_exports else "ERROR", sample,
                "only mapped/processed exports: endogenous %, complexity and metagenomic screening "
                "are not interpretable; request raw reads or rerun with allow_exports.",
                [desc(g) for g in exp],
            ))
        for g in items:
            if g.role == "blocked":
                issues.append(GuardIssue(
                    "G3_BLOCKED_INPUT", "ERROR", sample,
                    "input carries a blocking tag: " + ",".join(
                        t for t in g.tags if t in ("SRA_LITE_QUALITIES", "PMD_SELECTED", "DUPLICATE_UPLOAD")),
                    [desc(g)],
                ))
            elif g.role == "unaudited":
                issues.append(GuardIssue(
                    "G4_UNAUDITED_INPUT", unclear, sample,
                    "no rawness call for this input; run the GAIA_RAWNESS module first." + merged,
                    [desc(g)],
                ))
            elif g.role == "undetermined":
                issues.append(GuardIssue(
                    "G5_UNDETERMINED_INPUT", unclear, sample,
                    f"rawness undetermined (level {g.level}); rerun with a bwa index "
                    "or give a prior call." + merged,
                    [desc(g)],
                ))
        levels = {g.level for g in raw}
        if "R0" in levels and levels & {"R1", "R2"}:
            issues.append(GuardIssue(
                "G7_MIXED_RAW_LEVELS", "WARNING", sample,
                "untrimmed and upstream-trimmed reads in one sample: read-length floors differ.",
                [desc(g) for g in raw],
            ))

    seen = defaultdict(list)
    for g in inputs:
        for k in {Path(f).name for f in g.files}:
            seen[k].append(g)
    for k, items in seen.items():
        if len(items) > 1:
            issues.append(GuardIssue(
                "G6_DUPLICATE_RUN", "ERROR", items[0].sample,
                f"file {k} listed {len(items)} times", [desc(g) for g in items],
            ))

    ind_map = individuals or {}
    by_ind = defaultdict(list)
    for g in inputs:
        ind = ind_map.get(g.run_accession) or g.individual
        if ind:
            by_ind[ind].append(g)
    for ind, items in by_ind.items():
        samples = {g.sample for g in items}
        roles = {g.role for g in items}
        if len(samples) > 1 and "export" in roles and "raw" in roles:
            issues.append(GuardIssue(
                "G8_SPLIT_INDIVIDUAL", "WARNING", ";".join(sorted(samples)),
                f"individual {ind} has raw and exported data under different Sample_Name values; "
                "do not merge their BAMs downstream.", [desc(g) for g in items],
            ))

    passed = not any(i.severity == "ERROR" for i in issues)
    return GuardReport(
        passed=passed, issues=issues, inputs=inputs,
        policy={"allow_exports": allow_exports, "strict": strict},
    )


def write_report(report: GuardReport, outdir: str | Path, prefix: str = "rawness_guard") -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    paths = {
        "json": out / f"{prefix}.json",
        "tsv": out / f"{prefix}_inputs.tsv",
        "issues": out / f"{prefix}_issues.tsv",
        "md": out / f"{prefix}.md",
    }
    paths["json"].write_text(report.to_json())
    with open(paths["tsv"], "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["row", "sample", "library", "kind", "run_accession", "level", "role", "tags",
                    "evidence_source", "files"])
        for g in report.inputs:
            w.writerow([g.row, g.sample, g.library, g.kind, g.run_accession, g.level, g.role,
                        ";".join(g.tags), g.evidence_source, ";".join(g.files)])
    with open(paths["issues"], "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["code", "severity", "sample", "message", "inputs"])
        for i in report.issues:
            w.writerow([i.code, i.severity, i.sample, i.message, " | ".join(i.inputs)])
    errs = [i for i in report.issues if i.severity == "ERROR"]
    warns = [i for i in report.issues if i.severity == "WARNING"]
    lines = [
        "# GAIA rawness guard (pre-eager)",
        "",
        f"**Result: {'PASS' if report.passed else 'STOP'}** — {len(report.inputs)} inputs, "
        f"{len(errs)} errors, {len(warns)} warnings. Policy: {report.policy}",
        "",
    ]
    for title, group in (("Errors", errs), ("Warnings", warns)):
        if group:
            lines += [f"## {title}", ""]
            for i in group:
                lines.append(f"- `{i.code}` **{i.sample}**: {i.message}")
                lines += [f"    - {x}" for x in i.inputs]
            lines.append("")
    paths["md"].write_text("\n".join(lines))
    return {k: str(v) for k, v in paths.items()}


def filter_eager_rows(rows: list[dict], report: GuardReport, keep_roles=("raw",)) -> list[dict]:
    """Linhas cujo papel está em ``keep_roles`` (para gerar um TSV limpo, se desejado)."""

    keep = {g.row for g in report.inputs if g.role in keep_roles}
    return [r for i, r in enumerate(rows) if i + 2 in keep]

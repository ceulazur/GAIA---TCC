"""Registro de chamadas prévias de rawness (revisões já feitas no adna_clinical).

Harmoniza, por ``run_accession``, os formatos existentes:

==============================  ============================================  =================
formato                          arquivo de exemplo                            evidência
==============================  ============================================  =================
``rawaudit``  (RULES_v1)         rawaudit_nf/validation/minotaur83_audit_...   rawaudit_head/full
``pilot_v0``                     rawness_audit_pilot/results/rawness_calls_v0  pilot_v0_full
``aadr_bam_audit``               validation/aadr_PRJEB106907_rawness_audit_..  aadr_bam_audit
``metadata_screen``              american_cohort_rawness_screen.tsv            metadata_screen
``gaia``  (saída deste pacote)   rawness_tags.tsv                              gaia_head_*
==============================  ============================================  =================

O formato é detectado pelas colunas. Quando há várias chamadas para o
mesmo run, vence a de maior ``EVIDENCE_RANK``; as demais ficam em
``RawnessRegistry.history`` para rastreabilidade.
"""

from __future__ import annotations

import csv
import re

from collections import defaultdict
from pathlib import Path

from .scan import RUN_RE, run_accession_from_name, mate_from_name
from .tags import (
    EVIDENCE_RANK,
    RawnessCall,
    eager_role,
    tags_for,
    worst_role,
    ROLE_SEVERITY,
)

csv.field_size_limit(10**8)


def _norm_run(value: str) -> str:
    m = RUN_RE.search(str(value or ""))
    return m.group(1) if m else str(value or "").strip()


def detect_format(columns) -> str:
    cols = set(columns)
    if {"run_accession", "rules_version", "eager_role"} <= cols:
        return "gaia"
    if {"tag", "level", "eager_ready", "mode"} <= cols:
        return "rawaudit"
    if {"tag", "level", "prior_class", "run"} <= cols:
        return "pilot_v0"
    if {"run_accession", "level", "content", "pmd_selected"} <= cols:
        return "aadr_bam_audit"
    if {"run_accession", "screen_class"} <= cols:
        return "metadata_screen"
    raise ValueError(f"formato de chamadas não reconhecido: {sorted(cols)[:12]}")


# ------------------------------------------------------------
# Conversores por formato
# ------------------------------------------------------------

def _from_rawaudit(r: dict, src: str) -> RawnessCall:
    level = r.get("level", "R?") or "R?"
    extra = []
    if "D_identical" in (r.get("duplicate_flags") or ""):
        extra.append("DUPLICATE_UPLOAD")
    tags = tags_for(level, r.get("modifiers"), r.get("flags"), r.get("transformer"), extra)
    if level == "R4" and "dedup_signature" in (r.get("evidence") or ""):
        tags.append("DEDUPLICATED")
    ev_src = "rawaudit_full" if r.get("mode") == "full" else "rawaudit_head"
    return RawnessCall(
        run_accession=_norm_run(r.get("run_accession") or r.get("library") or r.get("tag")),
        level=level, tags=tags, eager_role=eager_role(level, tags),
        transformer=r.get("transformer", ""), individual=r.get("sample", ""),
        evidence_source=ev_src, evidence_rank=EVIDENCE_RANK[ev_src], source_file=src,
        evidence=r.get("evidence", ""), advice=r.get("eager_advice", ""), rules_version="v1",
    )


def _from_pilot(r: dict, src: str) -> RawnessCall:
    level = r.get("level", "R?") or "R?"
    flags = (r.get("flags") or "").replace("A_SRA_Lite;", "A_SRA_Lite_qualities;")
    if flags.endswith("A_SRA_Lite"):
        flags += "_qualities"
    tags = tags_for(level, "", flags, r.get("transformer"))
    if "dedup_signature" in (r.get("evidence") or "") and level == "R4":
        tags.append("DEDUPLICATED")
    try:
        merged = float(r.get("merged_frac") or 0) > 0.01
    except ValueError:
        merged = False
    if merged:
        tags.append("MERGED_READS")
    return RawnessCall(
        run_accession=_norm_run(r.get("run")), level=level, tags=list(dict.fromkeys(tags)),
        eager_role=eager_role(level, tags), transformer=r.get("transformer", ""),
        individual=r.get("individual", ""), study=r.get("study", ""),
        mate=mate_from_name(r.get("tag", "") + ".fastq.gz") or ("1" if str(r.get("run", "")).endswith("_1") else ("2" if str(r.get("run", "")).endswith("_2") else "")),
        evidence_source="pilot_v0_full", evidence_rank=EVIDENCE_RANK["pilot_v0_full"], source_file=src,
        evidence=r.get("evidence", ""), rules_version="v0",
    )


def _from_aadr(r: dict, src: str) -> RawnessCall:
    raw_level = r.get("level", "") or ""
    tags = []
    if raw_level.startswith("R4"):
        level = "R4"
    elif raw_level.startswith("R3"):
        level = "R3"
    elif raw_level.startswith("R2_trimmed"):
        level = "R2"
        tags.append("UNALIGNED_READS_KEPT")
    else:
        level = "R?"
    if "+dedup" in raw_level:
        tags.append("DEDUPLICATED")
    if "merged" in raw_level or str(r.get("merged_inferred", "")).startswith("1"):
        tags.append("MERGED_READS")
    if str(r.get("pmd_selected", "")).lower() in ("true", "1"):
        tags.append("PMD_SELECTED")
    tags = tags_for(level, "", "A_submitted_BAM", "archive" if level in ("R3", "R4") else "", tags)
    return RawnessCall(
        run_accession=_norm_run(r.get("run_accession")), level=level, tags=tags,
        eager_role=eager_role(level, tags), transformer="submitter_bam",
        individual=r.get("sample_alias", ""), evidence_source="aadr_bam_audit",
        evidence_rank=EVIDENCE_RANK["aadr_bam_audit"], source_file=src,
        evidence=f"aadr_level={raw_level};content={r.get('content', '')}", rules_version="aadr_bam",
    )


SCREEN_MAP = {
    "0_modern_reference_panel": ("NA", ["MODERN_REFERENCE"]),
    "1_FASTQ_submitted": ("R?", ["SUBMITTED_FASTQ"]),
    "2?_ambiguous_1_to_2_alignments_per_spot": ("R?", ["SUBMITTED_BAM"]),
    "2_BAM_keeps_unaligned_reads": ("R?", ["SUBMITTED_BAM", "UNALIGNED_READS_KEPT"]),
    "3_mapped_only_export": ("R3", ["SUBMITTED_BAM"]),
    "4_BAM_undetermined": ("R?", ["SUBMITTED_BAM"]),
    "5_unknown_format": ("R?", []),
}


def _from_screen(r: dict, src: str) -> RawnessCall:
    cls = r.get("screen_class", "")
    level, extra = SCREEN_MAP.get(cls, ("R?", []))
    flags = "A_submitted_BAM" if "SUBMITTED_BAM" in extra else ""
    if r.get("filename_tokens"):
        flags += ";name:" + r["filename_tokens"]
    tags = tags_for(level, "", flags, "archive" if level == "R3" else "", extra)
    return RawnessCall(
        run_accession=_norm_run(r.get("run_accession")), level=level, tags=tags,
        eager_role=eager_role(level, tags), individual=r.get("individual", ""),
        study=r.get("study_accession", ""), evidence_source="metadata_screen",
        evidence_rank=EVIDENCE_RANK["metadata_screen"], source_file=src,
        evidence=f"screen_class={cls}", rules_version="metadata_screen",
    )


def _from_gaia(r: dict, src: str) -> RawnessCall:
    tags = [t for t in (r.get("tags") or "").split(";") if t]
    rank = r.get("evidence_rank") or EVIDENCE_RANK.get(r.get("evidence_source", ""), 2)
    return RawnessCall(
        run_accession=_norm_run(r.get("run_accession")), level=r.get("level", "R?"), tags=tags,
        eager_role=r.get("eager_role") or eager_role(r.get("level", "R?"), tags),
        transformer=r.get("transformer", ""), individual=r.get("individual", ""),
        study=r.get("study", ""), path=r.get("path", ""), mate=r.get("mate", ""),
        evidence_source=r.get("evidence_source", "gaia_head_scan"), evidence_rank=int(float(rank)),
        source_file=src, evidence=r.get("evidence", ""), advice=r.get("advice", ""),
        rules_version=r.get("rules_version", ""),
    )


CONVERTERS = {
    "rawaudit": _from_rawaudit,
    "pilot_v0": _from_pilot,
    "aadr_bam_audit": _from_aadr,
    "metadata_screen": _from_screen,
    "gaia": _from_gaia,
}


# ------------------------------------------------------------
# Registro
# ------------------------------------------------------------

class RawnessRegistry:
    """Melhor chamada conhecida por run, com histórico de todas as fontes."""

    def __init__(self):
        self.calls: dict[str, RawnessCall] = {}
        self.history: dict[str, list[RawnessCall]] = defaultdict(list)
        self.by_path: dict[str, RawnessCall] = {}
        self.sources: list[dict] = []

    # -- carga --------------------------------------------------
    def add(self, call: RawnessCall) -> None:
        if not call.run_accession and not call.path:
            return
        key = call.run_accession or call.path
        self.history[key].append(call)
        if call.path:
            self.by_path[str(Path(call.path).name)] = call
        cur = self.calls.get(key)
        if cur is None or call.evidence_rank > cur.evidence_rank:
            self.calls[key] = call
        elif call.evidence_rank == cur.evidence_rank:
            # Mesma força (ex.: mates _1/_2): mantém o papel mais restritivo.
            if ROLE_SEVERITY.get(call.eager_role, 1) > ROLE_SEVERITY.get(cur.eager_role, 1):
                self.calls[key] = call

    def load(self, path: str | Path, fmt: str | None = None) -> int:
        path = Path(path)
        with open(path, newline="") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            first = sample.splitlines()[0] if sample.strip() else ""
            if not first:
                self.sources.append({"file": str(path), "format": "empty", "rows": 0})
                return 0
            delim = "," if path.suffix == ".csv" or ("\t" not in first) else "\t"
            reader = csv.DictReader(fh, delimiter=delim)
            fmt = fmt or detect_format(reader.fieldnames or [])
            conv = CONVERTERS[fmt]
            n = 0
            for r in reader:
                call = conv(r, str(path))
                if call.run_accession or call.path:
                    self.add(call)
                    n += 1
        self.sources.append({"file": str(path), "format": fmt, "rows": n})
        return n

    def load_pilot_duplicates(self, path: str | Path) -> int:
        """Marca DUPLICATE_UPLOAD a partir de duplicate_pairs_v0.tsv (coluna D_v1)."""

        n = 0
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if str(r.get("D_v1", "")) != "True":
                    continue
                for side in ("a", "b"):
                    run = run_accession_from_name(r[side])
                    call = self.calls.get(run)
                    if call and "DUPLICATE_UPLOAD" not in call.tags:
                        call.tags.append("DUPLICATE_UPLOAD")
                        call.eager_role = eager_role(call.level, call.tags)
                        n += 1
        return n

    # -- consulta -----------------------------------------------
    def get(self, run_or_path: str) -> RawnessCall | None:
        name = Path(str(run_or_path)).name
        by_file = self.by_path.get(name)
        run = run_accession_from_name(run_or_path) or _norm_run(run_or_path)
        by_run = self.calls.get(run)
        if by_file is None or by_run is None:
            return by_file or by_run
        # A chamada mais forte vence; empate -> papel mais restritivo, depois a do arquivo.
        if by_run.evidence_rank != by_file.evidence_rank:
            return by_run if by_run.evidence_rank > by_file.evidence_rank else by_file
        if ROLE_SEVERITY.get(by_run.eager_role, 1) > ROLE_SEVERITY.get(by_file.eager_role, 1):
            return by_run
        return by_file

    def lookup_many(self, value: str) -> list[RawnessCall]:
        """Aceita vários runs separados por ';' ou ',' (campo de metadados)."""

        out = []
        for tok in re.split(r"[;,\s]+", str(value or "")):
            if tok:
                c = self.get(tok)
                if c:
                    out.append(c)
        return out

    def summary(self) -> dict:
        from collections import Counter

        return {
            "runs": len(self.calls),
            "levels": dict(Counter(c.level for c in self.calls.values())),
            "roles": dict(Counter(c.eager_role for c in self.calls.values())),
            "evidence": dict(Counter(c.evidence_source for c in self.calls.values())),
            "sources": self.sources,
        }

    def __len__(self):
        return len(self.calls)

    def __contains__(self, run):
        return self.get(run) is not None


def aggregate_role(calls) -> str:
    return worst_role(c.eager_role for c in calls)

"""Identifica e marca um FASTQ: registro prévio -> leitura do início -> amostra mapeada -> regras.

``tag_file`` devolve um ``RawnessCall`` (formato ``gaia`` do registro).
Ordem de decisão:

1. se o run já tem chamada no registro com evidência >= ``min_prior_rank``
   (por padrão, leitura do arquivo com mapeamento), reutiliza-a;
2. caso contrário, lê o início do arquivo (``scan``), mapeia a amostra
   com ``bwa aln`` se houver ``bwa_index`` e aplica ``rules.classify``;
3. a chamada nova é comparada à prévia; divergências ficam em ``evidence``.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile

from pathlib import Path

from .fullscan import scan_full
from .markers import sam_markers
from .registry import RawnessRegistry
from .rules import classify
from .scan import (
    TRUSEQ13,
    individual_from_name,
    mate_from_name,
    run_accession_from_name,
    scan_fastq,
)
from .tags import EVIDENCE_RANK, RawnessCall, eager_role, tags_for


def clip_sample(sample, minlen: int = 25):
    """Corta o adaptador TruSeq; leituras curtas viram N (contam como não mapeadas)."""

    out = []
    for name, s, q in sample:
        k = s.find(TRUSEQ13)
        if k >= 0:
            s, q = s[:k], q[:k]
        if len(s) < minlen:
            s, q = "N" * minlen, "!" * minlen
        out.append((name, s, q))
    return out


def map_sample(sample, bwa_index: str, threads: int = 2) -> list[str]:
    """``bwa aln -l 32 -n 0.01 -o 2`` + ``samse``; devolve linhas SAM."""

    if not shutil.which("bwa"):
        raise RuntimeError("bwa not found on PATH")
    with tempfile.TemporaryDirectory(prefix="gaia_rawness_") as tmp:
        fq = Path(tmp) / "clip.fq"
        sai = Path(tmp) / "s.sai"
        with open(fq, "w") as fh:
            for name, s, q in clip_sample(sample):
                fh.write(f"@{name}\n{s}\n+\n{q}\n")
        with open(sai, "wb") as fh:
            subprocess.run(
                ["bwa", "aln", "-t", str(threads), "-l", "32", "-n", "0.01", "-o", "2", bwa_index, str(fq)],
                stdout=fh, stderr=subprocess.DEVNULL, check=True,
            )
        res = subprocess.run(
            ["bwa", "samse", bwa_index, str(sai), str(fq)],
            capture_output=True, text=True, check=True,
        )
        return res.stdout.splitlines()


def call_from_row(row: dict, path: str, individual: str = "", study: str = "",
                  mapped: bool = False, full: bool = False) -> RawnessCall:
    level = row["level"]
    tags = tags_for(level, row.get("modifiers"), row.get("flags"), row.get("transformer"))
    src = f"gaia_{'full' if full else 'head'}_{'mapped' if mapped else 'scan'}"
    if level == "R4" and "dedup_signature" in (row.get("evidence") or ""):
        tags.append("DEDUPLICATED")
    return RawnessCall(
        run_accession=row.get("run_accession") or run_accession_from_name(path),
        level=level, tags=tags, eager_role=eager_role(level, tags),
        transformer=row.get("transformer", ""), individual=individual, study=study,
        path=str(path), mate=mate_from_name(path), evidence_source=src,
        evidence_rank=EVIDENCE_RANK[src], evidence=row.get("evidence", ""),
        advice=row.get("eager_advice", ""), rules_version=row.get("rules_version", ""),
    )


def tag_file(
    path: str,
    registry: RawnessRegistry | None = None,
    bwa_index: str | None = None,
    max_reads: int = 20000,
    threads: int = 2,
    min_prior_rank: int = 3,
    udg: str = "unknown",
    tier0: dict | None = None,
    individual: str = "",
    study: str = "",
    rescan: bool = False,
    rules: dict | None = None,
    targets: dict | None = None,
    full: bool = False,
    scan_dir: str | None = None,
) -> tuple[RawnessCall, dict | None]:
    """Marca um arquivo. Devolve (chamada, linha completa do classificador ou None).

    ``full=True`` lê o arquivo local inteiro (``fullscan``) em vez do início; ``scan_dir``
    guarda o resultado, que é reaproveitado enquanto o arquivo não mudar.
    """

    run = run_accession_from_name(path)
    individual = individual or individual_from_name(path)
    if not study:
        parent = Path(str(path)).parent.name
        study = parent if parent.startswith(("PRJ", "ERP", "SRP")) else ""
    prior = registry.get(run) if (registry is not None and run) else None
    if prior is not None and prior.evidence_rank >= min_prior_rank and not rescan:
        call = RawnessCall(**{**prior.__dict__})
        call.tags = list(prior.tags)
        call.path = str(path)
        call.mate = mate_from_name(path) or prior.mate
        call.individual = prior.individual or individual
        call.study = prior.study or study
        return call, None

    res = scan_full(path, scan_dir, reservoir=max_reads) if full else scan_fastq(path, max_reads=max_reads)
    markers = None
    if bwa_index:
        markers = sam_markers(map_sample(res.sample, bwa_index, threads), targets)
    t0 = dict(tier0 or {})
    t0.setdefault("run_accession", run)
    row = classify(res.stats, res.lenhist, res.qualhist, markers=markers, tier0=t0,
                   mode="full" if full else "head", udg=udg, tag=Path(str(path)).name, sample=individual, library=run, rules=rules)
    row["bytes_read"] = res.bytes_read
    # Evidência extra para o Consistency Auditor (não entra em RULES_v1).
    row["n_per_read"] = round(res.stats.get("N_bases", 0) / max(1, res.stats["reads"]), 4)
    for k in ("ct_5p1_sites", "ct_5p2_sites", "mt_share", "target_reads", "on_target_share"):
        row[k] = (markers or {}).get(k, "")
    call = call_from_row(row, str(path), individual, study, mapped=markers is not None, full=full)
    if prior is not None:
        same = prior.eager_role == call.eager_role
        call.evidence += (f";prior={prior.evidence_source}:{prior.level}:{prior.eager_role}"
                          f";prior_agrees={same}")
        if prior.evidence_rank > call.evidence_rank or (not same and prior.eager_role in ("export", "blocked")):
            # Evidência prévia mais forte (ou mais restritiva) prevalece.
            call.level, call.tags, call.eager_role = prior.level, list(prior.tags), prior.eager_role
            call.evidence_source, call.evidence_rank = prior.evidence_source, prior.evidence_rank
    return call, row

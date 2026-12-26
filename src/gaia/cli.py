"""The ``gaia`` command: one pipeline for metadata and reads.

    gaia curate --table X.janno --runs Y.ssf --out folder [--obo uberon-basic.obo] [--llm llamacpp]

Without ``--bwa-index`` the audit settles fewer runs: those that need a mapped
sample stay ``R?`` and go to the review list.
"""

from __future__ import annotations

import argparse
import sys

from datetime import datetime, timezone
from pathlib import Path

from dotenv import load_dotenv

from .joint import read_run_list, run_joint, write_joint
from .llm import LLM
from .mapping import load_vocabulary
from .ontology import load_obo
from .pipeline import CONDITIONS
from .rawness.consistency import read_details
from .rawness.markers import read_targets
from .rawness.planner import FULL_SCAN
from .rawness.scout import ArchiveScout
from .schema import load_schema

CONFIG = Path(__file__).resolve().parents[2] / "config"        # editable install (pip install -e .)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="gaia", description="GAIA: curation of ancient DNA metadata and reads")
    c = p.add_subparsers(dest="cmd", required=True).add_parser(
        "curate", help="metadata, linking, read audit and label checks in one run")
    a = c.add_argument
    a("--table", required=True, type=Path, help="table of individuals (.janno, TSV, CSV, spreadsheet)")
    a("--runs", type=Path, help="run list: .ssf/TSV with run_accession, or one run per line")
    a("--study", action="append", default=[], help="add every public run of the study (repeatable)")
    a("--out", required=True, type=Path, help="new folder for the results")
    a("--id-column", default="", help="column of the individual (default: detected by name)")
    a("--aggregate-only", action="append", default=[], metavar="STUDY",
      help="study that may appear only as counts by level, with no row per individual (repeatable)")
    a("--fastq", nargs="*", default=[], help="FASTQ files already downloaded; the head of the others is read over the network")
    a("--max-tier", type=int, choices=(0, 2), default=2, help="0 = archive records only")
    a("--full-scan", choices=FULL_SCAN, default="never",
      help="read whole local files (--fastq): those the head leaves undecided, or always")
    a("--scan-dir", type=Path, help="keep full scans here, reuse them, and look for the same reads in two runs")
    a("--bwa-index", help="bwa index of the human genome, to map a sample of each run")
    a("--targets", type=Path, help="1240k sites (.snp/.bed), to check capture labels")
    a("--threads", type=int, default=4)
    a("--parallel", type=int, choices=(1, 2, 3), default=2,
      help="runs read at the same time; ENA refuses more than a few connections")
    a("--max-reads", type=int, default=20000)
    a("--prior", action="append", default=[], type=Path, help="rawness calls already made (repeatable)")
    a("--prior-dups", action="append", default=[], type=Path)
    a("--details", action="append", default=[], type=Path, help="--details table from 'gaia-rawness tag'")
    a("--obo", type=Path, help="uberon-basic.obo; without it there is no ontology step")
    a("--llm", choices=("none", "gemini", "ollama", "llamacpp"), default="none")
    a("--ontology-mapper", choices=("revised", "original"), default="revised")
    a("--config", type=Path, default=CONFIG / "fields_joint.yaml")
    a("--vocabulary", type=Path, default=CONFIG / "vocabulary.yaml")
    a("--llm-cache", type=Path, default=Path("cache/llm"))
    a("--cache-dir", type=Path, help="cache of the public archive records")
    a("--offline", action="store_true", help="use only cached records (remote FASTQ files are still read)")
    a("--license", default="", help="licence stated by the source")
    return p


def curate(a) -> dict:
    needed = [a.table, a.runs, a.targets, a.obo, a.config, a.vocabulary, *a.prior, *a.prior_dups, *a.details,
              *map(Path, a.fastq)]
    for path in filter(None, needed):
        if not path.is_file():
            raise FileNotFoundError(f"file not found: {path}")
    if not a.runs and not a.study:
        raise ValueError("give --runs or --study")
    if a.out.exists() and (not a.out.is_dir() or any(a.out.iterdir())):
        raise ValueError(f"{a.out} already exists and is not an empty folder")
    load_dotenv()
    scout = ArchiveScout(cache_dir=a.cache_dir, offline=a.offline)
    runs = read_run_list(a.runs) if a.runs else {}
    for study in a.study:
        for run in scout.study_runs(study):
            runs.setdefault(run, {"run_accession": run, "study_accession": study})
    schema = load_schema(a.config)
    onto = load_obo(a.obo) if a.obo else None
    llm = LLM(backend=a.llm, cache_dir=a.llm_cache, min_interval=None if a.llm == "gemini" else 0) \
        if a.llm != "none" else None
    if llm and not llm.model:
        raise ValueError(f"set the {a.llm} model in the .env file")
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    res = run_joint(
        a.table, runs, schema, scout, onto=onto, llm=llm, vocabulary=load_vocabulary(a.vocabulary),
        id_column=a.id_column, files=a.fastq, prior=a.prior, prior_dups=a.prior_dups,
        details=read_details(a.details), targets=read_targets(a.targets) if a.targets else None,
        bwa_index=a.bwa_index, threads=a.threads, max_reads=a.max_reads, max_tier=a.max_tier, workers=a.parallel,
        full_scan=a.full_scan, scan_dir=a.scan_dir,
        aggregate_only=a.aggregate_only, cfg=CONDITIONS["B2" if a.ontology_mapper == "revised" else "B2O"],
        progress=lambda m: print(f"[gaia] {m}", file=sys.stderr, flush=True),
    )
    meta = {"started_at": started, "table": str(a.table), "runs_file": str(a.runs or ""), "studies": a.study,
            "max_tier": a.max_tier, "full_scan": a.full_scan, "bwa_index": a.bwa_index, "targets": str(a.targets or ""),
            "ontology": str(a.obo or ""), "llm_backend": a.llm, "model": llm.model if llm else None,
            "ontology_mapper": a.ontology_mapper, "config": str(a.config)}
    write_joint(a.out, res, schema, onto=onto, license_declared=a.license, meta=meta)
    print((a.out / "report.md").read_text(encoding="utf-8"))
    return res.summary


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        curate(args)
    except (OSError, RuntimeError, ValueError) as e:
        print(f"gaia: error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

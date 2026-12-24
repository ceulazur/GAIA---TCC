"""Comando ``gaia``: o pipeline único de metadados e leituras.

    gaia curate --table X.janno --runs Y.ssf --out pasta [--obo uberon-basic.obo] [--llm llamacpp]

Sem ``--bwa-index`` a auditoria decide menos runs: os que dependem de
mapear uma amostra ficam ``R?`` e vão para a lista de revisão.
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
from .rawness.scout import ArchiveScout
from .schema import load_schema

CONFIG = Path(__file__).resolve().parents[2] / "config"        # instalação editável (pip install -e .)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="gaia", description="GAIA: curadoria de metadados e leituras de DNA antigo")
    c = p.add_subparsers(dest="cmd", required=True).add_parser(
        "curate", help="metadados, ligação, auditoria das leituras e conferência de rótulos, em uma execução")
    a = c.add_argument
    a("--table", required=True, type=Path, help="tabela de indivíduos (.janno, TSV, CSV, planilha)")
    a("--runs", type=Path, help="lista de runs: .ssf/TSV com run_accession, ou um run por linha")
    a("--study", action="append", default=[], help="inclui todos os runs públicos do estudo (repetível)")
    a("--out", required=True, type=Path, help="pasta nova para os resultados")
    a("--id-column", default="", help="coluna do indivíduo (padrão: detecção pelo nome)")
    a("--aggregate-only", action="append", default=[], metavar="ESTUDO",
      help="estudo que só pode aparecer como contagem por nível, sem nenhuma linha por indivíduo (repetível)")
    a("--fastq", nargs="*", default=[], help="FASTQ já baixados; os demais são lidos em parte pela rede")
    a("--max-tier", type=int, choices=(0, 2), default=2, help="0 = só registros do arquivo público")
    a("--bwa-index", help="índice bwa do genoma humano, para mapear uma amostra de cada run")
    a("--targets", type=Path, help="sítios 1240k (.snp/.bed), para conferir captura")
    a("--threads", type=int, default=4)
    a("--parallel", type=int, choices=(1, 2, 3), default=2,
      help="runs lidos ao mesmo tempo; o ENA recusa mais do que umas poucas conexões")
    a("--max-reads", type=int, default=20000)
    a("--prior", action="append", default=[], type=Path, help="chamadas de rawness já feitas (repetível)")
    a("--prior-dups", action="append", default=[], type=Path)
    a("--details", action="append", default=[], type=Path, help="tabela --details de 'gaia-rawness tag'")
    a("--obo", type=Path, help="uberon-basic.obo; sem ele não há etapa ontológica")
    a("--llm", choices=("none", "gemini", "ollama", "llamacpp"), default="none")
    a("--ontology-mapper", choices=("revised", "original"), default="revised")
    a("--config", type=Path, default=CONFIG / "fields_joint.yaml")
    a("--vocabulary", type=Path, default=CONFIG / "vocabulary.yaml")
    a("--llm-cache", type=Path, default=Path("cache/llm"))
    a("--cache-dir", type=Path, help="cache dos registros do arquivo público")
    a("--offline", action="store_true", help="usa só registros em cache (não impede a leitura de FASTQ remotos)")
    a("--license", default="", help="licença declarada na fonte")
    return p


def curate(a) -> dict:
    needed = [a.table, a.runs, a.targets, a.obo, a.config, a.vocabulary, *a.prior, *a.prior_dups, *a.details,
              *map(Path, a.fastq)]
    for path in filter(None, needed):
        if not path.is_file():
            raise FileNotFoundError(f"arquivo não encontrado: {path}")
    if not a.runs and not a.study:
        raise ValueError("informe --runs ou --study")
    if a.out.exists() and (not a.out.is_dir() or any(a.out.iterdir())):
        raise ValueError(f"{a.out} já existe e não é uma pasta vazia")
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
        raise ValueError(f"configure o modelo de {a.llm} no arquivo .env")
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    res = run_joint(
        a.table, runs, schema, scout, onto=onto, llm=llm, vocabulary=load_vocabulary(a.vocabulary),
        id_column=a.id_column, files=a.fastq, prior=a.prior, prior_dups=a.prior_dups,
        details=read_details(a.details), targets=read_targets(a.targets) if a.targets else None,
        bwa_index=a.bwa_index, threads=a.threads, max_reads=a.max_reads, max_tier=a.max_tier, workers=a.parallel,
        aggregate_only=a.aggregate_only, cfg=CONDITIONS["B2" if a.ontology_mapper == "revised" else "B2O"],
        progress=lambda m: print(f"[gaia] {m}", file=sys.stderr, flush=True),
    )
    meta = {"started_at": started, "table": str(a.table), "runs_file": str(a.runs or ""), "studies": a.study,
            "max_tier": a.max_tier, "bwa_index": a.bwa_index, "targets": str(a.targets or ""),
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
        print(f"gaia: erro: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

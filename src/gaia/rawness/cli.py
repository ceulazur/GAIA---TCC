"""CLI: ``python -m gaia.rawness <comando>`` (ou ``gaia-rawness``).

Comandos
--------
scout     consulta ENA/SRA por run (com cache) -> archive_records.tsv
plan      escala cada run só até o nível se resolver -> rawness_tags.tsv + rawness_plan.tsv
link      liga runs aos indivíduos de uma tabela -> links.tsv (usável em guard --individuals)
scan      lê o início de um FASTQ e escreve stats/lenhist/qualhist/sample (formato fqscan)
markers   calcula marcadores de ordem/mapeamento/dano de um SAM da amostra
classify  aplica RULES_v1 a stats/lenhist/qualhist[/markers][/tier0]
tag       marca arquivos (registro prévio + scan + mapeamento opcional) -> rawness_tags.tsv
check     compara rótulos (UDG, captura, layout, FASTQ) com as leituras -> consistency.tsv
guard     verifica um TSV do nf-core/eager; sai com código 2 se a combinação for proibida
registry  resume as chamadas prévias carregadas

Exemplo (fluxo completo, sem Nextflow):

    python -m gaia.rawness tag --prior PRIOR.tsv --bwa-index hs37d5.fa \\
        --out rawness_tags.tsv raw/PRJEB37726/*.fastq.gz
    python -m gaia.rawness guard --eager-tsv eager_input.tsv --calls rawness_tags.tsv \\
        --prior PRIOR.tsv --outdir guard/
"""

from __future__ import annotations

import argparse
import csv
import json
import sys

from pathlib import Path

from . import TAGGER_VERSION
from .consistency import (ConsistencyAuditor, claims_by_run, claims_from_eager, load_config, read_details,
                          summarize as summarize_findings, write_findings)
from .guard import check_eager_input, filter_eager_rows, read_eager_tsv, write_report, EAGER_COLUMNS
from .markers import read_targets, sam_markers, write_markers
from .registry import RawnessRegistry
from .linker import Linker, id_column_of, read_individuals, read_links, read_table, summarize as summarize_links, write_links
from .planner import PLAN_COLUMNS, Planner, Target, summarize, targets_from_files
from .rules import classify, load_rules
from .scan import read_hist, read_kv, run_accession_from_name, scan_fastq
from .scout import ArchiveScout, read_records, write_records
from .tagger import tag_file

GAIA_COLUMNS = [
    "run_accession", "level", "tags", "eager_role", "transformer", "individual", "study", "path",
    "mate", "evidence_source", "evidence_rank", "source_file", "evidence", "advice", "rules_version",
]


def _registry(paths, dups=None) -> RawnessRegistry:
    reg = RawnessRegistry()
    for p in paths or []:
        reg.load(p)
    for p in dups or []:
        reg.load_pilot_duplicates(p)
    return reg


def write_calls(calls, out) -> None:
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=GAIA_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for c in calls:
            w.writerow(c.to_row())


def cmd_scan(a):
    res = scan_fastq(a.fastq, max_reads=a.max_reads, head_bytes=a.head_bytes)
    res.write(a.prefix)
    print(json.dumps({k: res.stats[k] for k in ("reads", "min_len", "max_len", "adapter_truseq13")}))


def cmd_markers(a):
    with open(a.sam) as fh:
        write_markers(sam_markers(fh, read_targets(a.targets) if a.targets else None), f"{a.prefix}.markers.tsv")


def cmd_classify(a):
    row = classify(read_kv(a.stats), read_hist(a.lenhist), read_hist(a.qualhist),
                   markers=read_kv(a.markers) or None, tier0=read_kv(a.tier0),
                   mode=a.mode, udg=a.udg, tag=a.tag, sample=a.sample, library=a.library,
                   rules=load_rules(a.rules))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row), delimiter="\t")
        w.writeheader()
        w.writerow(row)


def cmd_tag(a):
    reg = _registry(a.prior, a.prior_dups)
    records = read_records(a.tier0) if a.tier0 else {}
    rules = load_rules(a.rules)
    targets = read_targets(a.targets) if a.targets else None
    calls, rows = [], []
    for f in a.files:
        call, row = tag_file(f, registry=reg, bwa_index=a.bwa_index, max_reads=a.max_reads,
                             threads=a.threads, udg=a.udg, rescan=a.rescan,
                             individual=a.individual or "", study=a.study or "",
                             tier0=records.get(run_accession_from_name(f)), rules=rules,
                             targets=targets)
        calls.append(call)
        if row:
            rows.append(row)
        print(f"[gaia-rawness] {Path(f).name}\t{call.level}\t{call.eager_role}\t{';'.join(call.tags)}"
              f"\t{call.evidence_source}", file=sys.stderr)
    write_calls(calls, a.out)
    if a.details and rows:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(a.details, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(rows)


def _scout(a):
    return ArchiveScout(cache_dir=a.cache_dir or None, offline=a.offline, refresh=a.refresh)


def _read_runs(path) -> list[Target]:
    """Lista de runs: um por linha, ou TSV com run_accession [individual] [udg]."""

    with open(path, newline="") as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    if lines and "run_accession" in lines[0].split("\t"):
        rows = csv.DictReader(lines, delimiter="\t")
        return [Target(run=r["run_accession"].strip(), individual=r.get("individual") or "",
                       udg=r.get("udg") or "unknown") for r in rows if r["run_accession"].strip()]
    return [Target(run=ln.split()[0]) for ln in lines]


def cmd_scout(a):
    runs = a.accessions + ([t.run for t in _read_runs(a.runs)] if a.runs else [])
    if not runs:
        raise ValueError("informe runs ou --runs ARQUIVO")
    scout = _scout(a)
    recs = scout.lookup(runs)
    write_records(recs.values(), a.out)
    bad = [r for r, v in recs.items() if "error" in v["ena_status"] + v["sra_status"]]
    print(json.dumps({"runs": len(recs), "unavailable": len(bad), **scout.stats}), file=sys.stderr)


def cmd_link(a):
    people = read_individuals(a.table, a.id_column, a.alias_column, a.study_column)
    scout = _scout(a)
    records = list(read_records(a.records).values()) if a.records else []
    runs = [t.run for t in _read_runs(a.runs)] if a.runs else []
    for study in a.study:
        runs += scout.study_runs(study)
    if runs:
        records += scout.lookup(runs).values()
    if not records:
        raise ValueError("informe --records, --runs ou --study")
    llm = None
    if a.llm:
        from ..llm import LLM
        llm = LLM(backend=a.llm)
    linker = Linker(people, llm=llm)
    links = linker.link(records)
    write_links(links, a.out)
    print(json.dumps({"individuals": len(people), **summarize_links(links)}, indent=2), file=sys.stderr)
    if linker.llm_errors:
        print(f"[gaia-rawness link] modelo indisponível em {len(linker.llm_errors)} lote(s): "
              f"{linker.llm_errors[0]}", file=sys.stderr)


def cmd_plan(a):
    targets = targets_from_files(a.files)
    have = {t.run for t in targets if t.run}
    for t in _read_runs(a.runs) if a.runs else []:
        if t.run not in have:
            have.add(t.run)
            targets.append(t)
    if not targets:
        raise ValueError("informe arquivos ou --runs ARQUIVO")
    scout = _scout(a)
    planner = Planner(registry=_registry(a.prior, a.prior_dups), scout=scout, rules=load_rules(a.rules),
                      bwa_index=a.bwa_index, threads=a.threads, max_reads=a.max_reads,
                      max_tier=a.max_tier, rescan=a.rescan)
    calls, plan = planner.run(targets)
    if a.settled_only:
        done = {e.run_accession for e in plan if e.settled}
        calls = [c for c in calls if c.run_accession in done]
    write_calls(calls, a.out)
    Path(a.plan_out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.plan_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=PLAN_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(e.to_row() for e in plan)
    if a.records_out:
        write_records(planner.records.values(), a.records_out)
    print(json.dumps({**summarize(plan), "scout": scout.stats}, indent=2), file=sys.stderr)


def cmd_check(a):
    details = read_details(a.details)
    reg = _registry((a.prior or []) + (a.calls or []), a.prior_dups)
    for path in a.details:                       # audit_summary.tsv também traz o nível
        if not a.calls and not a.prior:
            reg.load(path)
    records = read_records(a.records) if a.records else {}
    claims: dict = {}
    if a.table:
        rows = read_table(a.table)
        claims = claims_by_run(rows, a.id_column or id_column_of(rows), read_links(a.links) if a.links else None,
                               a.run_column or None)
        if not claims:
            raise ValueError("a tabela não cita runs: use --links (comando link) ou --run-column")
    if a.eager_tsv:
        for run, found in claims_from_eager(read_eager_tsv(a.eager_tsv)).items():
            claims[run] = claims.get(run, []) + found
    if not (claims or records or details):
        raise ValueError("informe --details, --records, --table ou --eager-tsv")
    findings = ConsistencyAuditor(reg, details, records, load_config(a.config)).audit(claims)
    write_findings(findings, a.out)
    print(json.dumps(summarize_findings(findings), indent=2), file=sys.stderr)
    for f in findings:
        if f.verdict == "conflict":
            print(f"  {f.run_accession} {f.individual} {f.check}: {f.claim_source} diz {f.claim}, "
                  f"leituras: {f.observed} ({f.numbers})", file=sys.stderr)


def cmd_guard(a):
    reg = _registry((a.prior or []) + (a.calls or []), a.prior_dups)
    rows = read_eager_tsv(a.eager_tsv)
    individuals = {}
    if a.individuals:
        with open(a.individuals, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                # Em links.tsv só as ligações feitas contam, não sugestões.
                if r.get("run_accession") and r.get("individual") and r.get("status", "linked") == "linked":
                    individuals[r["run_accession"]] = r["individual"]
    rep = check_eager_input(rows, reg, allow_exports=a.allow_exports, strict=a.strict,
                            individuals=individuals)
    paths = write_report(rep, a.outdir)
    if a.clean_tsv:
        keep = filter_eager_rows(rows, rep)
        with open(a.clean_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else EAGER_COLUMNS, delimiter="\t")
            w.writeheader()
            w.writerows(keep)
    n_err = sum(i.severity == "ERROR" for i in rep.issues)
    n_warn = sum(i.severity == "WARNING" for i in rep.issues)
    status = "PASS" if rep.passed else "STOP"
    print(f"[gaia-rawness guard] {status}: {len(rep.inputs)} inputs, {n_err} errors, {n_warn} warnings "
          f"-> {paths['md']}", file=sys.stderr)
    for i in rep.issues:
        if i.severity == "ERROR":
            print(f"  {i.code} {i.sample}: {i.message}", file=sys.stderr)
    return 0 if rep.passed else 2


def cmd_registry(a):
    reg = _registry(a.prior, a.prior_dups)
    print(json.dumps(reg.summary(), indent=2))
    if a.out:
        write_calls(reg.calls.values(), a.out)


def build_parser():
    p = argparse.ArgumentParser(prog="gaia-rawness", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"gaia-rawness {TAGGER_VERSION} rules {load_rules()['version']}")
    sub = p.add_subparsers(dest="cmd", required=True)

    def network(sp):
        sp.add_argument("--cache-dir", default="", help="padrão: $GAIA_CACHE_DIR ou ~/.cache/gaia")
        sp.add_argument("--offline", action="store_true", help="usa só o cache")
        sp.add_argument("--refresh", action="store_true", help="ignora o cache e consulta de novo")

    s = sub.add_parser("scout")
    s.add_argument("accessions", nargs="*")
    s.add_argument("--runs", default="", help="um run por linha, ou TSV com run_accession")
    s.add_argument("--out", required=True)
    network(s)
    s.set_defaults(fn=cmd_scout)

    s = sub.add_parser("link")
    s.add_argument("--table", required=True, help="tabela de indivíduos (.janno, TSV ou CSV)")
    s.add_argument("--id-column", default="", help="padrão: Poseidon_ID, Genetic_ID, individual...")
    s.add_argument("--alias-column", action="append", default=[], help="outros nomes do indivíduo (repetível)")
    s.add_argument("--study-column", default="", help="restringe cada indivíduo aos runs do seu estudo")
    s.add_argument("--records", default="", help="archive_records.tsv do comando scout")
    s.add_argument("--runs", default="", help="runs a consultar no arquivo público")
    s.add_argument("--study", action="append", default=[], help="todos os runs do estudo (repetível)")
    s.add_argument("--llm", choices=("ollama", "gemini"), default="",
                   help="pede sugestões a um modelo para o que as regras não ligam (nunca viram ligação)")
    s.add_argument("--out", required=True)
    network(s)
    s.set_defaults(fn=cmd_link)

    s = sub.add_parser("plan")
    s.add_argument("files", nargs="*")
    s.add_argument("--runs", default="", help="runs sem arquivo local (leitura por HTTP Range)")
    s.add_argument("--out", required=True)
    s.add_argument("--plan-out", required=True)
    s.add_argument("--records-out", default="")
    s.add_argument("--prior", action="append", default=[])
    s.add_argument("--prior-dups", action="append", default=[])
    s.add_argument("--bwa-index", default=None)
    s.add_argument("--threads", type=int, default=2)
    s.add_argument("--max-reads", type=int, default=20000)
    s.add_argument("--max-tier", type=int, choices=(0, 2), default=2)
    s.add_argument("--settled-only", action="store_true", help="--out só com runs resolvidos")
    s.add_argument("--rescan", action="store_true")
    s.add_argument("--rules", default="", help="limiares alternativos (JSON)")
    network(s)
    s.set_defaults(fn=cmd_plan)

    s = sub.add_parser("scan")
    s.add_argument("fastq")
    s.add_argument("prefix")
    s.add_argument("--max-reads", type=int, default=20000)
    s.add_argument("--head-bytes", type=int, default=8_000_000)
    s.set_defaults(fn=cmd_scan)

    s = sub.add_parser("markers")
    s.add_argument("sam")
    s.add_argument("prefix")
    s.add_argument("--targets", default="",
                   help="sítios de captura (.snp ou .bed, hg19): mede a fração das leituras sobre eles")
    s.set_defaults(fn=cmd_markers)

    s = sub.add_parser("classify")
    for k in ("stats", "lenhist", "qualhist"):
        s.add_argument(f"--{k}", required=True)
    for k in ("markers", "tier0", "tag", "sample", "library"):
        s.add_argument(f"--{k}", default="")
    s.add_argument("--mode", default="head")
    s.add_argument("--rules", default="", help="limiares alternativos (JSON)")
    s.add_argument("--udg", default="unknown")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_classify)

    def common(sp):
        sp.add_argument("--prior", action="append", default=[], help="chamadas prévias (repetível)")
        sp.add_argument("--prior-dups", action="append", default=[], help="duplicate_pairs_v0.tsv")

    s = sub.add_parser("tag")
    common(s)
    s.add_argument("files", nargs="+")
    s.add_argument("--out", required=True)
    s.add_argument("--details", default="")
    s.add_argument("--bwa-index", default=None)
    s.add_argument("--threads", type=int, default=2)
    s.add_argument("--max-reads", type=int, default=20000)
    s.add_argument("--udg", default="unknown")
    s.add_argument("--individual", default="")
    s.add_argument("--study", default="")
    s.add_argument("--rescan", action="store_true", help="lê o arquivo mesmo com chamada prévia")
    s.add_argument("--tier0", default="", help="archive_records.tsv do comando scout/plan")
    s.add_argument("--rules", default="", help="limiares alternativos (JSON)")
    s.add_argument("--targets", default="",
                   help="sítios de captura (.snp ou .bed, hg19): mede a fração das leituras sobre eles")
    s.set_defaults(fn=cmd_tag)

    s = sub.add_parser("check")
    common(s)
    s.add_argument("--details", action="append", default=[],
                   help="tabela --details do comando tag, ou audit_summary.tsv do rawaudit (repetível)")
    s.add_argument("--calls", action="append", default=[], help="rawness_tags.tsv (repetível)")
    s.add_argument("--records", default="", help="archive_records.tsv do comando scout/plan")
    s.add_argument("--table", default="", help="tabela com os rótulos (.janno, .ssf, TSV ou CSV)")
    s.add_argument("--id-column", default="")
    s.add_argument("--run-column", default="")
    s.add_argument("--links", default="", help="links.tsv, para tabela sem coluna de runs")
    s.add_argument("--eager-tsv", default="", help="planilha do nf-core/eager a conferir")
    s.add_argument("--config", default="", help="limiares alternativos (JSON)")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_check)

    s = sub.add_parser("guard")
    common(s)
    s.add_argument("--eager-tsv", required=True)
    s.add_argument("--calls", action="append", default=[], help="rawness_tags.tsv (repetível)")
    s.add_argument("--individuals", default="", help="TSV com run_accession e individual")
    s.add_argument("--outdir", default="rawness_guard")
    s.add_argument("--clean-tsv", default="", help="escreve só as linhas 'raw'")
    s.add_argument("--allow-exports", action="store_true")
    s.add_argument("--strict", action="store_true")
    s.set_defaults(fn=cmd_guard)

    s = sub.add_parser("registry")
    common(s)
    s.add_argument("--out", default="")
    s.set_defaults(fn=cmd_registry)
    return p


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    rc = a.fn(a)
    return int(rc or 0)


if __name__ == "__main__":
    sys.exit(main())

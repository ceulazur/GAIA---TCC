"""CLI: ``python -m gaia.rawness <comando>`` (ou ``gaia-rawness``).

Comandos
--------
scan      lê o início de um FASTQ e escreve stats/lenhist/qualhist/sample (formato fqscan)
markers   calcula marcadores de ordem/mapeamento/dano de um SAM da amostra
classify  aplica RULES_v1 a stats/lenhist/qualhist[/markers][/tier0]
tag       marca arquivos (registro prévio + scan + mapeamento opcional) -> rawness_tags.tsv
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

from . import RULES_VERSION, TAGGER_VERSION
from .guard import check_eager_input, filter_eager_rows, read_eager_tsv, write_report, EAGER_COLUMNS
from .markers import sam_markers, write_markers
from .registry import RawnessRegistry
from .rules import classify
from .scan import read_hist, read_kv, scan_fastq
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
        write_markers(sam_markers(fh), f"{a.prefix}.markers.tsv")


def cmd_classify(a):
    row = classify(read_kv(a.stats), read_hist(a.lenhist), read_hist(a.qualhist),
                   markers=read_kv(a.markers) or None, tier0=read_kv(a.tier0),
                   mode=a.mode, udg=a.udg, tag=a.tag, sample=a.sample, library=a.library)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row), delimiter="\t")
        w.writeheader()
        w.writerow(row)


def cmd_tag(a):
    reg = _registry(a.prior, a.prior_dups)
    calls, rows = [], []
    for f in a.files:
        call, row = tag_file(f, registry=reg, bwa_index=a.bwa_index, max_reads=a.max_reads,
                             threads=a.threads, udg=a.udg, rescan=a.rescan,
                             individual=a.individual or "", study=a.study or "")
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


def cmd_guard(a):
    reg = _registry((a.prior or []) + (a.calls or []), a.prior_dups)
    rows = read_eager_tsv(a.eager_tsv)
    individuals = {}
    if a.individuals:
        with open(a.individuals, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("run_accession") and r.get("individual"):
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
    p.add_argument("--version", action="version", version=f"gaia-rawness {TAGGER_VERSION} rules {RULES_VERSION}")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("scan")
    s.add_argument("fastq")
    s.add_argument("prefix")
    s.add_argument("--max-reads", type=int, default=20000)
    s.add_argument("--head-bytes", type=int, default=8_000_000)
    s.set_defaults(fn=cmd_scan)

    s = sub.add_parser("markers")
    s.add_argument("sam")
    s.add_argument("prefix")
    s.set_defaults(fn=cmd_markers)

    s = sub.add_parser("classify")
    for k in ("stats", "lenhist", "qualhist"):
        s.add_argument(f"--{k}", required=True)
    for k in ("markers", "tier0", "tag", "sample", "library"):
        s.add_argument(f"--{k}", default="")
    s.add_argument("--mode", default="head")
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
    s.set_defaults(fn=cmd_tag)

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

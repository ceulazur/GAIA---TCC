"""Consistency Auditor on real runs: curator labels as given, then with wrong labels injected.

Sets (see README.md):
  minotaur83   the runs the thresholds were set on
  aadr         PRJEB106907 runs with one AADR library type; UDG only; not looked at before the freeze
  new          Minotaur runs scanned for this test (fetch_new.py); not looked at before the freeze

    python experiments/consistency_2026-12/benchmark.py --details D.tsv --records R.tsv --name new
"""

import argparse
import csv
import sys

from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
csv.field_size_limit(10**8)

from gaia.rawness.consistency import (Claim, ConsistencyAuditor, load_config, norm_capture, norm_udg,  # noqa: E402
                                      check_enrichment, check_udg, read_details, write_findings)
from gaia.rawness.registry import RawnessRegistry   # noqa: E402

WRONG = {"none": ("half", "full"), "half": ("none", "full"), "full": ("none", "half")}


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def injected(details, labels, check, norm, wrong_of):
    """Give every run each wrong label. Runs whose own label is already in conflict are left out."""

    cfg, out = load_config(), Counter()
    for run, value in labels.items():
        true = norm(value)
        if run not in details or true not in wrong_of or check(true, details[run], cfg)[0] == "conflict":
            continue
        for wrong in wrong_of[true]:
            out[f"{true}->{wrong}", check(wrong, details[run], cfg)[0]] += 1
    return out


def show(counter):
    for k in sorted({k for k, _ in counter}):
        c = {v: counter[k, v] for v in ("conflict", "undecided", "consistent")}
        print(f"  {k:18s} detected {c['conflict']:4d}  undecided {c['undecided']:4d}  missed {c['consistent']:4d}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--details", action="append", required=True)
    p.add_argument("--calls", action="append", default=[])
    p.add_argument("--records", required=True, help="archive records with the curator label in 'udg'")
    p.add_argument("--out", default="")
    a = p.parse_args()
    details = read_details(a.details)
    records = {r["run_accession"]: r for r in tsv(a.records) if r["run_accession"] in details}
    reg = RawnessRegistry()
    for path in a.calls or a.details:
        reg.load(path)
    udg = {r: rec["udg"] for r, rec in records.items() if rec.get("udg")}
    claims = {r: [Claim("udg", v, "table")] for r, v in udg.items()}
    found = [f for f in ConsistencyAuditor(reg, details, records).audit(claims) if f.run_accession in records]
    print(f"== {a.name}: {len(records)} runs")
    table = Counter((f.check, f.verdict) for f in found)
    for c in ("udg", "enrichment", "layout", "fastq_content"):
        print(f"  {c:14s}", {v: table[c, v] for v in ("consistent", "conflict", "undecided")})
    print("undecided:", dict(Counter((f.check, f.reason) for f in found if f.verdict == "undecided").most_common()))
    print("conflicts:")
    for f in found:
        if f.verdict == "conflict":
            print("  ", f.check, f.run_accession, records[f.run_accession].get("sample_alias"), f.claim, "|",
                  f.observed, "|", f.numbers)
    print("wrong UDG label injected:")
    show(injected(details, udg, check_udg, norm_udg, WRONG))
    print("wrong capture/shotgun label injected:")
    strategy = {r: rec["library_strategy"] for r, rec in records.items()}
    # 'Targeted-Capture' does not name the panel, so the run counts as 1240k only if its reads say so.
    show(injected(details, strategy, check_enrichment, norm_capture,
                  {"shotgun": ("1240k",), "capture": ("shotgun",)}))
    if a.out:
        write_findings(found, a.out)


if __name__ == "__main__":
    main()

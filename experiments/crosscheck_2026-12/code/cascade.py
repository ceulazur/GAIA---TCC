"""Scores the read cascade (archive records, then the head of the file) against whole files and known origins.

    python cascade.py HEAD_CALLS.tsv FULL_CALLS.tsv DERIVED_V1 DERIVED_NOW FRESH_DIR OUT_DIR

HEAD_CALLS, FULL_CALLS: calls of the same public runs, from ``gaia-rawness plan`` (records, then heads) and from
``gaia-rawness tag --full`` (whole files plus a mapped sample). DERIVED_*: calls of the files made by
``derived_fastq.sh``, whose origin is known, in ``head/`` and ``full/``; V1 with RULES_v1 alone, NOW with the
guard ``nearly_all_reads_align`` that these files led to. FRESH_DIR: shuffled exports of 26 other individuals,
the test of that guard.
"""

import csv
import math
import sys

from collections import Counter
from pathlib import Path

ROLE = {"R0": "raw", "R1": "raw", "R2": "raw", "R3": "export", "R4": "export"}
COUNT_ONLY = {"PRJEB6516"}         # its runs are counted, not listed by name
TRUTH = {"kept": "raw", "sorted": "export", "dedup": "export", "shuffled": "export"}


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def role(level):
    return ROLE.get(level, "undecided")          # R?, R1? and R2? are abstentions


def by_run(path):
    """One level per run; mates that disagree count as undecided."""

    out = {}
    for r in read(path):
        out.setdefault(r["run_accession"], set()).add(r["level"])
    return {k: v.pop() if len(v) == 1 else "R?" for k, v in out.items()}


def upper(errors, n):
    """Upper limit of the exact 95% interval (one-sided 97.5%) for an error rate."""

    if not n:
        return float("nan")
    lo, hi = errors / n, 1.0
    for _ in range(60):
        p = (lo + hi) / 2
        cdf = sum(math.comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(errors + 1))
        lo, hi = (p, hi) if cdf > 0.025 else (lo, p)
    return hi


def main(head, full, v1, now, fresh, out):
    study = {r["run_accession"]: r["study"] for r in read(full)}
    head, full, out = by_run(head), by_run(full), Path(out)
    rows = [{"set": "public runs", "name": study[r] if study[r] in COUNT_ONLY else r, "variant": "as deposited", "truth": role(full[r]),
             "head_v1": "", "full_v1": "", "head": head.get(r, "R?"), "full": full[r]} for r in sorted(full)]
    for p in sorted(Path(now, "head").glob("*__*.tsv")):
        if p.name.endswith(".details.tsv"):
            continue
        name, variant = p.stem.split("__")
        rows.append({"set": "known origin", "name": name, "variant": variant, "truth": TRUTH[variant],
                     **{f"{m}{tag}": read(Path(d, m, p.name))[0]["level"]
                        for tag, d in (("_v1", v1), ("", now)) for m in ("head", "full")}})
    for p in sorted(Path(fresh).glob("*.tsv")):
        level = read(p)[0]["level"]
        # Without the guard the same file has the same level and no question mark.
        rows.append({"set": "other individuals", "name": p.stem, "variant": "shuffled", "truth": "export",
                     "head_v1": level.rstrip("?"), "full_v1": "", "head": level, "full": ""})
    with open(out / "cascade_runs.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    seen = dict.fromkeys((r["set"], r["variant"], r["truth"]) for r in rows)
    print("| set | file | truth | n | mode | right | wrong | undecided | 95% upper limit of wrong |\n|" + "---|" * 9)
    for key in seen:
        for mode in ("head_v1", "head", "full_v1", "full"):
            if key[0] == "public runs" and mode == "full":
                continue                          # the full call is the reference there
            c = Counter(role(r[mode]) for r in rows if (r["set"], r["variant"], r["truth"]) == key and r[mode])
            n, wrong = sum(c.values()), c["export" if key[2] == "raw" else "raw"]
            if n:
                print("|", " | ".join(map(str, (*key, n, mode, c[key[2]], wrong, c["undecided"], f"{upper(wrong, n):.0%}"))), "|")
    both = [r for r in rows if r["head"] and r["full"]]
    print("same level, head and full:", sum(r["head"] == r["full"] for r in both), "of", len(both))


if __name__ == "__main__":
    main(*sys.argv[1:7])

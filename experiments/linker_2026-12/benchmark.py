"""Linker benchmark on curated run-to-individual links (plan task 5.1).

    python experiments/linker_2026-12/benchmark.py <minotaur-recipes>/packages > results.tsv

Truth: the `poseidon_IDs` column that Poseidon curators filled by hand in the .ssf files of
https://github.com/poseidon-framework/minotaur-recipes (GPL-3, not copied into this repository).

Per package: right / wrong / abstained links; `exact_*` is matching on sample_alias == ID alone;
`absent_*` removes the true individual from the table first, so every link made there is false.
"""

import csv
import glob
import re
import sys

from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from gaia.rawness.linker import Individual, Linker  # noqa: E402

csv.field_size_limit(10**9)
COLS = ["runs", "right", "wrong", "conflict", "ambiguous", "unlinked", "exact_right", "exact_wrong", "absent_linked"]


def truth(row):
    return row["poseidon_IDs"].strip()


def evaluate(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if truth(r) and truth(r) != "n/a"]
    ids = sorted({truth(r) for r in rows})
    linker, c = Linker([Individual(i) for i in ids]), Counter(runs=len(rows))
    for r, ln in zip(rows, linker.link(rows)):
        c[("right" if ln.individual == truth(r) else "wrong") if ln.status == "linked" else ln.status] += 1
        if r["sample_alias"] in ids:
            c["exact_right" if r["sample_alias"] == truth(r) else "exact_wrong"] += 1
    for i in ids:
        kept = linker.individuals.pop(i)
        c["absent_linked"] += sum(linker.link_one(r).status == "linked" for r in rows if truth(r) == i)
        linker.individuals[i] = kept
    return c


def main():
    total = Counter()
    print("package", *COLS, sep="\t")
    for f in sorted(glob.glob(sys.argv[1] + "/*/*.ssf")):
        c = evaluate(f)
        total.update(c)
        print(re.sub(r"\.ssf$", "", Path(f).name), *(c[k] for k in COLS), sep="\t")
    print("TOTAL", *(total[k] for k in COLS), sep="\t")


if __name__ == "__main__":
    main()

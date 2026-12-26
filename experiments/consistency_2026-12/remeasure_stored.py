"""Adds on-target, mtDNA and C-site counts to an audit summary, from its stored sample BAMs."""

import csv
import subprocess
import sys

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from gaia.rawness.markers import read_targets, sam_markers   # noqa: E402

EXTRA = ("ct_5p1_sites", "ct_5p2_sites", "mt_share", "target_reads", "on_target_share")
TARGETS = {}


def one(bam):
    p = subprocess.run(["samtools", "view", "-h", bam], capture_output=True, text=True, check=True)
    return sam_markers(p.stdout.splitlines(), TARGETS)


if __name__ == "__main__":
    summary, work, snp, out = sys.argv[1:]
    TARGETS.update(read_targets(snp))
    rows = list(csv.DictReader(open(summary, newline=""), delimiter="\t"))
    bams = {b.name.removesuffix(".sample.bam"): str(b) for b in Path(work).glob("*/*/*.sample.bam")}
    with ProcessPoolExecutor(24) as ex:
        for row, m in zip(rows, ex.map(one, [bams[r["tag"]] for r in rows])):
            for k in ("dmg_reads", "ct_5p1", "ct_5p2", "ct_interior"):     # same measurement as the audit?
                assert float(row[k]) == float(m[k]) or row[k] == str(m[k]), (row["tag"], k, row[k], m[k])
            row.update({k: m[k] for k in EXTRA})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

"""Scans the first reads of Minotaur runs that no earlier audit used (three per package, fixed seed).

Reads only the start of each public FASTQ over HTTP (nothing is saved but the measurements),
maps the sample to hs37d5 and measures damage, on-target share and rawness level.
"""

import csv
import random
import sys
import threading
import time

from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from gaia.rawness.markers import read_targets   # noqa: E402
from gaia.rawness import tagger   # noqa: E402

PER_PACKAGE, SEED = 3, 20261224
DOWNLOADS = threading.Semaphore(3)               # ENA refuses connections above a handful
WAITS = (0, 20, 60, 120)
scan = tagger.scan_fastq


def polite_scan(url, **kw):
    """Few connections at a time, with growing pauses; mapping runs outside the limit."""

    for wait in WAITS:
        time.sleep(wait)
        with DOWNLOADS:
            try:
                res = scan(url, **kw)
                if res.stats["reads"]:
                    return res
                err = RuntimeError("no reads")
            except OSError as e:
                err = e
    raise err


tagger.scan_fastq = polite_scan


def main(records, used, index, snp, out, workers="16"):
    skip = {r["run_accession"] for r in csv.DictReader(open(used, newline=""), delimiter="\t")}
    packages = defaultdict(list)
    with open(records, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["run_accession"] not in skip and r["fastq_ftp"]:
                packages[r["package"]].append(r)
    rng = random.Random(SEED)
    chosen = [r for p in sorted(packages) for r in rng.sample(packages[p], min(PER_PACKAGE, len(packages[p])))]
    targets = read_targets(snp)

    def one(r):
        url = "https://" + r["fastq_ftp"].split(";")[0]
        tier0 = {"run_accession": r["run_accession"], "submitted_format": r["submitted_format"],
                 "meta_submitted_bam": str("BAM" in r["submitted_format"].upper())}
        try:
            return tagger.tag_file(url, bwa_index=index, threads=4, tier0=tier0, targets=targets)[1]
        except Exception as e:   # noqa: BLE001 - reported run by run
            print("FAILED", r["run_accession"], type(e).__name__, e, file=sys.stderr, flush=True)

    with ThreadPoolExecutor(int(workers)) as ex:
        rows = [x for x in ex.map(one, chosen) if x]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} of {len(chosen)} runs; {sum(r['bytes_read'] for r in rows) / 1e6:.0f} MB read")


if __name__ == "__main__":
    main(*sys.argv[1:])

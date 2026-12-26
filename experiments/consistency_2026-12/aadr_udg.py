"""UDG check on PRJEB106907 runs whose AADR entry names a single library type.

The AADR audit kept only the first three positions, so the third stands in for the read interior.
"""

import csv
import sys

from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
csv.field_size_limit(10**8)
from benchmark import WRONG, injected, show   # noqa: E402
from gaia.rawness.consistency import check_udg, load_config, norm_udg   # noqa: E402

audit, anno = sys.argv[1:]
with open(anno, encoding="utf-8", errors="replace", newline="") as fh:
    rows = csv.reader(fh, delimiter="\t")
    col = next(i for i, h in enumerate(next(rows)) if h.startswith("Library type"))
    label = {r[0]: r[col] for r in rows if len(r) > col}
details, labels, skipped = {}, {}, Counter()
for r in csv.DictReader(open(audit, newline=""), delimiter="\t"):
    v = label.get(r["sample_alias"])
    if v is None:
        continue
    if norm_udg(v) not in WRONG:
        skipped["mixed or other label"] += 1
        continue
    labels[r["run_accession"]] = v
    details[r["run_accession"]] = {"dmg_reads": r["dmg_n"], "ct_5p1": r["ct5_p1"], "ct_5p2": r["ct5_p2"],
                                   "ct_interior": r["ct5_p3"]}
res = {k: check_udg(norm_udg(v), details[k], load_config()) for k, v in labels.items()}
print(len(labels), "runs;", dict(skipped))
print("own label:", dict(Counter((norm_udg(labels[k]), x[0], x[2]) for k, x in res.items()).most_common()))
for k, x in res.items():
    if x[0] == "conflict":
        print("  conflict", k, labels[k], x[1], x[3])
show(injected(details, labels, check_udg, norm_udg, WRONG))

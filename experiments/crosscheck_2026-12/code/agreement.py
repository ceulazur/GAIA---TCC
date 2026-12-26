"""Second annotation of the tissue reference: makes the blinded sheet, then measures the agreement.

    python agreement.py sheet SHEET.tsv                       # strings only, shuffled, no reference answer
    python agreement.py score SHEET_FILLED.tsv UBERON.obo     # agreement with the stored reference

The reference (60 AADR strings, ``data_e1/tissue_map_reconstructed.csv``) was made by one annotator. The
second one must be a person who has not seen it.
"""

import csv
import random
import sys

from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[1] / "reeval_2026-12/data_e1/tissue_map_reconstructed.csv"
COLUMNS = ["text", "uberon_id", "uberon_label", "certain (yes/no)", "comment"]


def reference():
    with open(REFERENCE, newline="", encoding="utf-8") as fh:
        return {r["text"]: (r["uberon_id"].strip(), int(r["count"])) for r in csv.DictReader(fh)}


def sheet(path):
    texts = sorted(reference())
    random.Random(2026).shuffle(texts)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows([t, "", "", "", ""] for t in texts)


def kappa(pairs):
    """Cohen's kappa for two annotators and any number of classes."""

    n = len(pairs)
    agree = sum(a == b for a, b in pairs) / n
    first, second = Counter(a for a, _ in pairs), Counter(b for _, b in pairs)
    chance = sum(first[k] * second[k] for k in first) / n ** 2
    return 1.0 if chance == 1 else (agree - chance) / (1 - chance)


def score(path, obo):
    sys.path.insert(0, str(HERE.parents[1] / "reeval_2026-12/code"))
    from metrics2 import Graph
    graph, ref = Graph(obo), reference()
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = {r["text"]: r["uberon_id"].strip() for r in csv.DictReader(fh, delimiter="\t")}
    unknown = sorted(set(rows) - set(ref))
    bad = sorted(t for t, i in rows.items() if i and i not in graph.par)
    if unknown or bad:
        raise SystemExit(f"strings that are not in the reference: {unknown}; IDs that are not in Uberon: {bad}")
    if not any(rows.values()):
        raise SystemExit("the sheet has not been filled in")
    # An empty cell is an answer too: "no term fits".
    done = [(t, ref[t][0], rows[t]) for t in ref if t in rows]
    pairs = [(a, b) for _, a, b in done]
    records = sum(ref[t][1] for t, _, _ in done)
    print(f"strings: {len(done)} of {len(ref)}")
    print(f"same term: {sum(a == b for a, b in pairs) / len(pairs):.3f} of the strings, "
          f"{sum(ref[t][1] for t, a, b in done if a == b) / records:.3f} of the {records} AADR records")
    print(f"Cohen's kappa: {kappa(pairs):.3f}")
    print("second annotator against the reference:", dict(Counter("same" if a == b else graph.relation(b, a) for a, b in pairs)))
    for t, a, b in done:
        if a != b:
            print(f"  {t}\treference {a or '(none)'}\tsecond {b or '(none)'}\t{graph.relation(b, a)}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["sheet"] and len(sys.argv) == 3:
        sheet(sys.argv[2])
    elif sys.argv[1:2] == ["score"] and len(sys.argv) == 4:
        score(*sys.argv[2:])
    else:
        raise SystemExit(__doc__)

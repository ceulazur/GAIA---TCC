"""Does a model help with the runs the Linker rules leave open? (plan task 5.1, open question)

    python experiments/linker_2026-12/model_test.py <minotaur-recipes>/packages <cache dir> [server URL]

Uses a llama.cpp server (see experiments/reeval_2026-12/code/with_server.sh). Two settings: the true
individual is in the table (`present`) or was removed from it (`absent`: any suggestion is false).
`closest` is the no-model baseline: always take the most similar candidate.
"""

import csv
import glob
import sys

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "experiments/reeval_2026-12/code")]
csv.field_size_limit(10**9)

from gaia.rawness.linker import Individual, Linker  # noqa: E402
from local_llm import LocalLLM  # noqa: E402

BATCH = 12


def truth(r):
    return r["poseidon_IDs"].strip()


def jobs(packages):
    for f in sorted(glob.glob(packages + "/*/*.ssf")):
        rows = list(csv.DictReader(open(f, encoding="utf-8", errors="replace"), delimiter="\t"))
        ids = sorted({truth(r) for r in rows})
        left = [r for r, ln in zip(rows, Linker([Individual(i) for i in ids]).link(rows)) if ln.status != "linked"]
        for k in range(0, len(left), BATCH):
            yield "present", ids, left[k:k + BATCH]
        by_id = defaultdict(list)
        for r in left:
            by_id[truth(r)].append(r)
        keys = sorted(by_id)[::3]                      # every third individual
        for k in range(0, len(keys), 6):
            drop = set(keys[k:k + 6])
            yield "absent", [i for i in ids if i not in drop], [r for d in sorted(drop) for r in by_id[d]]


def run(job, cache, url):
    kind, ids, rows = job
    people = [Individual(i) for i in ids]
    before = Linker(people).link(rows)
    linker = Linker(people, llm=LocalLLM("qwen3.5-4b", cache, url), llm_batch=BATCH)
    # The product asks the model only about `unlinked` runs; here it is asked about every open run.
    after = Linker(people).link(rows)
    linker._suggest([ln for ln in after if ln.status != "linked"])
    if linker.llm_errors:
        raise RuntimeError(linker.llm_errors[0])
    c = Counter()
    for r, b, ln in zip(rows, before, after):
        if b.status == "linked":
            c[kind, "rules", b.status, "right" if b.individual == truth(r) else "wrong"] += 1
            continue
        cand = linker.candidates(r)
        c[kind, "model", b.status, "abstain" if ln.status != "suggested" else
          "right" if ln.individual == truth(r) else "wrong"] += 1
        c[kind, "closest", b.status, "abstain" if not cand else "right" if cand[0] == truth(r) else "wrong"] += 1
    return c


def main():
    url = sys.argv[3] if len(sys.argv) > 3 else "http://127.0.0.1:8089"
    total = Counter()
    with ThreadPoolExecutor(4) as pool:
        for c in pool.map(lambda j: run(j, sys.argv[2], url), list(jobs(sys.argv[1]))):
            total.update(c)
    print("true_individual", "method", "rules_status", "outcome", "runs", sep="\t")
    for k, v in sorted(total.items()):
        print(*k, v, sep="\t")


if __name__ == "__main__":
    main()

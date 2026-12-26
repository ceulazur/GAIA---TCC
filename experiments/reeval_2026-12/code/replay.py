"""Replays the stored benchmark runs with the current code, using the model answers cached in each run.

No model is needed: a prompt that is not in the run's cache counts as a miss. Same prompts and same
answers must give the same table, so any difference comes from the code (plan task 5.4).

    python replay.py RUNS_DIR UBERON.obo
"""

import json
import sys

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

from gaia.llm import LLM   # noqa: E402
from gaia.ontology import load_obo   # noqa: E402
from gaia.pipeline import CONDITIONS, run_pipeline   # noqa: E402
from gaia.schema import load_schema   # noqa: E402
from gaia.tabular import read_table   # noqa: E402
from dataclasses import replace   # noqa: E402

# Stored condition -> current configuration. The Curator is gone, so A1 is B2 with the original mapper.
NOW = {"B0": CONDITIONS["B0"], "B1": CONDITIONS["B1"], "B2": CONDITIONS["B2O"], "A1": CONDITIONS["B2O"],
       "A2": replace(CONDITIONS["A2"], ontology_mapper="original"),
       "A3": replace(CONDITIONS["A3"], ontology_mapper="original"), "P2": CONDITIONS["B2"]}


# Agent names were translated in v0.2; the stored logs carry the old ones.
AGENT = {"normalizador": "normalizer", "ontologico": "ontology_mapper"}


class CachedLLM(LLM):
    def __init__(self, model, cache_dir):
        super().__init__(backend="ollama", cache_dir=cache_dir, min_interval=0)
        self.model, self.misses = model, 0

    def _call(self, prompt, system):
        self.misses += 1
        raise RuntimeError("not in cache")


def one(args):
    run, obo = args
    cond = run.name.split("_")[0]
    meta = json.loads((run / "run_meta.json").read_text())
    llm = CachedLLM(meta["model"], run / "cache") if cond != "B0" else None
    out, changes = run_pipeline(read_table(run / "input.tsv"), load_schema(ROOT / "config/fields.yaml"),
                                load_obo(obo), llm, NOW[cond])
    old = read_table(run / "output.tsv")
    same = list(out.columns) == list(old.columns) and len(out) == len(old)
    diff = int((out.values != old.values).sum()) if same else -1
    rules = [(c.record_id, c.field, c.original, c.final, c.agent, c.origin, c.rule_id) for c in changes]
    log = [json.loads(x) for x in (run / "changes.jsonl").read_text().splitlines()]
    old_rules = [(c["record_id"], c["field"], c["original"], c["final"], AGENT.get(c["agent"], c["agent"]),
                  c["origin"], c["rule_id"]) for c in log]
    return run.parent.name, run.name, out.size, diff, rules == old_rules, llm.misses if llm else 0


if __name__ == "__main__":
    runs = sorted(p.parent for p in Path(sys.argv[1]).glob("*/*/run_meta.json"))
    with ProcessPoolExecutor(24) as ex:
        rows = list(ex.map(one, [(r, sys.argv[2]) for r in runs]))
    print(f"{len(rows)} runs, {sum(r[2] for r in rows):,} cells: {sum(max(r[3], 0) for r in rows)} cells differ, "
          f"{sum(not r[4] for r in rows)} change logs differ, {sum(r[5] for r in rows)} prompts not cached")
    for r in rows:
        if r[3] or not r[4] or r[5]:
            print("  ", *r)

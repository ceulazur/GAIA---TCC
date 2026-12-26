"""Scores the second model and the tissue baselines against the stored Qwen runs, with ``metrics2`` (evaluation v2).

    python score.py RUNS_DIR SECOND_MODEL_DIR UBERON.obo OUT_DIR

RUNS_DIR: extracted ``gaia_runs_all.tar.gz``. The Qwen answers there are those of the current code (``replay.py``
finds no difference), with P2 = today's B2.
"""

import json
import sys

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OLD = ROOT / "experiments/reeval_2026-12"
sys.path[:0] = [str(ROOT / "src"), str(OLD / "code")]

import metrics2 as M   # noqa: E402
from gaia.schema import load_schema   # noqa: E402
from gaia.tabular import read_table   # noqa: E402

GOLD = {"e1_thesis_protocol": "data_e1/gold_reconstructed_n50.tsv", "e2_scaled": "data_e2/gold_e2.tsv",
        "e3_natural": "data_nat/natural_gold.tsv"}
PETROUS = "UBERON:0001694"      # more than half of the E2 records; its reference is one annotator's judgement
KEYS = ("repair_f1", "repair_precision", "repair_recall", "regression", "enrich_exact", "enrich_unrelated",
        "enrich_abstain")


def paired(a, b, rng, draws=1000):
    """b - a, with a bootstrap over records."""

    groups = [{r: g for r, g in t.groupby("rid")} for t in (a, b)]
    ids = np.array(sorted(set(groups[0]) & set(groups[1])))
    est = [M.summarize(t) for t in (a, b)]
    out = {}
    boot = {k: [] for k in KEYS}
    for _ in range(draws):
        pick = rng.choice(ids, len(ids))
        s = [M.summarize(pd.concat([g[i] for i in pick])) for g in groups]
        for k in KEYS:
            boot[k].append(s[1][k] - s[0][k])
    for k in KEYS:
        d = np.array(boot[k], float)
        d = d[~np.isnan(d)]
        out[k] = est[1][k] - est[0][k]
        out[f"{k}_lo"], out[f"{k}_hi"] = np.percentile(d, [2.5, 97.5]) if len(d) else (np.nan, np.nan)
    return out


def main(runs, second, obo, out):
    runs, second, out = Path(runs), Path(second), Path(out)
    schema, graph = load_schema(ROOT / "config/fields.yaml"), M.Graph(obo)
    base = read_table(out / "tissue_baseline_predictions.tsv").set_index("text")
    gold = {k: read_table(OLD / v) for k, v in GOLD.items()}
    rows, pairs, tissue = [], [], []

    def cells(folder, exp):
        g = gold[exp][gold[exp]["split"] == "test"]
        return M.cell_table(read_table(folder / "input.tsv"), read_table(folder / "output.tsv"), g, schema, graph)

    def add(exp, meta, system, ct):
        rows.append({"experiment": exp, "level": meta["level"], "seed": meta["seed"], "system": system,
                     **M.summarize(ct)})

    for meta_path in sorted(second.glob("*/*/run_meta.json")):
        exp, name = meta_path.parts[-3:-1]
        meta = json.loads(meta_path.read_text())
        qwen, new = cells(runs / exp / name, exp), cells(meta_path.parent, exp)
        add(exp, meta, f"{meta['condition']} Qwen3.5-4B", qwen)
        add(exp, meta, f"{meta['condition']} Gemma-4-12B", new)
        rows[-1].update(llm_calls=meta["llm_stats"]["calls"], llm_tokens=meta["llm_stats"]["tokens"],
                        parse_failures=meta["llm_stats"]["parse_failures"],
                        failed_calls=meta["llm_stats"]["failed_calls"], wall_s=meta["wall_s"])
        pairs.append({"experiment": exp, "level": meta["level"], "seed": meta["seed"], "condition": meta["condition"],
                      **paired(qwen, new, np.random.default_rng(0), 300)})
        if meta["condition"] != "B2":
            continue
        rules = cells(runs / exp / name.replace("P2", "B0"), exp)
        add(exp, meta, "B0 rules only", rules)
        g = gold[exp].set_index("Poseidon_ID")

        def scores(t):
            e = t[(t.task == "enrich") & (t.rel != "blank_input")]
            rest = e[e.rid.map(g["Source_Tissue_ID"]) != PETROUS]
            return {**{k: v for k, v in M.summarize(t).items() if k.startswith("enrich")}, "no_petrous_n": len(rest),
                    **{f"no_petrous_{k}": (rest.rel == k).mean() for k in ("exact", "unrelated", "abstain")}}

        e = new[(new.task == "enrich") & (new.rel != "blank_input")]
        for system in ("exact", "tfidf", "sapbert"):
            e2 = e.assign(rel=[graph.relation(base.at[t.strip(), system], g.at[r, "Source_Tissue_ID"])
                               for r, t in zip(e.rid, e.text)])
            tissue.append({"experiment": exp, "level": meta["level"], "seed": meta["seed"], "system": system,
                           **scores(pd.concat([new[new.task != "enrich"], e2]))})
        for system, t in (("GAIA rules (B0)", rules), ("GAIA Qwen3.5-4B (B2)", qwen), ("GAIA Gemma-4-12B (B2)", new)):
            tissue.append({"experiment": exp, "level": meta["level"], "seed": meta["seed"], "system": system,
                           **scores(t)})

    df = pd.DataFrame(rows).drop_duplicates(["experiment", "level", "seed", "system"])
    df.to_csv(out / "second_model_runs.csv", index=False, float_format="%.4f")
    pd.DataFrame(pairs).to_csv(out / "second_model_differences.csv", index=False, float_format="%.4f")
    ts = pd.DataFrame(tissue)
    ts.to_csv(out / "tissue_baselines.csv", index=False, float_format="%.4f")
    show = ["repair_f1", "repair_precision", "repair_recall", "regression", "enrich_exact", "enrich_unrelated"]
    print(df.groupby(["experiment", "level", "system"])[show].mean().round(3).to_string())
    show = ["enrich_exact", "enrich_subtype", "enrich_part", "enrich_more_general", "enrich_unrelated",
            "enrich_abstain", "enrich_exact_macro", "enrich_unique_texts", "no_petrous_n", "no_petrous_exact",
            "no_petrous_unrelated", "no_petrous_abstain"]
    print(ts.groupby(["experiment", "system"])[show].mean().round(3).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:5])

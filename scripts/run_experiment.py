"""STEPS 6 to 10: runs ONE condition on ONE input and saves everything in experimentos/<folder>.

Conditions: B0 rules | B1 single model call | B2 full GAIA | B2O B2 with the original ontology mapper |
A2 normaliser without a model | A3 ontology mapper without a model. (A1, no Curator, no longer exists: the
Curator became rules.)
Example:
  python scripts/run_experiment.py --condition B0 --input data/processed/lama_medio.tsv \\
      --gold data/processed/gold.tsv --errors data/processed/lama_medio_erros.tsv --obo data/raw/uberon-basic.obo --split dev
"""
import _bootstrap  # noqa: F401
import argparse
from datetime import datetime
from pathlib import Path

from dotenv import load_dotenv

from gaia.fair import fair_checks, fair_score
from gaia.llm import LLM
from gaia.metrics import evaluate
from gaia.ontology import load_obo
from gaia.pipeline import CONDITIONS, run_pipeline
from gaia.report import write_run
from gaia.schema import load_schema
from gaia.tabular import read_table


def main():
    load_dotenv()
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", required=True, choices=sorted(CONDITIONS))
    ap.add_argument("--input", required=True)
    ap.add_argument("--gold", required=True)
    ap.add_argument("--errors", default="")
    ap.add_argument("--obo", required=True)
    ap.add_argument("--config", default="config/fields.yaml")
    ap.add_argument("--split", default="test", choices=["dev", "test", "all"])
    ap.add_argument("--llm", default="", help="gemini | ollama | llamacpp | mock (default: LLM_BACKEND in .env)")
    ap.add_argument("--license", default="CC0-1.0", help="licence stated in the metadata (FAIR check R1)")
    ap.add_argument("--tag", default="", help="extra text for the folder name, e.g. rep1")
    ap.add_argument("--out", default="")
    a = ap.parse_args()

    schema = load_schema(a.config)
    onto = load_obo(a.obo)
    gold = read_table(a.gold)
    df_in = read_table(a.input)
    idc = schema.id_column
    if a.split != "all" and "split" in gold.columns:
        gold = gold[gold["split"] == a.split]
    df_in = df_in[df_in[idc].isin(set(gold[idc]))].reset_index(drop=True)
    errors = read_table(a.errors) if a.errors else None

    cfg = CONDITIONS[a.condition]
    llm = None if a.condition == "B0" else LLM(backend=a.llm or None)
    if llm and llm.backend in ("gemini", "ollama") and not llm.model:
        raise SystemExit("Set the model in the .env file (GEMINI_MODEL or OLLAMA_MODEL).")

    out_df, changes = run_pipeline(df_in, schema, onto, llm, cfg)
    metrics = evaluate(df_in, out_df, gold, schema, onto, errors)
    fb = fair_checks(df_in, schema, onto, license_declared=a.license)
    fa = fair_checks(out_df, schema, onto, license_declared=a.license, changes=changes, df_original=df_in)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    out_dir = a.out or f"experimentos/{a.condition}_{Path(a.input).stem}_{a.split}{'_' + a.tag if a.tag else ''}_{stamp}"
    meta = {"condition": a.condition, "input": a.input, "gold": a.gold, "split": a.split, "n_records": len(out_df),
            "backend": llm.backend if llm else "none", "model": llm.model if llm else "none",
            "llm_stats": llm.stats if llm else {}, "license": a.license}
    write_run(out_dir, out_df, changes, meta, metrics,
              {"score": fair_score(fb), "checks": fb}, {"score": fair_score(fa), "checks": fa})
    allm = metrics["ALL"]
    print(f"\n{a.condition} | {Path(a.input).name} | split={a.split} | {len(out_df)} records")
    print(f"accuracy={allm.get('accuracy')} recall={allm.get('recall')} precision={allm.get('precision')} "
          f"f1={allm.get('f1')} regression={allm.get('regression_rate')}")
    print(f"FAIR before={fair_score(fb)} after={fair_score(fa)} | ontology hallucination={metrics.get('ontology_hallucination_rate')}")
    if llm:
        print("LLM:", llm.stats)
    print("Results in:", out_dir)


if __name__ == "__main__":
    main()

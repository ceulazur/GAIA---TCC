"""Runs the current GAIA with another local model on the inputs of the stored December runs.

Same inputs, same prompts, same code as the Qwen runs: only the model changes. One llama-server per worker.

    python second_model.py RUNS_DIR UBERON.obo OUT_DIR --model FILE.gguf --name NAME --server llama-server
"""

import argparse
import json
import os
import subprocess
import sys
import time
import urllib.request

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from queue import Queue

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

# Stored condition -> condition of the current code (the revised mapper P2 is now B2).
NOW = {"P2": "B2", "B1": "B1"}


def run_one(src, out, obo):
    """One benchmark run, in its own process. The server address and model name come from the environment."""

    from gaia.llm import LLM
    from gaia.ontology import load_obo
    from gaia.pipeline import CONDITIONS, run_pipeline
    from gaia.schema import load_schema
    from gaia.tabular import read_table, write_table

    meta = json.loads((src / "run_meta.json").read_text())
    out.mkdir(parents=True, exist_ok=True)
    table = read_table(src / "input.tsv")
    llm = LLM(backend="llamacpp", cache_dir=out / "cache", min_interval=0)
    t = time.time()
    res, changes = run_pipeline(table, load_schema(ROOT / "config/fields.yaml"), load_obo(obo), llm,
                                CONDITIONS[NOW[meta["condition"]]])
    write_table(table, out / "input.tsv")
    write_table(res, out / "output.tsv")
    (out / "changes.jsonl").write_text("".join(json.dumps(c.__dict__, default=str, ensure_ascii=False) + "\n"
                                               for c in changes), encoding="utf-8")
    (out / "run_meta.json").write_text(json.dumps(
        {"condition": NOW[meta["condition"]], "level": meta["level"], "seed": meta["seed"], "n_test_records": len(res),
         "model": llm.model, "wall_s": round(time.time() - t, 1), "llm_stats": llm.stats}, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", type=Path)
    ap.add_argument("obo")
    ap.add_argument("out", type=Path)
    ap.add_argument("--model", required=True)
    ap.add_argument("--name", required=True, help="model name stored with the results and in the cache key")
    ap.add_argument("--server", default="llama-server")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--port", type=int, default=8190)
    a = ap.parse_args()

    todo = [m.parent for m in a.runs.glob("*/*/run_meta.json") if m.parent.name.split("_")[0] in NOW]
    todo = [r for r in todo if not (a.out / r.parent.name / r.name / "run_meta.json").exists()]
    todo.sort(key=lambda r: -json.loads((r / "run_meta.json").read_text())["wall_s"])      # longest first
    a.out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, KMP_AFFINITY="disabled", OMP_PROC_BIND="false", NO_PROXY="127.0.0.1", no_proxy="127.0.0.1")
    ports, servers = Queue(), []
    try:
        for i in range(a.workers):
            port = a.port + i
            log = open(a.out / f"server_{port}.log", "w")
            servers.append(subprocess.Popen(
                [a.server, "-m", a.model, "--host", "127.0.0.1", "--port", str(port), "-t", str(a.threads), "-c", "8192",
                 "-np", "1", "--jinja", "--seed", "42", "--temp", "0", "--reasoning-budget", "0"],
                stdout=log, stderr=subprocess.STDOUT, env=env))
        for i in range(a.workers):
            for _ in range(300):
                try:
                    if urllib.request.urlopen(f"http://127.0.0.1:{a.port + i}/health", timeout=5).status == 200:
                        break
                except OSError:
                    time.sleep(2)
            else:
                raise RuntimeError(f"server on port {a.port + i} did not start; see its log")
            ports.put(a.port + i)

        def job(src):
            port = ports.get()
            try:
                e = dict(env, LLAMACPP_HOST=f"http://127.0.0.1:{port}", LLAMACPP_MODEL=a.name)
                dst = a.out / src.parent.name / src.name
                rc = subprocess.run([sys.executable, __file__, "--one", str(src), str(dst), a.obo], env=e).returncode
                print(f"{src.parent.name}/{src.name}", "failed" if rc else
                      json.loads((dst / "run_meta.json").read_text())["wall_s"], flush=True)
            finally:
                ports.put(port)

        with ThreadPoolExecutor(a.workers) as ex:
            list(ex.map(job, todo))
    finally:
        for s in servers:
            s.terminate()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--one"]:
        run_one(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
    else:
        main()

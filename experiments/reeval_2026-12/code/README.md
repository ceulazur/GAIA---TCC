# GAIA re-evaluation code (wraps GAIA v0.1.1-tcc unchanged)

| File | Purpose |
|---|---|
| harness.py | Loads AADR v66 + Uberon + reconstructed tissue map; builds the 14,758-record eligible pool; runs one condition on a gold set (LAMA levels, `clean`, or `natural`). Condition `P2` = B2 with `plus_agents.OntologicoPlus`. |
| local_llm.py | Subclass of `gaia.llm.LLM` that keeps GAIA's prompts/system/cache/stats and sends requests to a local llama.cpp OpenAI-compatible server (temperature 0, seed 42, JSON mode, thinking disabled, 1800 s timeout). |
| metrics2.py | Evaluation v2: numeric equivalence for coordinates/years; repair vs. ontology-enrichment tasks separated; Uberon-graded tissue scoring (exact / subtype / part / more_general / unrelated / abstain); record-clustered bootstrap. |
| plus_agents.py | Improved ontology agent (multilingual rewrite prompt, multi-query candidate retrieval over parenthetical parts, deterministic specificity guard). |
| run_grid.py, queue_worker.py | Run condition x level grids against one llama-server port, one fresh LLM cache per run. |
| b0_variability.py | 500 thesis-size resamples + full-pool B0 runs. |
| analyze.py | Scores every run and computes paired record-bootstrap contrasts. |
| with_server.sh, bench.sh, smoke_llm.py | Start the llama.cpp server around a command; measure its speed; try one condition. |
| replay.py | Checks the current code against the stored runs (see below). |

Environment: Python 3.12, pandas 3.1.1 (GAIA requirements-lock from origin/develop); llama.cpp built from source (commit 01d5774, GGML_NATIVE=ON, no BLAS); model unsloth/Qwen3.5-4B-GGUF Q8_0 @ e87f1764 (sha256 10cc391b...61e1).
Inputs: AADR_v66_p1_1240K.janno (poseidon-framework/aadr-archive, sha256 b29a825f...2ee2); uberon-basic.obo v2026-11-05 (sha256 1f119822...a397).

`replay.py` checks the **current** code against the stored runs: it feeds each run its own cached model answers and compares every cell and change-log entry. No model is needed. The other scripts here belong to commit `6952991`; condition A1 (no Curator) no longer exists in the package, and P2 is now what `B2` does.

```bash
mkdir -p /tmp/replay && tar xzf ../gaia_runs_all.tar.gz -C /tmp/replay && python3 replay.py /tmp/replay/runs $GAIA_ROOT/data/ontologies/uberon-basic.obo
```

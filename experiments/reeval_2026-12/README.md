# GAIA re-evaluation, December 2026

This folder re-evaluates GAIA v0.1.1-tcc (commit `6952991`). The runs were done on 1–2 Dec 2026 in a Claude Science workspace and copied here on 19 Dec 2026. GAIA's own code was **not modified** for these runs: the scripts wrap it from the outside.

The results are in `tables/` and `figures/`.

| Experiment | Input |
|---|---|
| E0 | Rules only (B0) at thesis size, 500 resamples and the full pool |
| E1 | Thesis protocol: 34 test records, conditions B0, B1, B2, A1, A2, A3 and P2 |
| E2 | 500 held-out records with synthetic errors, 3 severities × 3 seeds |
| E3 | 1,798 records with natural errors |

B0 = rules only, B1 = one LLM, B2 = hybrid GAIA, A1–A3 = B2 without the Curator, the LLM normaliser or the LLM ontology step, P2 = B2 with an improved ontology agent.

**Since then,** P2's ontology agent has become GAIA's default, so today's `B2` is P2; the B2 of these tables is now `B2O`. The Curator agent and condition A1 no longer exist. `code/replay.py` confirms that the current code reproduces all 66 stored runs. A second language model and external tissue-mapping baselines are in [`crosscheck_2026-12`](../crosscheck_2026-12/README.md).

## Contents

| Path | What it is |
|---|---|
| `code/` | Evaluation wrapper (see `code/README.md`): harness, evaluation v2 metrics, improved ontology agent (P2), local llama.cpp backend, grid runner, analysis |
| `tables/` | Result tables (`table_*.csv`, `all_runs_v2.csv`, `paired_contrasts_v2.csv`, B0 variability) |
| `figures/` | Fig. 1: evaluation reliability and repair gains. Fig. 2: Uberon-graded tissue mapping |
| `data_e1/` | Reconstructed tissue map (47 AADR skeletal-element strings mapped to Uberon, with a rationale per row) and the n = 50 gold set |
| `data_e2/` | Gold set for the scaled synthetic benchmark (500 held-out records) |
| `data_nat/` | Natural-error benchmark: 1,798 individuals, with author-submitted Poseidon community-archive values as input and AADR v66 values as reference |
| `gaia_runs_all.tar.gz` | Every run's output (input, output, changes, metrics, run_meta) for E1, E2 and E3. Extract here with `tar xzf gaia_runs_all.tar.gz`; this creates `runs/`, which is gitignored |
| `env/` | Locked Python dependencies, the test result of v0.1.1-tcc, and sha256 hashes of the inputs |

## Inputs not stored here

These are large external files. Place them in the repository as GAIA expects:

| File | Source | sha256 |
|---|---|---|
| `data/raw/aadr/AADR_v66_p1_1240K.janno` | Poseidon `aadr-archive` | `b29a825f0a1ae1dd8e14fcfeb06bcbf07301ebc7717e397fc975290df4be2ee2` |
| `data/ontologies/uberon-basic.obo` | Uberon release 2026-11-05 | `1f119822dc2dfd7acf973fa1534e692d971064caecae6b7701d3221f1810a397` |

Model: `unsloth/Qwen3.5-4B-GGUF`, Q8_0 @ `e87f1764` (sha256 `10cc391b…61e1`), served by llama.cpp built from source (commit `01d5774`).

## Re-running

These scripts need the code of commit `6952991`, checked out in a second folder. To test the current code instead, use `code/replay.py` (see `code/README.md`).

```bash
git worktree add ../../../gaia-v0.1.1 6952991
export GAIA_ROOT=$(realpath ../../../gaia-v0.1.1)      # put the inputs above there
cp data_e1/tissue_map_reconstructed.csv $GAIA_ROOT/data/processed/tissue_map.csv
python3 -m pip install -r env/requirements-lock.clean.txt     # Python 3.12

# LLM conditions need a local llama.cpp server on port 8089 (LOCAL_LLM_URL overrides it)
LLAMA_SERVER=/path/to/llama-server code/with_server.sh qwen3.5-4b-q8_0.gguf 16 4 \
    python3 code/run_grid.py data_e2/gold_e2.tsv runs/e2_scaled 8089 B0:medio B2:medio P2:medio --seed 1
python3 code/analyze.py               # scores runs/ and writes paired contrasts
```

The scripts find `data_e2/`, `data_nat/` and `runs/` relative to this folder. E1 reads `$GAIA_ROOT/data/processed/gold.tsv`: rebuild it from `$GAIA_ROOT` with `python3 scripts/build_gold.py --n 50 --seed 42`. The original sample used a hand-made tissue map that was not kept, so the reconstructed one gives a different 50 records; `data_e1/gold_reconstructed_n50.tsv` is the set used here.

## Relation to the rawness work

ENA/SRA records for the same individuals could be added to the natural benchmark. The read-provenance tags from `src/gaia/rawness` (`docs/rawness/`) can be attached to those records with `scripts/curate.py --rawness-calls`.

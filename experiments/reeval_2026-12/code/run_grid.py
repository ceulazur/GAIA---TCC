"""Run GAIA conditions x inputs on a gold file with a local LLM; one fresh cache per run.
usage: run_grid.py <gold.tsv> <out_dir> <port> <cond:level> [<cond:level> ...] [--seed S] [--tag T]"""
import os, sys, json, time, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import harness as H
from local_llm import LocalLLM
from gaia.tabular import read_table, write_table
from gaia.fair import fair_checks, fair_score
MODEL_TAG = os.environ.get('MODEL_TAG', 'qwen3.5-4b-q8_0@unsloth-e87f176')
ap = argparse.ArgumentParser(); ap.add_argument('gold'); ap.add_argument('out'); ap.add_argument('port')
ap.add_argument('jobs', nargs='+'); ap.add_argument('--seed', type=int, default=42); ap.add_argument('--tag', default='')
a = ap.parse_args()
gold = read_table(a.gold)
for job in a.jobs:
    cond, level = job.split(':')
    name = f'{cond}_{level}_s{a.seed}{a.tag}'
    od = os.path.join(a.out, name)
    if os.path.exists(os.path.join(od, 'metrics.json')): continue
    os.makedirs(od, exist_ok=True)
    llm = None if cond == 'B0' else LocalLLM(MODEL_TAG, cache_dir=os.path.join(od, 'cache'), url=f'http://127.0.0.1:{a.port}')
    t = time.time()
    m, out, changes, din = H.run_one(gold, level, cond=cond, seed=a.seed, llm=llm)
    S = H.setup()
    meta = {'condition': cond, 'level': level, 'seed': a.seed, 'n_test_records': len(out), 'model': MODEL_TAG if llm else 'none',
            'wall_s': round(time.time() - t, 1), 'llm_stats': llm.stats if llm else {},
            'fair_after': fair_score(fair_checks(out, S['schema'], S['onto'], license_declared='', changes=changes, df_original=din))}
    json.dump(m, open(os.path.join(od, 'metrics.json'), 'w'), indent=1)
    json.dump(meta, open(os.path.join(od, 'run_meta.json'), 'w'), indent=1)
    write_table(out, os.path.join(od, 'output.tsv')); write_table(din, os.path.join(od, 'input.tsv'))
    with open(os.path.join(od, 'changes.jsonl'), 'w') as fh:
        for c in changes: fh.write(json.dumps(c.__dict__ if hasattr(c, '__dict__') else c, default=str, ensure_ascii=False) + '\n')
    print(name, meta['wall_s'], 's', {k: m['ALL'].get(k) for k in ('accuracy', 'precision', 'recall', 'f1')}, flush=True)

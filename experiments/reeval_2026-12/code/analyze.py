"""Score all runs with metrics v2; paired record-bootstrap contrasts. Writes results/*.csv"""
import os, sys, glob, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import harness as H, metrics2 as M2
from gaia.tabular import read_table
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = H.setup(); G = M2.Graph(os.environ['GAIA_ROOT'] + '/data/ontologies/uberon-basic.obo')
GOLDS = {'e1_thesis_protocol': os.environ['GAIA_ROOT'] + '/data/processed/gold.tsv', 'e2_scaled': W + '/data_e2/gold_e2.tsv', 'e3_natural': W + '/data_nat/natural_gold.tsv'}

def cells(exp, run):
    g = read_table(GOLDS[exp]); g = g[g['split'] == 'test']
    d = f'{W}/runs/{exp}/{run}'
    ct = M2.cell_table(read_table(f'{d}/input.tsv'), read_table(f'{d}/output.tsv'), g, S['schema'], G)
    ct['cell'] = ct.rid + '|' + ct.field
    return ct

KEYS = ['repair_f1', 'repair_precision', 'repair_recall', 'repair_acc', 'regression', 'enrich_exact', 'enrich_part', 'enrich_unrelated', 'enrich_abstain', 'enrich_exact_macro']

def paired(cta, ctb, B=1000, seed=0):
    """difference b - a, resampling records jointly"""
    rng = np.random.default_rng(seed); ids = np.array(sorted(set(cta.rid) & set(ctb.rid)))
    ga, gb = dict(tuple(cta.groupby('rid'))), dict(tuple(ctb.groupby('rid')))
    sa, sb = M2.summarize(cta), M2.summarize(ctb); est = {k: sb[k] - sa[k] for k in KEYS}
    draws = {k: [] for k in KEYS}
    for _ in range(B):
        s = rng.choice(ids, len(ids))
        a = M2.summarize(pd.concat([ga[i] for i in s])); b = M2.summarize(pd.concat([gb[i] for i in s]))
        for k in KEYS: draws[k].append(b[k] - a[k])
    out = {}
    for k in KEYS:
        d = np.array(draws[k], float); d = d[~np.isnan(d)]
        lo, hi = np.percentile(d, [2.5, 97.5]) if len(d) else (np.nan, np.nan)
        out[k] = (est[k], lo, hi)
    return out

if __name__ == '__main__':
    from multiprocessing import Pool
    runs = [(os.path.basename(os.path.dirname(os.path.dirname(p))), os.path.basename(os.path.dirname(p))) for p in glob.glob(f'{W}/runs/*/*/metrics.json')]
    def one(er):
        exp, run = er; ct = cells(exp, run); sm = M2.summarize(ct)
        meta = json.load(open(f'{W}/runs/{exp}/{run}/run_meta.json')); m = json.load(open(f'{W}/runs/{exp}/{run}/metrics.json'))
        return {'experiment': exp, 'run': run, 'condition': meta['condition'], 'level': meta['level'], 'seed': meta['seed'],
                'n_records': meta['n_test_records'], 'orig_f1': m['ALL'].get('f1'), 'orig_accuracy': m['ALL'].get('accuracy'),
                **sm, 'llm_calls': meta['llm_stats'].get('calls', 0), 'llm_tokens': meta['llm_stats'].get('tokens', 0),
                'llm_parse_failures': meta['llm_stats'].get('parse_failures', 0), 'llm_failed_calls': meta['llm_stats'].get('failed_calls', 0), 'wall_s': meta['wall_s']}
    with Pool(32) as p: rows = p.map(one, runs)
    df = pd.DataFrame(rows).sort_values(['experiment', 'level', 'condition', 'seed'])
    df.to_csv(f'{W}/results/all_runs_v2.csv', index=False)
    contrasts = [('B0', 'B2'), ('B2', 'P2'), ('A2', 'B2'), ('A3', 'B2'), ('A1', 'B2'), ('B0', 'P2'), ('B0', 'B1'), ('B1', 'B2')]
    jobs = []
    for exp in df.experiment.unique():
        sub = df[df.experiment == exp]
        for (lv, sd), grp in sub.groupby(['level', 'seed']):
            have = dict(zip(grp.condition, grp.run))
            for a, b in contrasts:
                if a in have and b in have: jobs.append((exp, lv, sd, a, b, have[a], have[b]))
    def pj(j):
        exp, lv, sd, a, b, ra, rb = j
        res = paired(cells(exp, ra), cells(exp, rb), B=int(os.environ.get('BOOT', 1000)))
        return {'experiment': exp, 'level': lv, 'seed': sd, 'contrast': f'{b} - {a}', **{f'{k}': r[0] for k, r in res.items()},
                **{f'{k}_lo': r[1] for k, r in res.items()}, **{f'{k}_hi': r[2] for k, r in res.items()}}
    with Pool(48) as p: crows = p.map(pj, jobs)
    pd.DataFrame(crows).to_csv(f'{W}/results/paired_contrasts_v2.csv', index=False)
    print('runs', len(df), 'contrasts', len(crows))

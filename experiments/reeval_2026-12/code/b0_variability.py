import os, sys, json, random
sys.path.insert(0, os.path.dirname(__file__)); import harness as H
from multiprocessing import Pool
import pandas as pd
KEYS = ['accuracy', 'recall', 'precision', 'f1', 'regression_rate']

def small(rep):
    # replicate the thesis protocol: random 50 eligible records, 16 dev / 34 test, LAMA seed 42
    S = H.setup(); pool = S['pool']
    idx = list(pool.index); random.Random(rep).shuffle(idx)
    g = pool.loc[idx[:50]].reset_index(drop=True); g['split'] = ['dev'] * 16 + ['test'] * 34
    rows = []
    for lv in ('leve', 'medio', 'grave', 'clean'):
        m, *_ = H.run_one(g, lv)
        rows.append({'rep': rep, 'level': lv, **{k: m['ALL'].get(k) for k in KEYS},
                     'tissue_acc': m['by_field']['Source_Tissue']['accuracy']})
    return rows

def full(args):
    lv, seed = args
    S = H.setup(); g = S['pool'].copy(); g['split'] = 'test'
    m, *_ = H.run_one(g, lv, seed=seed)
    return {'level': lv, 'seed': seed, 'n_records': len(g), **{k: m['ALL'].get(k) for k in KEYS},
            'tissue_acc': m['by_field']['Source_Tissue']['accuracy'],
            'by_field': json.dumps({f: v['accuracy'] for f, v in m['by_field'].items()}),
            'by_error_type': json.dumps(m.get('by_error_type', {}))}

if __name__ == '__main__':
    with Pool(48) as p:
        a = [r for rows in p.map(small, range(500), chunksize=4) for r in rows]
        b = p.map(full, [(lv, s) for lv in ('leve', 'medio', 'grave', 'clean') for s in (1, 2, 3, 4, 42)])
    pd.DataFrame(a).to_csv('b0_n34_replicates.csv', index=False)
    pd.DataFrame(b).to_csv('b0_fullpool.csv', index=False)
    print('done', len(a), len(b))

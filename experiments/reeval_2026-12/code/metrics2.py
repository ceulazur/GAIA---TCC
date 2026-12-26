"""Evaluation v2 for GAIA outputs (does not modify GAIA).
- repair task (5 scalar fields): numeric equivalence for coord (|d|<=5e-5) and year; exact otherwise
- enrichment task (Source_Tissue -> Uberon ID): graded by Uberon is_a/part_of paths
- record-clustered bootstrap CIs"""
import re, numpy as np, pandas as pd
from functools import lru_cache

def load_graph(obo_path, isa_only=False):
    par = {}; cur = None
    for line in open(obo_path, encoding='utf-8'):
        line = line.rstrip('\n')
        if line == '[Term]': cur = None
        elif line.startswith('id: '): cur = line[4:].strip(); par.setdefault(cur, set())
        elif cur and line.startswith('is_a: '): par[cur].add(line.split()[1])
        elif cur and not isa_only and line.startswith('relationship: part_of '): par[cur].add(line.split()[2])
    return par

class Graph:
    def __init__(self, obo_path):
        self.par = load_graph(obo_path); self.par_isa = load_graph(obo_path, isa_only=True); self._anc = {}
    def anc(self, t, isa=False):
        key = (t, isa)
        if key not in self._anc:
            par = self.par_isa if isa else self.par
            seen, st = set(), [t]
            while st:
                for p in par.get(st.pop(), ()):
                    if p not in seen: seen.add(p); st.append(p)
            self._anc[key] = seen
        return self._anc[key]
    def relation(self, pred, gold):
        if not pred: return 'abstain'
        if pred == gold: return 'exact'
        if gold in self.anc(pred, isa=True): return 'subtype'        # pred is_a ... gold (more specific kind)
        if gold in self.anc(pred): return 'part'                    # pred part_of ... gold (region of the element)
        if pred in self.anc(gold): return 'more_general'
        return 'unrelated'

def _num(v):
    try: return float(str(v).strip().replace(',', '.'))
    except ValueError: return None

def equal(kind, y, g):
    y, g = str(y).strip(), str(g).strip()
    if kind == 'coord':
        a, b = _num(y), _num(g); return a is not None and b is not None and abs(a - b) <= 5e-5
    if kind == 'year':
        a, b = _num(y), _num(g); return a is not None and b is not None and a == b
    return y == g

def cell_table(din, dout, gold, schema, graph, idc='Poseidon_ID'):
    din, dout, gold = (d.set_index(idc) for d in (din, dout, gold))
    rows = []
    for rid in [i for i in gold.index if i in din.index and i in dout.index]:
        for f in schema.fields:
            x, g = str(din.at[rid, f.name]), str(gold.at[rid, f.target_col])
            y = str(dout.at[rid, f.target_col]) if f.target_col in dout.columns else ''
            y = '' if y == 'nan' else y
            if f.kind == 'ontology':
                rows.append(dict(rid=rid, field=f.name, task='enrich', text=x.strip(), rel=graph.relation(y.strip(), g.strip()) if x.strip() else 'blank_input'))
            else:
                if not x.strip():
                    rows.append(dict(rid=rid, field=f.name, task='missing', kept_blank=(y.strip() == ''))); continue
                needs = not equal(f.kind, x, g); ok = equal(f.kind, y, g); changed = not equal(f.kind, y, x) if y.strip() else False
                rows.append(dict(rid=rid, field=f.name, task='repair', needs=needs, ok=ok, changed=changed))
    return pd.DataFrame(rows)

def summarize(ct):
    r = ct[ct.task == 'repair'].copy()
    for c in ('needs', 'ok', 'changed'): r[c] = r[c].astype(bool)
    e = ct[(ct.task == 'enrich') & (ct.rel != 'blank_input')]
    nd, ch, cl = r[r.needs], r[r.changed], r[~r.needs]
    prec = ch.ok.mean() if len(ch) else np.nan; rec = nd.ok.mean() if len(nd) else np.nan
    out = dict(repair_cells=len(r), repair_acc=r.ok.mean(), repair_recall=rec, repair_precision=prec,
               repair_f1=2 * prec * rec / (prec + rec) if prec + rec > 0 else np.nan,
               regression=(~cl.ok).mean() if len(cl) else np.nan, n_needs=len(nd), n_changed=len(ch),
               enrich_cells=len(e))
    for k in ('exact', 'subtype', 'part', 'more_general', 'unrelated', 'abstain'):
        out[f'enrich_{k}'] = (e.rel == k).mean() if len(e) else np.nan
    if len(e):
        u = e.groupby('text').rel.first()   # per unique tissue string (macro)
        out['enrich_exact_macro'] = (u == 'exact').mean(); out['enrich_unrelated_macro'] = (u == 'unrelated').mean(); out['enrich_unique_texts'] = len(u)
    return out

def bootstrap(ct, B=2000, seed=0, keys=('repair_f1', 'repair_precision', 'repair_recall', 'repair_acc', 'enrich_exact', 'enrich_unrelated')):
    rng = np.random.default_rng(seed); ids = ct.rid.unique(); groups = {k: v for k, v in ct.groupby('rid')}
    est = summarize(ct); res = {}
    draws = {k: [] for k in keys}
    for _ in range(B):
        s = pd.concat([groups[i] for i in rng.choice(ids, len(ids))], ignore_index=True)
        sm = summarize(s)
        for k in keys: draws[k].append(sm[k])
    for k in keys:
        d = np.array(draws[k], float); d = d[~np.isnan(d)]
        res[k] = (est[k], *(np.percentile(d, [2.5, 97.5]) if len(d) else (np.nan, np.nan)))
    return res

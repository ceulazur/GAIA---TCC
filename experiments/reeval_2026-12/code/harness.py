"""Experiment harness around GAIA v0.1.1-tcc (unchanged package code)."""
import os, sys, json, random
ROOT = os.environ.get('GAIA_ROOT')
sys.path[:0] = [ROOT + '/src', ROOT + '/scripts']
import pandas as pd
from gaia.gold import build_gold, read_janno_files
from gaia.schema import load_schema
from gaia.ontology import load_obo
from gaia.perturb import perturb_dataset
from gaia.pipeline import CONDITIONS, run_pipeline
from gaia.metrics import evaluate
from gaia.tabular import read_table

ALIASES = {"AADR_Skeletal_Element": "Source_Tissue", "AADR_Political_Entity": "Country"}
SEV = {"leve": 0.10, "medio": 0.30, "grave": 0.60}
_S = {}

def setup():
    if _S: return _S
    schema = load_schema(f'{ROOT}/config/fields.yaml')
    onto = load_obo(f'{ROOT}/data/ontologies/uberon-basic.obo')
    raw = read_janno_files([f'{ROOT}/data/raw/aadr/AADR_v66_p1_1240K.janno'])
    for s, t in ALIASES.items():
        if s in raw.columns and t not in raw.columns: raw[t] = raw[s]
    tm = read_table(f'{ROOT}/data/processed/tissue_map.csv')
    tmap = {r['text']: r['uberon_id'].strip() for _, r in tm.iterrows() if r['uberon_id'].strip()}
    pool, _ = build_gold(raw, schema, tmap, n=10**9, seed=0)
    _S.update(schema=schema, onto=onto, raw=raw, tmap=tmap, pool=pool)
    return _S

def run_one(gold, level, cond='B0', seed=42, llm=None, split='test'):
    S = setup(); schema, onto = S['schema'], S['onto']
    idc = schema.id_column
    if level == 'clean':
        dirty, log = gold[[idc] + schema.names()].copy(), None
    elif level == 'natural':
        dirty, log = read_table(os.environ['NATURAL_INPUT']), None
    else:
        dirty, log = perturb_dataset(gold, schema, SEV[level], seed)
    g = gold[gold['split'] == split] if split != 'all' else gold
    din = dirty[dirty[idc].isin(set(g[idc]))].reset_index(drop=True)
    import gaia.pipeline as GP
    from gaia.agents import OntologicoAgent as _Orig
    if cond == 'P2':
        from plus_agents import OntologicoPlus
        GP.OntologicoAgent = OntologicoPlus
    try:
        out, changes = run_pipeline(din, schema, onto, llm, CONDITIONS['B2' if cond == 'P2' else cond])
    finally:
        GP.OntologicoAgent = _Orig
    return evaluate(din, out, g, schema, onto, log), out, changes, din

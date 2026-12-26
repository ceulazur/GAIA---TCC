import os, sys, time, json
sys.path.insert(0, os.path.dirname(__file__)); import harness as H
from local_llm import LocalLLM
from gaia.tabular import read_table
gold = read_table(os.environ['GAIA_ROOT'] + '/data/processed/gold.tsv')
llm = LocalLLM('qwen3.5-4b-q8_0@unsloth-e87f176', cache_dir='exp_cache/smoke')
print(llm.complete_json('Translate dente molar into English. Return JSON with normalized key.', 'Answer only with valid JSON.'))
t = time.time(); m, out, ch, din = H.run_one(gold, 'medio', cond='B2', llm=llm)
print('B2 medio n34', round(time.time() - t, 1), 's', {k: m['ALL'][k] for k in ['accuracy', 'recall', 'precision', 'f1', 'regression_rate']},
      'halluc', m['ontology_hallucination_rate'], 'tissue', m['by_field']['Source_Tissue']['accuracy'])
print(llm.stats)

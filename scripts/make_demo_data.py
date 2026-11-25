"""PASSO 2 (teste de fumaça): cria dados FICTÍCIOS em data/demo/ para você testar tudo sem baixar nada.
Uso:  python scripts/make_demo_data.py
"""
import _bootstrap  # noqa: F401
from pathlib import Path

from gaia.demo import DEMO_OBO, DEMO_TISSUE_MAP, demo_gold
from gaia.tabular import write_table

Path("data/demo").mkdir(parents=True, exist_ok=True)
write_table(demo_gold(150), "data/demo/gold.tsv")
Path("data/demo/demo.obo").write_text(DEMO_OBO, encoding="utf-8")
print("Criados: data/demo/gold.tsv e data/demo/demo.obo (IDs de ontologia FICTÍCIOS - só para teste).")
print("Próximo: python scripts/make_lama.py --gold data/demo/gold.tsv --out-dir data/demo")

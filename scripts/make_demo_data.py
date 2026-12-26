"""STEP 2 (smoke test): writes MADE-UP data to data/demo/, to try everything without downloads.
Usage:  python scripts/make_demo_data.py
"""
import _bootstrap  # noqa: F401
from pathlib import Path

from gaia.demo import DEMO_OBO, DEMO_TISSUE_MAP, demo_gold
from gaia.tabular import write_table

Path("data/demo").mkdir(parents=True, exist_ok=True)
write_table(demo_gold(150), "data/demo/gold.tsv")
Path("data/demo/demo.obo").write_text(DEMO_OBO, encoding="utf-8")
print("Written: data/demo/gold.tsv and data/demo/demo.obo (MADE-UP ontology IDs, for tests only).")
print("Next: python scripts/make_lama.py --gold data/demo/gold.tsv --out-dir data/demo")

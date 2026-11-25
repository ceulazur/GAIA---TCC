"""Dados FICTÍCIOS só para testar o pipeline antes de baixar os dados reais. Os IDs da ontologia são inventados."""
import random

import pandas as pd

from .ontology import Ontology

DEMO_OBO = """format-version: 1.2
ontology: demo

[Term]
id: UBERON:9900001
name: tooth
synonym: "teeth" EXACT []
synonym: "dentition element" EXACT []

[Term]
id: UBERON:9900002
name: petrous part of temporal bone
synonym: "petrous bone" EXACT []
synonym: "pars petrosa" EXACT []

[Term]
id: UBERON:9900003
name: femur
synonym: "thigh bone" EXACT []

[Term]
id: UBERON:9900004
name: tibia
synonym: "shin bone" EXACT []

[Term]
id: UBERON:9900005
name: skull
synonym: "cranium" EXACT []

[Term]
id: UBERON:9900006
name: rib

[Term]
id: UBERON:9900007
name: humerus

[Term]
id: UBERON:9900008
name: phalanx of manus

[Term]
id: UBERON:9900009
name: vertebra

[Term]
id: UBERON:9900010
name: hair

[Term]
id: UBERON:9900011
name: bone element
synonym: "bone" EXACT []

[Term]
id: UBERON:9900012
name: temporal bone

[Typedef]
id: part_of
"""

DEMO_TISSUE_MAP = {
    "tooth": "UBERON:9900001", "petrous bone": "UBERON:9900002", "femur": "UBERON:9900003",
    "tibia": "UBERON:9900004", "skull": "UBERON:9900005", "rib": "UBERON:9900006",
    "humerus": "UBERON:9900007", "phalanx": "UBERON:9900008", "vertebra": "UBERON:9900009",
    "hair": "UBERON:9900010", "bone": "UBERON:9900011", "temporal bone (petrous)": "UBERON:9900002",
}

_CENTERS = {"DEU": (51, 10), "ITA": (42, 12), "ESP": (40, -4), "FRA": (46, 2), "GBR": (54, -2), "TUR": (39, 35),
            "CHN": (35, 105), "JPN": (36, 138), "MNG": (47, 105), "KAZ": (48, 67), "PER": (-10, -75), "BRA": (-10, -52),
            "RUS": (60, 100), "EGY": (27, 30), "IND": (22, 79)}


def demo_gold(n=120, seed=7, schema=None):
    rng = random.Random(seed)
    rows = []
    texts = list(DEMO_TISSUE_MAP)
    for i in range(n):
        iso = rng.choice(list(_CENTERS))
        lat0, lon0 = _CENTERS[iso]
        t = rng.choice(texts)
        rows.append({
            "Poseidon_ID": f"DEMO{i:04d}",
            "Genetic_Sex": rng.choice(["M", "F", "U"]),
            "Date_BC_AD_Median": str(rng.randint(-8000, 1600)),
            "Country": iso,
            "Latitude": f"{lat0 + rng.uniform(-4, 4):.4f}",
            "Longitude": f"{lon0 + rng.uniform(-6, 6):.4f}",
            "Source_Tissue": t,
            "Source_Tissue_ID": DEMO_TISSUE_MAP[t],
        })
    gold = pd.DataFrame(rows).astype(str)
    n_dev = int(round(n * 0.33))
    gold["split"] = ["dev"] * n_dev + ["test"] * (n - n_dev)
    return gold


def demo_ontology(tmp_path) -> Ontology:
    from pathlib import Path
    from .ontology import load_obo
    p = Path(tmp_path)
    p.write_text(DEMO_OBO, encoding="utf-8")
    return load_obo(p)

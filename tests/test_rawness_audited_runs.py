"""RULES_v1 contra as 102 auditorias originais (19 de calibração + 83 do Minotaur).

``audited_runs.json.gz`` guarda, por arquivo, as entradas que o rawaudit
usou (stats, histogramas, marcadores, tier0) e o resultado que publicou.
O texto de ``evidence`` fica de fora: aqui ele cita também
``tile_instrument_order``, que o original não escrevia.
"""

import gzip
import json
from collections import Counter
from pathlib import Path

import pytest

from gaia.rawness.rules import classify

RUNS = json.loads(gzip.decompress((Path(__file__).parent / "fixtures" / "rawness" / "audited_runs.json.gz").read_bytes()))


def test_both_sets_are_complete():
    assert Counter(r["set"] for r in RUNS) == {"calibration19": 19, "minotaur83": 83}


@pytest.mark.parametrize("run", RUNS, ids=lambda r: r["tag"])
def test_same_result_as_the_original_audit(run):
    hist = {k: {int(a): b for a, b in run[k].items()} for k in ("lenhist", "qualhist")}
    got = classify(run["stats"], hist["lenhist"], hist["qualhist"], markers=run["markers"],
                   tier0=run["tier0"], mode=run["mode"], udg=run["udg"])
    assert {k: got[k] or "" for k in run["expected"]} == run["expected"]

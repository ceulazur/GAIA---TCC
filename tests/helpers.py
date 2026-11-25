"""Ferramentas compartilhadas pelos testes (dados fictícios e um 'LLM de mentira')."""
import json
import os
import tempfile

from gaia.demo import demo_gold, demo_ontology
from gaia.perturb import PT_COUNTRY, TISSUE_PT
from gaia.rules import norm_sex, norm_year
from gaia.schema import load_schema

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def schema():
    return load_schema(os.path.join(ROOT, "config", "fields.yaml"))


def onto():
    return demo_ontology(os.path.join(tempfile.mkdtemp(), "demo.obo"))


def gold(n=120):
    return demo_gold(n)


PT_TO_ISO = {v.lower(): k for k, v in PT_COUNTRY.items()}
SEX_EXTRA = {"hombre": "M", "männlich": "M", "varão": "M", "mâle": "M", "sexo masculino": "M",
             "mujer": "F", "weiblich": "F", "femme": "F", "sexo feminino": "F",
             "não determinado": "U", "sexo desconhecido": "U"}
EN_TISSUE = {v: k for k, v in TISSUE_PT.items()}


def oracle(prompt):
    """Simula um LLM razoável (para testar o encanamento, não a qualidade de um LLM de verdade)."""
    items = json.loads(prompt.split("ITEMS_JSON: ", 1)[1])
    if prompt.startswith("Field: "):
        field = prompt.split("\n", 1)[0].replace("Field: ", "").strip()
        res = []
        for it in items:
            t = it["text"].strip().lower()
            v = None
            if field == "Country":
                v = PT_TO_ISO.get(t)
            elif field == "Genetic_Sex":
                v = SEX_EXTRA.get(t)
            elif field == "Date_BC_AD_Median":
                v = norm_year(t.replace("ca.", "").strip())
            res.append({"i": it["i"], "value": v, "confidence": 0.9})
        return json.dumps({"results": res})
    if prompt.startswith("Rewrite"):
        res = []
        for it in items:
            words = [EN_TISSUE.get(w.strip("(),"), w) for w in it["text"].lower().split()]
            res.append({"i": it["i"], "term_en": " ".join(words)})
        return json.dumps({"results": res})
    if prompt.startswith("Choose"):
        return json.dumps({"results": [{"i": it["i"], "id": it["candidates"][0]["id"]} for it in items]})
    return '{"results": []}'

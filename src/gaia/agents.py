"""Os três agentes do GAIA. Cada agente tem UM papel e registra tudo o que faz em `ctx.changes`.

  CuradorAgent      detecta problemas (campo vazio, formato inválido, latitude/longitude trocadas)
  NormalizadorAgent corrige: primeiro regras; só chama o LLM quando a regra não resolve
  OntologicoAgent   liga texto livre (ex.: tecido) a um termo de ontologia, SEM aceitar IDs inventados
"""
import json
from collections import defaultdict
from dataclasses import dataclass, field

from . import rules
from .textutil import clean, is_blank

SYSTEM = ("You are a careful metadata curator for ancient DNA sample metadata. "
          "Answer ONLY with valid JSON. If you are not sure, answer null. Never invent values.")

SPECS = {
    "enum": "one of: {values} (genetic sex; M=male, F=female, U=unknown)",
    "year": "calendar year as a signed integer: negative for BC (1200 BC -> -1200), positive for AD. "
            "BP means years before 1950, so year = 1950 - BP",
    "country": "ISO 3166-1 alpha-3 country code, e.g. DEU, BRA, ITA",
    "coord": "decimal degrees (negative for S/W) between {min} and {max}",
}


@dataclass
class Change:
    record_id: str
    field: str
    original: str
    final: str
    agent: str
    origin: str          # rule | llm | abstain | flag
    rule_id: str = ""
    confidence: float = None
    justification: str = ""


@dataclass
class Ctx:
    schema: object
    onto: object = None
    llm: object = None
    changes: list = field(default_factory=list)
    state: dict = field(default_factory=dict)   # (id, campo) -> ok | needs | missing

    def log(self, rid, fname, original, final, agent, origin, rule_id="", confidence=None, why=""):
        self.changes.append(Change(rid, fname, original, final, agent, origin, rule_id, confidence, why))


def _chunks(seq, n):
    for i in range(0, len(seq), n):
        yield seq[i:i + n]


def _items_prompt(header, items, ret):
    return f"{header}\nReturn JSON: {ret}\nITEMS_JSON: {json.dumps(items, ensure_ascii=False)}"


# --------------------------------------------------------------------------------------
class CuradorAgent:
    name = "curador"

    def run(self, ctx, rows):
        idc = ctx.schema.id_column
        for row in rows:
            rid = row[idc]
            for f in ctx.schema.fields:
                raw = row.get(f.name, "")
                key = (rid, f.name)
                if is_blank(raw):
                    ctx.state[key] = "missing"
                    ctx.log(rid, f.name, raw, "", self.name, "flag", "MISSING", None, "campo vazio")
                elif f.kind == "ontology":
                    ctx.state[key] = "needs"
                elif rules.is_valid_target(f, raw, ctx.onto):
                    ctx.state[key] = "ok"
                else:
                    ctx.state[key] = "needs"
                    ctx.log(rid, f.name, raw, raw, self.name, "flag", "INVALID_FORMAT", None, "fora do formato-alvo")
            names = ctx.schema.names()
            if "Latitude" in names and "Longitude" in names and rules.is_swapped(row["Latitude"], row["Longitude"]):
                ctx.log(rid, "Latitude", row["Latitude"], row["Latitude"], self.name, "flag", "SWAPPED_LATLON",
                        None, "latitude fora de [-90, 90]; provável troca com longitude")


# --------------------------------------------------------------------------------------
class NormalizadorAgent:
    name = "normalizador"

    def run(self, ctx, rows, use_llm=False, curated=True):
        idc = ctx.schema.id_column
        names = ctx.schema.names()
        pending = defaultdict(list)    # campo -> [(linha, original)]

        for row in rows:
            rid = row[idc]
            if "Latitude" in names and "Longitude" in names and rules.is_swapped(row["Latitude"], row["Longitude"]):
                lat, lon = row["Latitude"], row["Longitude"]
                row["Latitude"], row["Longitude"] = lon, lat
                ctx.log(rid, "Latitude", lat, lon, self.name, "rule", "R_SWAP_LATLON", 1.0, "latitude e longitude trocadas")
                ctx.log(rid, "Longitude", lon, lat, self.name, "rule", "R_SWAP_LATLON", 1.0, "latitude e longitude trocadas")
                for fn in ("Latitude", "Longitude"):
                    ctx.state[(rid, fn)] = "needs"
            for f in ctx.schema.plain_fields():
                raw = row.get(f.name, "")
                if curated:
                    st = ctx.state.get((rid, f.name), "needs")
                else:
                    st = "missing" if is_blank(raw) else "needs"
                if st == "missing":
                    row[f.name] = ""
                    continue
                cleaned = clean(raw)
                if st == "ok":
                    if cleaned != raw:
                        ctx.log(rid, f.name, raw, cleaned, self.name, "rule", "R_CLEAN", 1.0, "espaços/caracteres invisíveis")
                    row[f.name] = cleaned
                    continue
                new = rules.normalize_value(f, cleaned)
                if new is not None and rules.is_valid_target(f, new):
                    if new != raw:
                        ctx.log(rid, f.name, raw, new, self.name, "rule", f"R_{f.kind.upper()}", 1.0, "regra determinística")
                    row[f.name] = new
                else:
                    row[f.name] = cleaned
                    pending[f.name].append((row, raw))

        for fname, items in pending.items():
            f = ctx.schema.get(fname)
            if not use_llm or ctx.llm is None:
                for row, raw in items:
                    ctx.log(row[idc], fname, raw, row[fname], self.name, "abstain", "NO_RULE", None, "regra não resolveu; LLM desligado")
                continue
            self._llm(ctx, f, items)

    def _llm(self, ctx, f, items):
        idc = ctx.schema.id_column
        spec = SPECS[f.kind].format(values=", ".join(f.values), min=f.min, max=f.max)
        for chunk in _chunks(items, ctx.llm.batch_size):
            payload = [{"i": k, "text": row[f.name]} for k, (row, _) in enumerate(chunk)]
            header = (f"Field: {f.name}\nTarget format: {spec}\n"
                      "Convert each raw value to the target format. If a value is ambiguous or cannot be "
                      "converted reliably, return null.")
            prompt = _items_prompt(header, payload, '{"results": [{"i": <int>, "value": <string or null>, "confidence": <0..1>}]}')
            data = ctx.llm.complete_json(prompt, SYSTEM)
            answers = {}
            if isinstance(data, dict):
                for r in data.get("results", []) or []:
                    if isinstance(r, dict) and "i" in r:
                        answers[r["i"]] = r
            for k, (row, raw) in enumerate(chunk):
                r = answers.get(k, {})
                val = r.get("value")
                val = None if val is None else rules.normalize_value(f, str(val))
                if val is not None and rules.is_valid_target(f, val):
                    conf = r.get("confidence")
                    ctx.log(row[idc], f.name, raw, val, self.name, "llm", "LLM_NORMALIZE",
                            float(conf) if isinstance(conf, (int, float)) else None, "valor convertido pelo LLM e validado")
                    row[f.name] = val
                else:
                    ctx.log(row[idc], f.name, raw, row[f.name], self.name, "abstain", "LLM_UNSURE", None,
                            "LLM não soube ou respondeu valor inválido; original mantido")


# --------------------------------------------------------------------------------------
class OntologicoAgent:
    name = "ontologico"

    def run(self, ctx, rows, use_llm=False):
        idc = ctx.schema.id_column
        onto = ctx.onto
        for f in ctx.schema.ontology_fields():
            for row in rows:
                row[f.target_col] = ""
            if onto is None:
                continue
            texts = sorted({clean(r.get(f.name, "")) for r in rows if not is_blank(r.get(f.name, ""))})
            mapping = {}        # texto -> (id, origem, regra, confiança, porquê)
            unresolved = []
            for t in texts:
                tid = onto.exact(t)
                if tid:
                    mapping[t] = (tid, "rule", "R_EXACT", 1.0, "rótulo/sinônimo exato")
                else:
                    unresolved.append(t)
            if use_llm and ctx.llm is not None and unresolved:
                mapping.update(self._llm(ctx, onto, unresolved))
            for row in rows:
                raw = row.get(f.name, "")
                if is_blank(raw):
                    row[f.name] = ""
                    continue
                t = clean(raw)
                if t in mapping:
                    tid, origin, rid_, conf, why = mapping[t]
                    row[f.name] = onto.label(tid)
                    row[f.target_col] = tid
                    ctx.log(row[idc], f.name, raw, tid, self.name, origin, rid_, conf, why)
                else:
                    row[f.name] = t
                    ctx.log(row[idc], f.name, raw, "", self.name, "abstain", "NO_TERM", None,
                            "nenhum termo confiável encontrado")

    def _llm(self, ctx, onto, texts):
        result = {}
        rewritten = {}
        # Passo 1: reescrever em inglês padrão (ajuda com português, abreviações, etc.)
        for chunk in _chunks(texts, ctx.llm.batch_size):
            payload = [{"i": k, "text": t} for k, t in enumerate(chunk)]
            header = ("Rewrite each tissue/material description as a short standard English anatomical term "
                      "(examples: 'tooth', 'petrous part of temporal bone', 'femur'). Use null if unsure.")
            data = ctx.llm.complete_json(_items_prompt(header, payload, '{"results": [{"i": <int>, "term_en": <string or null>}]}'), SYSTEM)
            if isinstance(data, dict):
                for r in data.get("results", []) or []:
                    if isinstance(r, dict) and r.get("term_en") and isinstance(r.get("i"), int) and r["i"] < len(chunk):
                        rewritten[chunk[r["i"]]] = str(r["term_en"])
        # Passo 2: candidatos locais + escolha do LLM (só entre os candidatos)
        to_choose = []
        for t in texts:
            en = rewritten.get(t)
            tid = onto.exact(en) if en else None
            if tid:
                result[t] = (tid, "llm", "LLM_REWRITE_EXACT", None, f"reescrito como '{en}' e encontrado exato")
                continue
            cands = {}
            for q in (t, en):
                if q:
                    for cid, lab, _ in onto.candidates(q, k=6):
                        cands[cid] = lab
            if cands:
                to_choose.append((t, cands))
        for chunk in _chunks(to_choose, ctx.llm.batch_size):
            payload = [{"i": k, "text": t, "candidates": [{"id": i, "label": l} for i, l in c.items()]}
                       for k, (t, c) in enumerate(chunk)]
            header = ("Choose the ontology term that best matches each description. Choose ONLY from the "
                      "given candidates. If none is a good match, return null.")
            data = ctx.llm.complete_json(_items_prompt(header, payload, '{"results": [{"i": <int>, "id": <candidate id or null>}]}'), SYSTEM)
            answers = {}
            if isinstance(data, dict):
                for r in data.get("results", []) or []:
                    if isinstance(r, dict) and isinstance(r.get("i"), int):
                        answers[r["i"]] = r.get("id")
            for k, (t, cands) in enumerate(chunk):
                cid = answers.get(k)
                if cid in cands:            # NUNCA aceita ID fora da lista de candidatos
                    result[t] = (cid, "llm", "LLM_CHOOSE", None, "escolhido entre candidatos locais")
        return result

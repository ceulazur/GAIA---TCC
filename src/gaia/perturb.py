"""Gerador do dataset "Lama": injeta erros CONHECIDOS em dados corretos (gabarito).

Catálogo de erros (use estes códigos na tabela do TCC):
  E1 campo vazio          E2 formato de data       E3 variação de sexo     E4 variação de país
  E5 coordenadas          E6 erro de digitação     E7 sinônimo de tecido   E8 ruído (espaços/caixa)
Como o valor correto é conhecido, dá para medir acurácia, precisão e recall exatos.
"""
import random

import pandas as pd

from .countries import country_name

# Nomes de país em português: as REGRAS não conhecem estes nomes (só o LLM resolve) -> mede o valor do LLM.
PT_COUNTRY = {
    "DEU": "Alemanha", "ESP": "Espanha", "FRA": "França", "ITA": "Itália", "GBR": "Reino Unido",
    "USA": "Estados Unidos", "RUS": "Rússia", "TUR": "Turquia", "GRC": "Grécia", "HUN": "Hungria",
    "POL": "Polônia", "SWE": "Suécia", "DNK": "Dinamarca", "NOR": "Noruega", "FIN": "Finlândia",
    "AUT": "Áustria", "CHE": "Suíça", "NLD": "Países Baixos", "BEL": "Bélgica", "IRL": "Irlanda",
    "PRT": "Portugal", "EGY": "Egito", "IND": "Índia", "CHN": "China", "JPN": "Japão",
    "MNG": "Mongólia", "KAZ": "Cazaquistão", "UKR": "Ucrânia", "HRV": "Croácia", "SRB": "Sérvia",
    "BGR": "Bulgária", "ROU": "Romênia", "CZE": "República Tcheca", "SVK": "Eslováquia",
    "MEX": "México", "PER": "Peru", "BRA": "Brasil", "ARG": "Argentina", "CHL": "Chile",
    "ISR": "Israel", "IRN": "Irã", "GEO": "Geórgia", "ARM": "Armênia", "EST": "Estônia",
    "LTU": "Lituânia", "LVA": "Letônia", "SVN": "Eslovênia", "ISL": "Islândia", "MAR": "Marrocos",
}

# Variações de sexo. 'conhecidas' estão nas regras; 'desconhecidas' só o LLM resolve.
SEX_KNOWN = {"M": ["Male", "male", "masc", "Masculino", "homem", "XY"], "F": ["Female", "female", "fem", "Feminino", "mulher", "XX"], "U": ["unknown", "Unknown", "desconhecido"]}
SEX_UNKNOWN = {"M": ["hombre", "männlich", "varão", "mâle", "sexo masculino"], "F": ["mujer", "weiblich", "femme", "sexo feminino"], "U": ["não determinado", "sexo desconhecido"]}

# Sinônimos de tecido (inglês -> português), usados no E7.
TISSUE_PT = {"tooth": "dente", "bone": "osso", "petrous": "rochedo petroso", "femur": "fêmur",
             "tibia": "tíbia", "skull": "crânio", "teeth": "dentes", "molar": "molar", "rib": "costela",
             "humerus": "úmero", "phalanx": "falange", "vertebra": "vértebra", "hair": "cabelo"}


def typo(s: str, rng: random.Random) -> str:
    if len(s) < 4:
        return s
    for _ in range(10):
        i = rng.randrange(1, len(s) - 1)
        op = rng.choice(["del", "swap", "dup"])
        if op == "del":
            t = s[:i] + s[i + 1:]
        elif op == "swap":
            t = s[:i] + s[i + 1] + s[i] + s[i + 2:]
        else:
            t = s[:i] + s[i] + s[i:]
        if t != s:
            return t
    return s


def noise(s: str, rng: random.Random) -> str:
    op = rng.choice(["lead", "trail", "double", "upper", "lower", "zw"])
    if op == "lead":
        return "  " + s
    if op == "trail":
        return s + "  "
    if op == "double":
        return s.replace(" ", "  ") if " " in s else s + " "
    if op == "upper":
        return s.upper() if s.upper() != s else s + " "
    if op == "lower":
        return s.lower() if s.lower() != s else s + " "
    return s[:1] + "\u200b" + s[1:]


def _year_variant(y: int, rng):
    opts = []
    if y < 0:
        a = -y
        opts += [f"{a} BC", f"BC {a}", f"{a} BCE", f"{a} a.C.", f"{1950 + a} BP", f"ca. {a} BC"]
    else:
        opts += [f"{y} AD", f"AD {y}", f"{y} CE", f"{1950 - y} BP", f"ca. {y} AD"]
    return rng.choice(opts)


def _country_variant(iso3: str, rng):
    name = country_name(iso3)
    opts = [("E4", name.upper()), ("E4", iso3.lower())]
    from .countries import _table
    iso2 = [k for k, v in _table().by_iso2.items() if v == iso3]
    if iso2:
        opts.append(("E4", iso2[0]))
    if iso3 in PT_COUNTRY:
        opts += [("E4", PT_COUNTRY[iso3])] * 3
    opts.append(("E6", typo(name, rng)))
    return rng.choice(opts)


def _coord_variant(v: float, hemi: tuple, rng):
    r = rng.random()
    if r < 0.5:
        return f"{v:.4f}".replace(".", ",")
    a = abs(v)
    d = int(a)
    m = int((a - d) * 60)
    s = round(((a - d) * 60 - m) * 60, 3)
    letter = hemi[0] if v >= 0 else hemi[1]
    if r < 0.8:
        return f"{d}\u00b0{m}'{s}\"{letter}"
    return f"{a:.4f} {letter}"


def _tissue_variant(text: str, rng):
    words = text.split()
    tr = [TISSUE_PT.get(w.lower().strip("(),"), None) for w in words]
    if any(tr):
        return "E7", " ".join(t or w for t, w in zip(tr, words))
    return "E6", typo(text, rng)


def perturb_dataset(gold: pd.DataFrame, schema, severity: float, seed: int = 42):
    """Devolve (entrada_suja, log_de_erros). `gold` tem colunas-alvo; tecido original em `<campo>` (texto)."""
    rng = random.Random(seed)
    out = gold[[schema.id_column] + schema.names()].copy().astype(str)
    log = []

    def put(i, rid, fname, value, etype):
        out.at[i, fname] = value
        log.append({"record_id": rid, "field": fname, "error_type": etype})

    # Troca latitude/longitude: só em registros em que a troca é detectável (|longitude| > 90)
    names = schema.names()
    if "Latitude" in names and "Longitude" in names:
        for i in out.index:
            try:
                lat, lon = float(gold.at[i, "Latitude"]), float(gold.at[i, "Longitude"])
            except ValueError:
                continue
            if abs(lon) > 90 and abs(lat) <= 90 and rng.random() < severity * 0.5:
                rid = out.at[i, schema.id_column]
                out.at[i, "Latitude"], out.at[i, "Longitude"] = out.at[i, "Longitude"], out.at[i, "Latitude"]
                log.append({"record_id": rid, "field": "Latitude", "error_type": "E5"})
                log.append({"record_id": rid, "field": "Longitude", "error_type": "E5"})

    already = {(r["record_id"], r["field"]) for r in log}
    for i in out.index:
        rid = out.at[i, schema.id_column]
        for f in schema.fields:
            if (rid, f.name) in already or rng.random() >= severity:
                continue
            cur = out.at[i, f.name]
            r = rng.random()
            if r < 0.10:
                put(i, rid, f.name, "", "E1")
                continue
            if r < 0.30:
                put(i, rid, f.name, noise(cur, rng), "E8")
                continue
            if f.kind == "enum":
                pool = SEX_KNOWN.get(cur, []) + SEX_UNKNOWN.get(cur, []) * 2
                put(i, rid, f.name, rng.choice(pool) if pool else noise(cur, rng), "E3")
            elif f.kind == "year":
                put(i, rid, f.name, _year_variant(int(cur), rng), "E2")
            elif f.kind == "country":
                et, v = _country_variant(cur, rng)
                put(i, rid, f.name, v, et)
            elif f.kind == "coord":
                hemi = ("N", "S") if f.name == "Latitude" else ("E", "W")
                put(i, rid, f.name, _coord_variant(float(cur), hemi, rng), "E5")
            elif f.kind == "ontology":
                et, v = _tissue_variant(cur, rng)
                put(i, rid, f.name, v, et)
    return out, pd.DataFrame(log, columns=["record_id", "field", "error_type"])

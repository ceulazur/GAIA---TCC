"""Constrói o gabarito (D1) a partir de arquivos .janno curados."""
import random

import pandas as pd

from .countries import country_to_iso3
from .rules import SEX_MAP
from .tabular import read_table
from .textutil import clean, is_blank


def read_janno_files(paths) -> pd.DataFrame:
    frames = []
    for p in paths:
        df = read_table(p)
        df["source_file"] = str(p)
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def tissue_template(raw: pd.DataFrame, schema, top: int = 60) -> pd.DataFrame:
    """Lista os textos de tecido mais frequentes para você mapear (à mão) a IDs da Uberon."""
    f = schema.ontology_fields()[0]
    vals = [clean(v) for v in raw[f.name] if not is_blank(v)]
    counts = pd.Series(vals).value_counts().head(top)
    return pd.DataFrame({"text": counts.index, "count": counts.values, "uberon_id": "", "uberon_label": ""})


def build_gold(raw: pd.DataFrame, schema, tissue_map: dict, n: int = 400, seed: int = 42, dev_fraction: float = 0.33):
    idc = schema.id_column
    drops = {}
    rows = []
    for _, r in raw.iterrows():
        rid = clean(r.get(idc, ""))
        out = {idc: rid}
        reason = None
        if not rid:
            reason = "sem_id"
        for f in schema.fields:
            if reason:
                break
            v = r.get(f.name, "")
            if is_blank(v):
                reason = f"vazio:{f.name}"
                break
            v = clean(v)
            if f.kind == "enum":
                t = v if v in f.values else None
                if t is None and v.lower() in SEX_MAP and SEX_MAP[v.lower()] in f.values:
                    t = SEX_MAP[v.lower()]
                if t is None:
                    reason = f"invalido:{f.name}"
                out[f.name] = t
            elif f.kind == "year":
                try:
                    out[f.name] = str(int(round(float(v))))
                except ValueError:
                    reason = f"invalido:{f.name}"
            elif f.kind == "country":
                iso = country_to_iso3(v, fuzzy=False)
                if iso is None:
                    reason = f"pais_desconhecido"
                out[f.name] = iso
            elif f.kind == "coord":
                try:
                    x = float(v.replace(",", "."))
                    if not (f.min <= x <= f.max):
                        raise ValueError
                    out[f.name] = f"{x:.4f}"
                except ValueError:
                    reason = f"invalido:{f.name}"
            elif f.kind == "ontology":
                tid = tissue_map.get(v)
                if not tid:
                    reason = "tecido_sem_mapeamento"
                out[f.name] = v
                out[f.target_col] = tid
        if reason:
            drops[reason] = drops.get(reason, 0) + 1
        else:
            rows.append(out)
    gold = pd.DataFrame(rows).astype(str)
    gold = gold.drop_duplicates(subset=[idc])
    rng = random.Random(seed)
    idx = list(gold.index)
    rng.shuffle(idx)
    gold = gold.loc[idx[:n]].reset_index(drop=True)
    n_dev = int(round(len(gold) * dev_fraction))
    gold["split"] = ["dev"] * n_dev + ["test"] * (len(gold) - n_dev)
    report = {"linhas_lidas": len(raw), "linhas_validas": len(rows), "linhas_no_gabarito": len(gold),
              "descartadas_por_motivo": dict(sorted(drops.items(), key=lambda kv: -kv[1]))}
    return gold, report

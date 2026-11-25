"""Orquestração: executa os agentes na ordem e devolve a tabela curada + o log de alterações."""
from dataclasses import dataclass

import pandas as pd

from .agents import SYSTEM, Change, Ctx, CuradorAgent, NormalizadorAgent, OntologicoAgent, _chunks
from .textutil import clean


@dataclass
class PipelineConfig:
    mode: str = "gaia"          # rules (B0) | single_llm (B1) | gaia (B2 e ablações)
    use_curador: bool = True    # A1: False = sem o Curador
    llm_normalizer: bool = True  # A2: False = Normalizador só com regras
    llm_ontology: bool = True   # A3: False = Ontológico só com correspondência exata


CONDITIONS = {
    "B0": PipelineConfig(mode="rules"),
    "B1": PipelineConfig(mode="single_llm"),
    "B2": PipelineConfig(mode="gaia"),
    "A1": PipelineConfig(mode="gaia", use_curador=False),
    "A2": PipelineConfig(mode="gaia", llm_normalizer=False),
    "A3": PipelineConfig(mode="gaia", llm_ontology=False),
}


def single_llm_curation(rows, schema, llm, ctx):
    """B1: UM único LLM, UM prompt, faz tudo (sem agentes, sem regras, sem validação)."""
    idc = schema.id_column
    lines = []
    for f in schema.fields:
        if f.kind == "enum":
            lines.append(f"- {f.name}: one of {', '.join(f.values)}")
        elif f.kind == "year":
            lines.append(f"- {f.name}: signed integer year (negative for BC; BP = years before 1950)")
        elif f.kind == "country":
            lines.append(f"- {f.name}: ISO 3166-1 alpha-3 code")
        elif f.kind == "coord":
            lines.append(f"- {f.name}: decimal degrees with 4 decimals")
        else:
            lines.append(f"- {f.target_col}: Uberon identifier (UBERON:xxxxxxx) of the tissue/material in {f.name}")
    header = ("Standardize these ancient DNA sample metadata records. Target formats:\n" + "\n".join(lines) +
              "\nUse an empty string for values that are missing or unknown.")
    for chunk in _chunks(rows, max(5, llm.batch_size // 2)):
        payload = [{"id": r[idc], **{f.name: r.get(f.name, "") for f in schema.fields}} for r in chunk]
        prompt = (f"{header}\nReturn JSON: {{\"records\": [{{\"id\": ..., <one key per target field>}}]}}\n"
                  f"ITEMS_JSON: {__import__('json').dumps(payload, ensure_ascii=False)}")
        data = llm.complete_json(prompt, SYSTEM)
        answers = {}
        if isinstance(data, dict):
            for r in data.get("records", []) or []:
                if isinstance(r, dict) and "id" in r:
                    answers[str(r["id"])] = r
        for row in chunk:
            ans = answers.get(row[idc], {})
            for f in schema.fields:
                before = row.get(f.name, "")
                new = ans.get(f.target_col, None)
                if new is None:
                    new = before if f.kind != "ontology" else ""
                new = clean(new)
                if f.kind == "ontology":
                    row[f.target_col] = new
                else:
                    row[f.name] = new
                if new != before:
                    ctx.log(row[idc], f.name, before, new, "llm_unico", "llm", "SINGLE_PROMPT", None, "")
    return rows


def run_pipeline(df_in, schema, onto, llm, cfg: PipelineConfig):
    rows = df_in.astype(str).to_dict("records")
    ctx = Ctx(schema=schema, onto=onto, llm=llm)
    if cfg.mode == "single_llm":
        if llm is None:
            raise ValueError("A condição B1 precisa de um LLM configurado.")
        for r in rows:
            for f in schema.ontology_fields():
                r[f.target_col] = ""
        single_llm_curation(rows, schema, llm, ctx)
    else:
        use_llm = cfg.mode == "gaia" and llm is not None
        if cfg.use_curador:
            CuradorAgent().run(ctx, rows)
        NormalizadorAgent().run(ctx, rows, use_llm=use_llm and cfg.llm_normalizer, curated=cfg.use_curador)
        OntologicoAgent().run(ctx, rows, use_llm=use_llm and cfg.llm_ontology)
    cols = [schema.id_column]
    for f in schema.fields:
        cols.append(f.name)
        if f.kind == "ontology":
            cols.append(f.target_col)
    extra = [c for c in df_in.columns if c not in cols]
    df_out = pd.DataFrame(rows)
    for c in cols:
        if c not in df_out.columns:
            df_out[c] = ""
    return df_out[cols + extra].astype(str), ctx.changes

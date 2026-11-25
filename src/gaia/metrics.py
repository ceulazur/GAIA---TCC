"""Métricas por CÉLULA (registro x campo).

Para cada célula com valor correto g (gabarito) e entrada x, saída y:
  precisa_correção = (x != g)        alterada = (y != x)        correta = (y == g)
  acurácia  = corretas / células avaliadas
  recall    = (precisa_correção e correta) / precisa_correção
  precisão  = (alterada e correta) / alteradas
  regressão = (x == g e y != g) / (x == g)            -> o sistema estragou algo que estava certo
  célula vazia na entrada (x == ''): vale 'mantida em branco' se y == '' (o sistema não inventou valor)
Campos de ontologia: x = texto livre, g e y = ID do termo (coluna <campo>_ID).
"""
import pandas as pd

from .textutil import clean


def _safe_div(a, b):
    return round(a / b, 4) if b else None


def _f1(p, r):
    if p is None or r is None or (p + r) == 0:
        return None
    return round(2 * p * r / (p + r), 4)


def evaluate(df_in, df_out, df_gold, schema, onto=None, errors=None):
    """Devolve dict com métricas gerais ('ALL'), por campo e (se `errors` for dado) por tipo de erro."""
    idc = schema.id_column
    din = df_in.set_index(idc)
    dout = df_out.set_index(idc)
    dg = df_gold.set_index(idc)
    ids = [i for i in dg.index if i in din.index and i in dout.index]

    err_type = {}
    if errors is not None and len(errors):
        for _, r in errors.iterrows():
            err_type[(r["record_id"], r["field"])] = r["error_type"]

    rows = []
    for f in schema.fields:
        tcol = f.target_col
        for rid in ids:
            g = str(dg.at[rid, tcol])
            if g == "" or g == "nan":
                continue
            x = str(din.at[rid, f.name])
            y = str(dout.at[rid, tcol]) if tcol in dout.columns else ""
            if x.strip() == "":
                rows.append({"field": f.name, "kind": "missing", "kept_blank": y.strip() == "", "etype": "E1"})
                continue
            needs = x != g
            if f.kind == "ontology":
                changed = (y != "" and y != x)
            else:
                changed = (y != x)
            rows.append({"field": f.name, "kind": "cell", "needs": needs, "changed": changed,
                         "correct": y == g, "etype": err_type.get((rid, f.name), "-")})
    cells = pd.DataFrame(rows)

    def summarize(sub):
        c = sub[sub["kind"] == "cell"].copy()
        for col in ("needs", "changed", "correct"):
            if col in c.columns:
                c[col] = c[col].astype(bool)
        m = sub[sub["kind"] == "missing"].copy()
        if "kept_blank" in m.columns:
            m["kept_blank"] = m["kept_blank"].astype(bool)
        n = len(c)
        needs = c[c["needs"]]
        changed = c[c["changed"]]
        clean_cells = c[~c["needs"]]
        rec = _safe_div(int(needs["correct"].sum()), len(needs))
        prec = _safe_div(int(changed["correct"].sum()), len(changed))
        return {
            "n_cells": n,
            "accuracy": _safe_div(int(c["correct"].sum()), n),
            "recall": rec,
            "precision": prec,
            "f1": _f1(prec, rec),
            "regression_rate": _safe_div(int((~clean_cells["correct"]).sum()), len(clean_cells)),
            "n_missing_cells": len(m),
            "missing_kept_blank": _safe_div(int(m["kept_blank"].sum()), len(m)) if len(m) else None,
        }

    result = {"ALL": summarize(cells) if len(cells) else {}}
    result["by_field"] = {f.name: summarize(cells[cells["field"] == f.name]) for f in schema.fields} if len(cells) else {}
    if errors is not None and len(cells):
        by_type = {}
        for et in sorted(set(cells["etype"]) - {"-"}):
            sub = cells[(cells["etype"] == et) & (cells["kind"] == "cell")].copy()
            if len(sub):
                sub["correct"] = sub["correct"].astype(bool)
                by_type[et] = {"n": len(sub), "recall": _safe_div(int(sub["correct"].sum()), len(sub))}
        result["by_error_type"] = by_type

    # alucinação ontológica: IDs produzidos que não existem na ontologia
    if onto is not None:
        total = bad = 0
        for f in schema.ontology_fields():
            if f.target_col in dout.columns:
                for v in dout[f.target_col].astype(str):
                    if clean(v):
                        total += 1
                        bad += 0 if onto.has(clean(v)) else 1
        result["ontology_hallucination_rate"] = _safe_div(bad, total) if total else None
        result["ontology_ids_produced"] = total
    return result

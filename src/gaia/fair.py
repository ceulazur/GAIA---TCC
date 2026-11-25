"""Verificador FAIR por REGRAS (não usa LLM). É uma aproximação operacional dos princípios, não uma certificação."""
from . import rules
from .textutil import clean


def _frac(n, d):
    return None if d == 0 else round(n / d, 4)


def _col(df, name):
    """Valores da coluna; se a coluna não existe, conta como TODAS vazias (ex.: IDs de ontologia antes da curadoria)."""
    return list(df[name]) if name in df.columns else [""] * len(df)


def fair_checks(df, schema, onto=None, license_declared="", changes=None, df_original=None):
    """Devolve lista de verificações [{id, principio, descricao, score, detalhe}]. score None = não se aplica."""
    idc = schema.id_column
    checks = []

    def add(cid, principle, desc, score, detail=""):
        checks.append({"id": cid, "principle": principle, "description": desc, "score": score, "detail": detail})

    ids = [clean(v) for v in df[idc]]
    add("F1", "Findable", "Identificador único e não vazio por registro",
        _frac(len(set(i for i in ids if i)) , len(ids)) if ids else None, f"{len(ids)} registros")

    filled = total = 0
    for f in schema.fields:
        for v in _col(df, f.target_col):
            total += 1
            filled += 1 if clean(v) else 0
    add("F2", "Findable", "Completude dos campos descritivos (preenchidos / total)", _frac(filled, total))

    if "Publication" in df.columns:
        add("A1", "Accessible", "Referência de publicação preenchida",
            _frac(sum(1 for v in df["Publication"] if clean(v)), len(df)))
    else:
        add("A1", "Accessible", "Referência de publicação preenchida", None, "coluna 'Publication' ausente")

    ok = n = 0
    for f in schema.plain_fields():
        for v in df[f.name] if f.name in df.columns else []:
            if clean(v):
                n += 1
                ok += 1 if rules.is_valid_target(f, v) else 0
    add("I1", "Interoperable", "Valores no formato-alvo (enumerações, ISO, anos e coordenadas válidos)", _frac(ok, n))

    ok = n = 0
    for f in schema.ontology_fields():
        for v in _col(df, f.target_col):
            n += 1
            ok += 1 if (clean(v) and onto is not None and onto.has(clean(v))) else 0
    add("I2", "Interoperable", "Termos com identificador de ontologia válido", _frac(ok, n) if n else None)

    add("R1", "Reusable", "Licença declarada", 1.0 if clean(license_declared) else 0.0, clean(license_declared))

    if changes is not None and df_original is not None:
        logged = {(c.record_id, c.field) for c in changes if c.origin in ("rule", "llm")}
        o = df_original.set_index(idc)
        d = df.set_index(idc)
        changed = covered = 0
        for f in schema.fields:
            col = f.target_col
            for rid in d.index:
                if rid not in o.index or col not in d.columns:
                    continue
                before = str(o.at[rid, f.name]) if f.name in o.columns else ""
                after = str(d.at[rid, col])
                if f.kind == "ontology" and after == "":
                    continue          # não achou termo: nada foi alterado
                if before != after:
                    changed += 1
                    covered += 1 if (rid, f.name) in logged else 0
        add("R2", "Reusable", "Toda alteração tem registro de proveniência", _frac(covered, changed) if changed else 1.0,
            f"{changed} células alteradas")
    else:
        add("R2", "Reusable", "Toda alteração tem registro de proveniência", None, "sem log")
    return checks


def fair_score(checks):
    vals = [c["score"] for c in checks if c["score"] is not None]
    return round(sum(vals) / len(vals), 4) if vals else None

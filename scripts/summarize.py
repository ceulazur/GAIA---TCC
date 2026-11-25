"""PASSO 10: junta os metrics.json de todas as execuções numa tabela (experimentos/resumo.csv)."""
import _bootstrap  # noqa: F401
import json
from pathlib import Path

import pandas as pd

rows = []
for d in sorted(Path("experimentos").glob("*/")):
    mp, rp = d / "metrics.json", d / "run_meta.json"
    if not (mp.exists() and rp.exists()):
        continue
    m, r = json.loads(mp.read_text(encoding="utf-8")), json.loads(rp.read_text(encoding="utf-8"))
    a = m.get("ALL", {})
    s = r.get("llm_stats", {})
    rows.append({"pasta": d.name, "condicao": r["condition"], "entrada": Path(r["input"]).stem, "split": r["split"],
                 "modelo": r.get("model"), "acuracia": a.get("accuracy"), "recall": a.get("recall"),
                 "precisao": a.get("precision"), "f1": a.get("f1"), "regressao": a.get("regression_rate"),
                 "alucinacao_onto": m.get("ontology_hallucination_rate"), "chamadas_llm": s.get("calls", 0),
                 "tokens": s.get("tokens", 0), "segundos_llm": round(s.get("seconds", 0), 1)})
df = pd.DataFrame(rows)
if df.empty:
    print("Nenhuma execução encontrada em experimentos/")
else:
    df.to_csv("experimentos/resumo.csv", index=False, encoding="utf-8")
    print(df.drop(columns=["pasta"]).to_string(index=False))
    print("\nSalvo em experimentos/resumo.csv")

"""Escrita dos resultados de uma execução: tabelas, log de alterações, relatório e metadados."""
import json
import subprocess
from collections import Counter
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from .tabular import write_table


def _git_commit():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, timeout=5).stdout.strip()
    except Exception:
        return ""


def write_run(out_dir, df_out, changes, meta, metrics=None, fair_before=None, fair_after=None):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_table(df_out, out / "output.tsv")
    (out / "output.json").write_text(json.dumps(df_out.to_dict("records"), ensure_ascii=False, indent=1), encoding="utf-8")
    with open(out / "changes.jsonl", "w", encoding="utf-8") as f:
        for c in changes:
            f.write(json.dumps(asdict(c), ensure_ascii=False) + "\n")
    meta = {**meta, "git_commit": _git_commit(), "timestamp_utc": datetime.now(timezone.utc).isoformat()}
    (out / "run_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    if metrics is not None:
        (out / "metrics.json").write_text(json.dumps(metrics, ensure_ascii=False, indent=2), encoding="utf-8")

    by = Counter((c.agent, c.origin) for c in changes)
    by_field = Counter((c.field, c.origin) for c in changes if c.origin in ("rule", "llm", "abstain"))
    lines = ["# Relatório da execução", "", f"- Condição: **{meta.get('condition')}**",
             f"- Entrada: `{meta.get('input')}`", f"- Registros: {len(df_out)}",
             f"- Modelo: {meta.get('model', '-')}", f"- Chamadas ao LLM: {meta.get('llm_stats', {}).get('calls', 0)}"
             f" (cache: {meta.get('llm_stats', {}).get('cache_hits', 0)})", "",
             "## Alterações por agente e origem", "", "| agente | origem | quantidade |", "|---|---|---|"]
    lines += [f"| {a} | {o} | {n} |" for (a, o), n in sorted(by.items())]
    lines += ["", "## Por campo", "", "| campo | origem | quantidade |", "|---|---|---|"]
    lines += [f"| {f} | {o} | {n} |" for (f, o), n in sorted(by_field.items())]
    if fair_before is not None and fair_after is not None:
        lines += ["", "## Verificação FAIR (por regras)", "", f"Pontuação antes: **{fair_before['score']}** | depois: **{fair_after['score']}**", "",
                  "| id | princípio | descrição | antes | depois |", "|---|---|---|---|---|"]
        b = {c["id"]: c["score"] for c in fair_before["checks"]}
        for c in fair_after["checks"]:
            lines.append(f"| {c['id']} | {c['principle']} | {c['description']} | {b.get(c['id'])} | {c['score']} |")
    if metrics:
        a = metrics.get("ALL", {})
        lines += ["", "## Métricas gerais", "", "| métrica | valor |", "|---|---|"]
        lines += [f"| {k} | {v} |" for k, v in a.items()]
        if "ontology_hallucination_rate" in metrics:
            lines.append(f"| ontology_hallucination_rate | {metrics['ontology_hallucination_rate']} |")
    (out / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

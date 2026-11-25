
"""Diagnóstico da qualidade dos metadados do GAIA."""

from collections import Counter
from dataclasses import dataclass, asdict

from .textutil import classify_value


@dataclass
class Diagnostic:

    code: str
    category: str
    field: str
    description: str
    scientific_impact: str
    capability: str
    recommendation: str

    record_id: str = ""
    source_row: int | None = None
    original_value: str = ""
    severity: str = "INFO"
    status: str = "DETECTED"
    suggested_value: str | None = None

    def to_dict(self):
        return asdict(self)


def diagnose_structure(df, schema):
    """Identifica campos esperados ausentes na tabela."""

    diagnostics = []

    expected_fields = list(dict.fromkeys([
        schema.id_column,
        *schema.names()
    ]))

    for field_name in expected_fields:

        if field_name not in df.columns:

            diagnostics.append(
                Diagnostic(
                    code="D01",
                    category="STRUCTURE",
                    field=field_name,
                    description="Coluna esperada ausente.",
                    scientific_impact=(
                        "Limita as verificações de qualidade "
                        "relacionadas a este metadado."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Verificar o mapeamento das colunas "
                        "ou consultar a fonte original."
                    ),
                    severity="WARNING"
                )
            )

    return diagnostics


def profile_completeness(df, fields):
    """Calcula a disponibilidade dos campos selecionados."""

    profiles = []

    for field_name in fields:

        if field_name not in df.columns:
            continue

        classifications = [
            classify_value(value, field_name)
            for value in df[field_name]
        ]

        counts = Counter(classifications)

        total = len(df)
        present = counts.get("PRESENT", 0)

        profiles.append({
            "field": field_name,
            "total": total,
            "present": present,
            "missing": counts.get("MISSING", 0),
            "unknown": counts.get("UNKNOWN", 0),
            "unavailable": counts.get("UNAVAILABLE", 0),
            "context_dependent": counts.get(
                "CONTEXT_DEPENDENT", 0
            ),
            "classification_counts": dict(counts),
            "availability_pct": round(
                present / total * 100, 2
            ) if total else None
        })

    return profiles


def diagnose_chronology(df, id_column="Poseidon_ID"):
    """Verifica a consistência dos intervalos calendários."""

    diagnostics = []

    fields = [
        "Date_BC_AD_Start",
        "Date_BC_AD_Median",
        "Date_BC_AD_Stop"
    ]

    if not all(field in df.columns for field in fields):
        return diagnostics

    for position, (_, row) in enumerate(
        df.iterrows(), start=1
    ):

        raw = [str(row[field]) for field in fields]

        try:
            start, median, stop = map(int, raw)

        except (ValueError, TypeError):
            continue

        if not start <= median <= stop:

            diagnostics.append(
                Diagnostic(
                    code="D06",
                    category="CHRONOLOGY",
                    field=";".join(fields),
                    record_id=str(row.get(id_column, "")),
                    source_row=position,
                    original_value=";".join(raw),
                    description=(
                        "Intervalo cronológico inconsistente."
                    ),
                    scientific_impact=(
                        "Pode comprometer a contextualização "
                        "temporal do registro."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Verificar as datas na fonte original. "
                        "Não alterar automaticamente."
                    ),
                    severity="WARNING",
                    status="REVIEW_REQUIRED"
                )
            )

    return diagnostics

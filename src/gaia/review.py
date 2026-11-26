
"""Supervisão humana das sugestões de curadoria do GAIA."""

from copy import deepcopy
from dataclasses import dataclass, field
from datetime import datetime, timezone
from hashlib import sha256
import json

import pandas as pd

from . import rules
from .agents import Change
from .diagnostics import run_diagnostics
from .textutil import classify_value


# ============================================================
# Estruturas da revisão humana
# ============================================================

@dataclass
class ReviewDecision:

    suggestion_id: str
    action: str
    value: str | None = None
    justification: str = ""


@dataclass
class ReviewResult:

    curated: pd.DataFrame

    changes: list[Change] = field(
        default_factory=list
    )

    decisions: list[dict] = field(
        default_factory=list
    )

    pending: list[dict] = field(
        default_factory=list
    )

    diagnostics: dict = field(
        default_factory=dict
    )

    metadata: dict = field(
        default_factory=dict
    )


# ============================================================
# Funções auxiliares
# ============================================================

def _utc_now():

    return datetime.now(
        timezone.utc
    ).isoformat()


def _suggestion_id(suggestion):

    """Gera uma identificação estável para a sugestão."""

    payload = json.dumps(
        suggestion,
        ensure_ascii=False,
        sort_keys=True,
    )

    return sha256(
        payload.encode("utf-8")
    ).hexdigest()


def _target_fields(schema):

    """Relaciona os campos editáveis às suas especificações."""

    return {
        f.target_col: f
        for f in schema.fields
        if f.target_col != schema.id_column
    }


# ============================================================
# Preparação das sugestões
# ============================================================

def prepare_review_queue(result):

    """Seleciona sugestões que permitem intervenção humana.

    Falhas de API e notificações técnicas não são tratadas
    como propostas de alteração dos metadados.
    """

    queue = []

    seen = set()

    required = {
        "record_id",
        "source_row",
        "field",
        "original",
        "proposed",
        "agent",
    }

    for suggestion in result.suggestions:

        if not isinstance(suggestion, dict):
            continue

        if suggestion.get("status") != "REVIEW_REQUIRED":
            continue

        if not required.issubset(suggestion):
            continue

        if type(suggestion["source_row"]) is not int:
            continue

        if not isinstance(suggestion["proposed"], str):
            continue

        if not suggestion["proposed"].strip():
            continue

        item = deepcopy(suggestion)

        sid = _suggestion_id(item)

        if sid in seen:
            continue

        seen.add(sid)

        item["suggestion_id"] = sid

        queue.append(item)

    return queue


# ============================================================
# Validação das intervenções
# ============================================================

def _validate_location(
    df,
    suggestion,
    schema,
    blocked_fields,
):

    """Confirma que a sugestão pertence à célula esperada."""

    position = suggestion["source_row"]

    if not 1 <= position <= len(df):

        raise ValueError(
            "Linha de origem inválida."
        )

    field_name = suggestion["field"]

    fields = _target_fields(schema)

    if field_name not in fields:

        raise ValueError(
            f"Campo não autorizado para revisão: {field_name}"
        )

    spec = fields[field_name]

    if (
        field_name in blocked_fields
        or spec.name in blocked_fields
    ):

        raise ValueError(
            f"Campo bloqueado: {field_name}"
        )

    if field_name not in df.columns:

        raise ValueError(
            f"Campo inexistente: {field_name}"
        )

    index = position - 1

    row = df.iloc[index]

    current_id = str(
        row.get(schema.id_column, "")
    )

    if current_id != str(suggestion["record_id"]):

        raise ValueError(
            "O identificador do registro não corresponde "
            "à sugestão."
        )

    current_value = str(row[field_name])

    if current_value != str(suggestion["original"]):

        raise ValueError(
            "O valor atual não corresponde ao valor "
            "original da sugestão."
        )

    return index, spec, current_value


def _validate_value(
    spec,
    value,
    row,
    onto,
):

    """Valida o valor escolhido pelo pesquisador."""

    if not isinstance(value, str):

        raise ValueError(
            "O valor informado deve ser uma string."
        )

    value = value.strip()

    if not value:

        raise ValueError(
            "O valor informado está vazio."
        )

    if spec.kind == "ontology":

        if onto is None:

            raise ValueError(
                "A ontologia precisa estar disponível."
            )

        if not onto.has(value):

            raise ValueError(
                f"Identificador ontológico inexistente: {value}"
            )

        raw = row.get(spec.name, "")

        if classify_value(raw, spec.name) != "PRESENT":

            raise ValueError(
                "Não existe uma descrição anatômica "
                "disponível para fundamentar a associação."
            )

    elif not rules.is_valid_target(
        spec,
        value,
        onto,
    ):

        raise ValueError(
            f"Valor incompatível com o formato de {spec.name}."
        )

    return value


# ============================================================
# Aplicação das decisões humanas
# ============================================================

def apply_review(
    result,
    decisions,
    schema,
    onto=None,
):

    """Aplica decisões humanas sobre uma cópia do resultado.

    O resultado automático permanece intacto.

    A função recebe o conjunto acumulado de decisões da
    revisão e não realiza novas chamadas ao LLM.
    """

    # A revisão deve utilizar o mesmo esquema da curadoria automática.
    schema = getattr(result, "operational_schema", None) or schema
    if schema is None:
        raise ValueError("Esquema operacional não informado.")

    started_at = _utc_now()

    curated = result.curated.copy(
        deep=True
    )

    blocked = set(
        result.blocked_fields
    )

    queue = prepare_review_queue(result)

    suggestions = {
        item["suggestion_id"]: item
        for item in queue
    }

    human_changes = []

    decision_log = []

    resolved = set()

    touched_cells = set()

    seen_decisions = set()

    for decision in decisions:

        if not isinstance(decision, ReviewDecision):

            raise TypeError(
                "Decisão de revisão inválida."
            )

        sid = decision.suggestion_id

        if sid not in suggestions:

            raise ValueError(
                "Sugestão desconhecida."
            )

        if sid in seen_decisions:

            raise ValueError(
                "Mais de uma decisão para a mesma sugestão."
            )

        seen_decisions.add(sid)

        action = decision.action.strip().upper()

        if action not in {
            "APPROVE",
            "EDIT",
            "REJECT",
            "PENDING",
        }:

            raise ValueError(
                f"Ação inválida: {action}"
            )

        if action == "PENDING":
            continue

        suggestion = suggestions[sid]

        index, spec, original = _validate_location(
            curated,
            suggestion,
            schema,
            blocked,
        )

        field_name = suggestion["field"]

        cell = (index, field_name)

        if cell in touched_cells:

            raise ValueError(
                "Mais de uma decisão para a mesma célula."
            )

        justification = decision.justification.strip()

        if not justification:

            raise ValueError(
                "Informe a justificativa da decisão humana."
            )

        proposed = suggestion["proposed"]

        final = original

        # ----------------------------------------------------
        # Aprovação ou edição
        # ----------------------------------------------------

        if action in {"APPROVE", "EDIT"}:

            candidate = (
                proposed
                if action == "APPROVE"
                else decision.value
            )

            final = _validate_value(
                spec,
                candidate,
                curated.iloc[index],
                onto,
            )

            column_index = curated.columns.get_loc(
                field_name
            )

            curated.iat[
                index,
                column_index,
            ] = final

            if final != original:

                human_changes.append(
                    Change(
                        record_id=str(
                            suggestion["record_id"]
                        ),
                        field=field_name,
                        original=original,
                        final=final,
                        agent="human_reviewer",
                        origin="human",
                        rule_id=f"HUMAN_{action}",
                        justification=justification,
                        source_row=suggestion["source_row"],
                    )
                )

        # ----------------------------------------------------
        # Registro da decisão, incluindo rejeições
        # ----------------------------------------------------

        decision_log.append({
            "suggestion_id": sid,
            "record_id": str(
                suggestion["record_id"]
            ),
            "source_row": suggestion["source_row"],
            "field": field_name,
            "original": original,
            "proposed": proposed,
            "final": final,
            "suggested_by": suggestion["agent"],
            "origin": "human",
            "decision": action,
            "justification": justification,
            "applied": final != original,
            "timestamp": _utc_now(),
        })

        resolved.add(sid)

        touched_cells.add(cell)

    # --------------------------------------------------------
    # Preservação estrutural
    # --------------------------------------------------------

    if len(curated) != len(result.curated):

        raise RuntimeError(
            "A revisão alterou a quantidade de registros."
        )

    if list(curated.columns) != list(result.curated.columns):

        raise RuntimeError(
            "A revisão alterou a estrutura da tabela."
        )

    protected = blocked | {schema.id_column}

    protected.update(
        f.name
        for f in schema.ontology_fields()
    )

    for column in protected:

        if column in curated.columns:

            if not curated[column].equals(
                result.curated[column]
            ):

                raise RuntimeError(
                    f"Campo protegido foi alterado: {column}"
                )

    # --------------------------------------------------------
    # Sugestões ainda pendentes
    # --------------------------------------------------------

    pending = [
        deepcopy(item)
        for item in queue
        if item["suggestion_id"] not in resolved
    ]

    # --------------------------------------------------------
    # Reavaliação dos metadados
    # --------------------------------------------------------

    diagnostic_view = curated.drop(
        columns=list(blocked),
        errors="ignore",
    )

    mapping_enabled = result.metadata.get(
        "mapping_enabled",
        False,
    )

    diagnostics = run_diagnostics(
        diagnostic_view,
        schema,
        onto=onto,
        mapping_matches=(
            result.mapping_matches
            if mapping_enabled
            else None
        ),
        mapping_conflicts=(
            result.mapping_conflicts
            if mapping_enabled
            else None
        ),
    )

    # --------------------------------------------------------
    # Metadados da revisão
    # --------------------------------------------------------

    metadata = {
        "started_at": started_at,
        "finished_at": _utc_now(),
        "stage": "human_review",
        "records": len(curated),
        "total_suggestions": len(queue),
        "resolved_suggestions": len(resolved),
        "pending_suggestions": len(pending),
        "approved": sum(
            item["decision"] == "APPROVE"
            for item in decision_log
        ),
        "edited": sum(
            item["decision"] == "EDIT"
            for item in decision_log
        ),
        "rejected": sum(
            item["decision"] == "REJECT"
            for item in decision_log
        ),
        "applied_changes": len(human_changes),
    }

    return ReviewResult(
        curated=curated,
        changes=human_changes,
        decisions=decision_log,
        pending=pending,
        diagnostics=diagnostics,
        metadata=metadata,
    )

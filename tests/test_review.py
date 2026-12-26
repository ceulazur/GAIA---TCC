
"""Testes da revisão humana das sugestões de curadoria."""

from copy import deepcopy
from pathlib import Path

import pandas as pd
import pytest

from gaia.schema import load_schema
from gaia.ontology import Ontology
from gaia.pipeline import PipelineResult
from gaia.review import (
    ReviewDecision,
    prepare_review_queue,
    apply_review,
)


ROOT = Path(__file__).resolve().parents[1]


# ============================================================
# Fixtures
# ============================================================

@pytest.fixture
def schema():

    return load_schema(
        ROOT / "config" / "fields.yaml"
    )


@pytest.fixture
def onto():

    ontology = Ontology()

    ontology.add(
        "UBERON:0000981",
        "femur",
    )

    ontology.add(
        "UBERON:0001091",
        "tooth",
    )

    return ontology


@pytest.fixture
def result():

    df = pd.DataFrame([
        {
            "Poseidon_ID": "TEST001",
            "Genetic_Sex": "F",
            "Country": "Korea",
            "Date_BC_AD_Median": "-1500",
            "Latitude": "37.5",
            "Longitude": "127.0",
            "Source_Tissue": "fêmur",
            "Source_Tissue_ID": "",
            "Extra_Metadata": "preservar",
        },
        {
            "Poseidon_ID": "TEST002",
            "Genetic_Sex": "M",
            "Country": "BRA",
            "Date_BC_AD_Median": "-1000",
            "Latitude": "-20.2",
            "Longitude": "-44.1",
            "Source_Tissue": "tooth",
            "Source_Tissue_ID": "UBERON:0001091",
            "Extra_Metadata": "original",
        },
    ])

    suggestions = [
        {
            "record_id": "TEST001",
            "source_row": 1,
            "field": "Country",
            "original": "Korea",
            "proposed": "KOR",
            "agent": "normalizer",
            "justification": "País ambíguo.",
            "status": "REVIEW_REQUIRED",
            "timestamp": "2026-01-01T00:00:00+00:00",
        },
        {
            "record_id": "TEST001",
            "source_row": 1,
            "field": "Source_Tissue_ID",
            "original": "",
            "proposed": "UBERON:0000981",
            "agent": "ontology_mapper",
            "justification": "Associação anatômica.",
            "status": "REVIEW_REQUIRED",
            "timestamp": "2026-01-01T00:00:00+00:00",
        },
    ]

    return PipelineResult(
        original=df.copy(deep=True),
        mapped=df.copy(deep=True),
        curated=df.copy(deep=True),
        suggestions=suggestions,
    )


def get_suggestion_id(result, field_name):

    queue = prepare_review_queue(result)

    return next(
        item["suggestion_id"]
        for item in queue
        if item["field"] == field_name
    )


def make_decision(
    result,
    field_name,
    action="APPROVE",
    value=None,
    justification="Informação verificada na fonte.",
):

    return ReviewDecision(
        suggestion_id=get_suggestion_id(
            result,
            field_name,
        ),
        action=action,
        value=value,
        justification=justification,
    )


# ============================================================
# Preparação da fila
# ============================================================

def test_review_queue(result):

    queue = prepare_review_queue(result)

    assert len(queue) == 2

    assert all(
        "suggestion_id" in item
        for item in queue
    )

    assert (
        queue[0]["suggestion_id"]
        != queue[1]["suggestion_id"]
    )


def test_review_queue_stable_ids(result):

    first = prepare_review_queue(result)

    second = prepare_review_queue(result)

    assert first == second


def test_review_queue_ignores_api_errors(result):

    result.suggestions.append({
        "agent": "system",
        "status": "API_ERROR",
        "error_type": "TimeoutError",
    })

    assert len(
        prepare_review_queue(result)
    ) == 2


def test_review_queue_ignores_duplicates(result):

    result.suggestions.append(
        deepcopy(result.suggestions[0])
    )

    assert len(
        prepare_review_queue(result)
    ) == 2


def test_review_queue_ignores_empty_proposals(result):

    result.suggestions[0]["proposed"] = ""

    assert len(
        prepare_review_queue(result)
    ) == 1


# ============================================================
# Decisões humanas
# ============================================================

def test_approve_suggestion(result, schema, onto):

    decision = make_decision(
        result,
        "Country",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    assert reviewed.curated.iloc[0]["Country"] == "KOR"

    assert len(reviewed.changes) == 1

    assert len(reviewed.decisions) == 1

    assert len(reviewed.pending) == 1

    assert reviewed.metadata["approved"] == 1

    assert reviewed.metadata["applied_changes"] == 1


def test_edit_suggestion(result, schema, onto):

    decision = make_decision(
        result,
        "Country",
        action="EDIT",
        value="PRK",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    assert reviewed.curated.iloc[0]["Country"] == "PRK"

    assert reviewed.decisions[0]["proposed"] == "KOR"

    assert reviewed.decisions[0]["final"] == "PRK"

    assert reviewed.metadata["edited"] == 1


def test_reject_suggestion(result, schema, onto):

    decision = make_decision(
        result,
        "Country",
        action="REJECT",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    assert reviewed.curated.iloc[0]["Country"] == "Korea"

    assert len(reviewed.changes) == 0

    assert len(reviewed.decisions) == 1

    assert reviewed.decisions[0]["applied"] is False

    assert reviewed.metadata["rejected"] == 1

    assert len(reviewed.pending) == 1


def test_pending_suggestion(result, schema, onto):

    decision = make_decision(
        result,
        "Country",
        action="PENDING",
        justification="",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    assert len(reviewed.changes) == 0

    assert len(reviewed.decisions) == 0

    assert len(reviewed.pending) == 2

    pd.testing.assert_frame_equal(
        reviewed.curated,
        result.curated,
    )


def test_review_without_decisions(result, schema, onto):

    reviewed = apply_review(
        result,
        [],
        schema,
        onto,
    )

    assert len(reviewed.pending) == 2

    assert reviewed.metadata["resolved_suggestions"] == 0

    pd.testing.assert_frame_equal(
        reviewed.curated,
        result.curated,
    )


# ============================================================
# Segurança e integridade
# ============================================================

def test_review_preserves_automatic_result(
    result,
    schema,
    onto,
):

    before = result.curated.copy(deep=True)

    suggestions_before = deepcopy(
        result.suggestions
    )

    decisions = [
        make_decision(result, "Country"),
        make_decision(result, "Source_Tissue_ID"),
    ]

    reviewed = apply_review(
        result,
        decisions,
        schema,
        onto,
    )

    pd.testing.assert_frame_equal(
        result.curated,
        before,
    )

    assert result.suggestions == suggestions_before

    assert reviewed.curated.iloc[0]["Country"] == "KOR"

    assert (
        reviewed.curated.iloc[0]["Source_Tissue_ID"]
        == "UBERON:0000981"
    )


def test_review_preserves_unrelated_metadata(
    result,
    schema,
    onto,
):

    reviewed = apply_review(
        result,
        [make_decision(result, "Country")],
        schema,
        onto,
    )

    assert len(reviewed.curated) == len(result.curated)

    assert list(reviewed.curated.columns) == list(
        result.curated.columns
    )

    for column in result.curated.columns:

        if column == "Country":
            continue

        pd.testing.assert_series_equal(
            reviewed.curated[column],
            result.curated[column],
        )

    pd.testing.assert_series_equal(
        reviewed.curated.iloc[1],
        result.curated.iloc[1],
    )


def test_review_rejects_invalid_country(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Country",
        action="EDIT",
        value="INVALID_COUNTRY",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_requires_justification(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Country",
        justification="",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_rejects_unknown_suggestion(
    result,
    schema,
    onto,
):

    decision = ReviewDecision(
        suggestion_id="nonexistent",
        action="APPROVE",
        justification="Teste.",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_rejects_duplicate_decisions(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Country",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision, decision],
            schema,
            onto,
        )


def test_review_rejects_stale_suggestion(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Country",
    )

    result.curated.loc[0, "Country"] = "BRA"

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_rejects_record_mismatch(
    result,
    schema,
    onto,
):

    result.suggestions[0]["record_id"] = "WRONG_ID"

    decision = make_decision(
        result,
        "Country",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_rejects_invalid_source_row(
    result,
    schema,
    onto,
):

    result.suggestions[0]["source_row"] = 99

    decision = make_decision(
        result,
        "Country",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_rejects_blocked_field(
    result,
    schema,
    onto,
):

    result.blocked_fields = ["Country"]

    decision = make_decision(
        result,
        "Country",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_rejects_identifier_modification(
    result,
    schema,
    onto,
):

    result.suggestions[0].update({
        "field": "Poseidon_ID",
        "original": "TEST001",
        "proposed": "NEW_ID",
    })

    decision = make_decision(
        result,
        "Poseidon_ID",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


# ============================================================
# Segurança ontológica
# ============================================================

def test_review_approves_valid_ontology_id(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Source_Tissue_ID",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    assert (
        reviewed.curated.iloc[0]["Source_Tissue_ID"]
        == "UBERON:0000981"
    )

    assert (
        reviewed.curated.iloc[0]["Source_Tissue"]
        == "fêmur"
    )


def test_review_rejects_nonexistent_ontology_id(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Source_Tissue_ID",
        action="EDIT",
        value="UBERON:999999999",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


def test_review_requires_ontology(
    result,
    schema,
):

    decision = make_decision(
        result,
        "Source_Tissue_ID",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto=None,
        )


def test_review_preserves_raw_anatomical_description(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Source_Tissue_ID",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    pd.testing.assert_series_equal(
        reviewed.curated["Source_Tissue"],
        result.curated["Source_Tissue"],
    )


def test_review_rejects_blocked_anatomical_source(
    result,
    schema,
    onto,
):

    result.blocked_fields = ["Source_Tissue"]

    decision = make_decision(
        result,
        "Source_Tissue_ID",
    )

    with pytest.raises(ValueError):

        apply_review(
            result,
            [decision],
            schema,
            onto,
        )


# ============================================================
# Proveniência e reavaliação
# ============================================================

def test_review_records_human_provenance(
    result,
    schema,
    onto,
):

    justification = (
        "Localização confirmada na publicação original."
    )

    decision = make_decision(
        result,
        "Country",
        justification=justification,
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    change = reviewed.changes[0]

    assert change.record_id == "TEST001"

    assert change.source_row == 1

    assert change.field == "Country"

    assert change.original == "Korea"

    assert change.final == "KOR"

    assert change.agent == "human_reviewer"

    assert change.origin == "human"

    assert change.rule_id == "HUMAN_APPROVE"

    assert change.justification == justification

    assert change.timestamp


def test_review_recalculates_diagnostics(
    result,
    schema,
    onto,
):

    decision = make_decision(
        result,
        "Country",
    )

    reviewed = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    assert isinstance(reviewed.diagnostics, dict)

    assert "summary" in reviewed.diagnostics

    assert "diagnostics" in reviewed.diagnostics

    country_problems = [
        item
        for item in reviewed.diagnostics["diagnostics"]
        if item["code"] == "D04"
        and item["field"] == "Country"
        and item["record_id"] == "TEST001"
    ]

    assert not country_problems


def test_review_multiple_decisions(
    result,
    schema,
    onto,
):

    decisions = [
        make_decision(result, "Country"),
        make_decision(result, "Source_Tissue_ID"),
    ]

    reviewed = apply_review(
        result,
        decisions,
        schema,
        onto,
    )

    assert len(reviewed.changes) == 2

    assert len(reviewed.decisions) == 2

    assert len(reviewed.pending) == 0

    assert reviewed.metadata["total_suggestions"] == 2

    assert reviewed.metadata["resolved_suggestions"] == 2

    assert reviewed.metadata["pending_suggestions"] == 0

    assert reviewed.metadata["applied_changes"] == 2

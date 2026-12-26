
"""Testes da exportação dos resultados da revisão humana."""

import json

import pandas as pd
import pytest

from gaia.schema import Field, Schema
from gaia.ontology import Ontology
from gaia.agents import Change
from gaia.pipeline import PipelineResult

from gaia.review import (
    ReviewDecision,
    prepare_review_queue,
    apply_review,
)

from gaia.report import (
    write_curation_result,
    write_review_result,
)


# ============================================================
# Fixtures
# ============================================================

@pytest.fixture
def scenario():

    schema = Schema(
        id_column="Poseidon_ID",
        fields=[
            Field(
                name="Country",
                kind="country",
            ),
            Field(
                name="Source_Tissue",
                kind="ontology",
                ontology="uberon",
            ),
        ],
    )

    onto = Ontology()

    onto.add(
        "UBERON:0000981",
        "femur",
    )

    mapped = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Country": ["Brasil"],
        "Source_Tissue": ["fêmur"],
    })

    automatic = mapped.copy(deep=True)

    automatic.loc[0, "Country"] = "BRA"

    automatic["Source_Tissue_ID"] = [""]

    changes = [
        Change(
            record_id="S001",
            field="Country",
            original="Brasil",
            final="BRA",
            agent="normalizer",
            origin="rule",
            source_row=1,
        )
    ]

    suggestions = [
        {
            "record_id": "S001",
            "source_row": 1,
            "field": "Source_Tissue_ID",
            "original": "",
            "proposed": "UBERON:0000981",
            "agent": "ontology_mapper",
            "status": "REVIEW_REQUIRED",
            "justification": "Associação proposta.",
            "timestamp": "2026-01-01T00:00:00+00:00",
        }
    ]

    result = PipelineResult(
        original=mapped.copy(deep=True),
        mapped=mapped.copy(deep=True),
        curated=automatic,
        changes=changes,
        suggestions=suggestions,
    )

    return result, schema, onto


def make_review(
    scenario,
    action="APPROVE",
):

    result, schema, onto = scenario

    suggestion = prepare_review_queue(result)[0]

    decision = ReviewDecision(
        suggestion_id=suggestion["suggestion_id"],
        action=action,
        justification="Decisão humana fundamentada.",
    )

    return apply_review(
        result,
        [decision],
        schema,
        onto,
    )


def read_json(path):

    return json.loads(
        path.read_text(encoding="utf-8")
    )


# ============================================================
# Exportação
# ============================================================

def test_review_report_creates_expected_files(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    expected = {
        "output.tsv",
        "output.json",
        "changes.jsonl",
        "run_meta.json",
        "schema_mapping.json",
        "diagnostics.json",
        "suggestions.json",
        "fair_report.json",
        "review_decisions.json",
        "review_fair.json",
        "report.md",
    }

    assert expected.issubset({
        path.name
        for path in out.iterdir()
    })


def test_review_report_exports_reviewed_metadata(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    records = read_json(
        out / "output.json"
    )

    assert records[0]["Country"] == "BRA"

    assert (
        records[0]["Source_Tissue_ID"]
        == "UBERON:0000981"
    )

    assert records[0]["Source_Tissue"] == "fêmur"


def test_review_report_separates_human_changes(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    changes = [
        json.loads(line)
        for line in (
            out / "changes.jsonl"
        ).read_text(
            encoding="utf-8"
        ).splitlines()
        if line.strip()
    ]

    assert len(changes) == 1

    assert changes[0]["origin"] == "human"

    assert changes[0]["field"] == "Source_Tissue_ID"

    assert changes[0]["agent"] == "human_reviewer"


def test_review_report_exports_rejection(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(
        scenario,
        action="REJECT",
    )

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    decisions = read_json(
        out / "review_decisions.json"
    )

    assert len(decisions) == 1

    assert decisions[0]["decision"] == "REJECT"

    assert decisions[0]["applied"] is False

    assert (
        out / "changes.jsonl"
    ).read_text(
        encoding="utf-8"
    ).strip() == ""

    records = read_json(
        out / "output.json"
    )

    assert records[0]["Source_Tissue_ID"] == ""


def test_review_report_exports_pending_suggestions(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = apply_review(
        result,
        [],
        schema,
        onto,
    )

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    pending = read_json(
        out / "suggestions.json"
    )

    decisions = read_json(
        out / "review_decisions.json"
    )

    assert len(pending) == 1

    assert decisions == []


# ============================================================
# Avaliação FAIR
# ============================================================

def test_review_report_exports_three_fair_stages(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    evaluation = read_json(
        out / "review_fair.json"
    )

    assert set(evaluation["stages"]) == {
        "T0",
        "T1",
        "T2",
    }

    assert evaluation["provenance"][
        "automatic"
    ]["score"] == 1.0

    assert evaluation["provenance"][
        "human_review"
    ]["score"] == 1.0


def test_review_report_fair_comparison_is_human_stage(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    report = read_json(
        out / "fair_report.json"
    )

    evaluation = read_json(
        out / "review_fair.json"
    )

    assert report["before"] == evaluation[
        "stages"
    ]["T1"]["checks"]

    assert report["after"] == evaluation[
        "stages"
    ]["T2"]["checks"]


# ============================================================
# Preservação dos resultados automáticos
# ============================================================

def test_review_report_preserves_automatic_files(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    automatic_dir = write_curation_result(
        tmp_path / "automatic",
        result,
        schema,
        onto=onto,
    )

    before = {
        path.name: path.read_bytes()
        for path in automatic_dir.iterdir()
        if path.is_file()
    }

    review = make_review(scenario)

    write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
        automatic_dir=automatic_dir,
    )

    after = {
        path.name: path.read_bytes()
        for path in automatic_dir.iterdir()
        if path.is_file()
    }

    assert before == after


def test_review_report_rejects_automatic_directory(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    automatic_dir = tmp_path / "automatic"

    with pytest.raises(
        ValueError,
        match="sobrescrever",
    ):

        write_review_result(
            automatic_dir,
            result,
            review,
            schema,
            onto=onto,
            automatic_dir=automatic_dir,
        )


def test_review_report_rejects_nonempty_directory(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = tmp_path / "review"

    out.mkdir()

    existing = out / "existing.txt"

    existing.write_text(
        "preservar",
        encoding="utf-8",
    )

    with pytest.raises(
        ValueError,
        match="não está vazio",
    ):

        write_review_result(
            out,
            result,
            review,
            schema,
            onto=onto,
        )

    assert existing.read_text(
        encoding="utf-8"
    ) == "preservar"


# ============================================================
# Relatório textual e metadados
# ============================================================

def test_review_report_contains_human_section(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
    )

    report = (
        out / "report.md"
    ).read_text(
        encoding="utf-8"
    )

    assert "Human-in-the-Loop" in report

    assert "APPROVE" in report

    assert "T0 → T1" in report

    assert "T1 → T2" in report

    assert "Proveniência por etapa" in report

    assert "Decisão humana fundamentada." in report


def test_review_report_metadata_links_automatic_run(
    tmp_path,
    scenario,
):

    result, schema, onto = scenario

    review = make_review(scenario)

    automatic_dir = tmp_path / "automatic"

    out = write_review_result(
        tmp_path / "review",
        result,
        review,
        schema,
        onto=onto,
        automatic_dir=automatic_dir,
    )

    meta = read_json(
        out / "run_meta.json"
    )

    assert meta["condition"] == "human_review"

    assert meta["stage"] == "T2"

    assert meta["reference_stage"] == "T1"

    assert meta["automatic_run_directory"] == str(
        automatic_dir.resolve()
    )

    assert meta["applied_changes"] == 1

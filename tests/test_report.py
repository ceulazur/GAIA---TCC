import json

import pandas as pd

from gaia.agents import Change
from gaia.schema import Field, Schema
from gaia.pipeline import (
    run_pipeline_detailed,
    CONDITIONS,
)
from gaia.report import (
    write_run,
    write_curation_result,
)
from gaia.ingestion import read_table


def make_schema():

    return Schema(
        id_column="Poseidon_ID",
        fields=[
            Field(
                name="Country",
                kind="country",
            )
        ],
    )


def make_data():

    return pd.DataFrame({
        "Poseidon_ID": ["S001", "S002"],
        "Country": ["Brasil", "PER"],
        "Notes": ["Original", "Preservado"],
    })


def make_result():

    return run_pipeline_detailed(
        make_data(),
        make_schema(),
        cfg=CONDITIONS["B2"],
    )


def read_json(path):

    return json.loads(
        path.read_text(encoding="utf-8")
    )


# ============================================================
# Exportação básica
# ============================================================

def test_legacy_write_run(tmp_path):

    df = make_data()

    write_run(
        tmp_path,
        df,
        [],
        {"condition": "B0"},
    )

    assert (tmp_path / "output.tsv").exists()
    assert (tmp_path / "output.json").exists()
    assert (tmp_path / "changes.jsonl").exists()
    assert (tmp_path / "run_meta.json").exists()
    assert (tmp_path / "report.md").exists()


def test_export_preserves_data(tmp_path):

    df = make_data()

    write_run(
        tmp_path,
        df,
        [],
        {},
    )

    restored = read_table(
        tmp_path / "output.tsv"
    )

    assert restored.equals(df)


def test_export_changes(tmp_path):

    changes = [
        Change(
            record_id="S001",
            field="Country",
            original="Brasil",
            final="BRA",
            agent="normalizador",
            origin="rule",
            source_row=1,
        )
    ]

    write_run(
        tmp_path,
        make_data(),
        changes,
        {},
    )

    content = (
        tmp_path / "changes.jsonl"
    ).read_text(encoding="utf-8")

    entry = json.loads(
        content.splitlines()[0]
    )

    assert entry["original"] == "Brasil"
    assert entry["final"] == "BRA"
    assert entry["source_row"] == 1
    assert entry["timestamp"]


# ============================================================
# Exportação integrada
# ============================================================

def test_complete_curation_export(tmp_path):

    result = make_result()

    write_curation_result(
        tmp_path,
        result,
        make_schema(),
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
        "report.md",
    }

    generated = {
        path.name
        for path in tmp_path.iterdir()
    }

    assert expected <= generated


def test_export_without_gold(tmp_path):

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
    )

    assert not (
        tmp_path / "metrics.json"
    ).exists()

    assert (
        tmp_path / "fair_report.json"
    ).exists()


def test_export_diagnostics(tmp_path):

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
    )

    report = read_json(
        tmp_path / "diagnostics.json"
    )

    assert "before" in report
    assert "after" in report

    assert (
        report["before"]["summary"]
        ["total_diagnostics"]
        >
        report["after"]["summary"]
        ["total_diagnostics"]
    )


def test_export_fair_comparison(tmp_path):

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
    )

    report = read_json(
        tmp_path / "fair_report.json"
    )

    assert "before" in report
    assert "after" in report

    comparison = report["comparison"]

    assert comparison["delta"] > 0

    assert "I1" in comparison[
        "common_indicators"
    ]


def test_export_provenance_indicator(tmp_path):

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
    )

    report = read_json(
        tmp_path / "fair_report.json"
    )

    provenance = next(
        check
        for check in report["after"]
        if check["id"] == "R2"
    )

    assert provenance["score"] == 1.0


def test_export_optional_metrics(tmp_path):

    metrics = {
        "ALL": {
            "accuracy": 0.95,
        }
    }

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
        metrics=metrics,
    )

    saved = read_json(
        tmp_path / "metrics.json"
    )

    assert saved == metrics


def test_export_execution_metadata(tmp_path):

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
        meta={"input": "example.tsv"},
    )

    meta = read_json(
        tmp_path / "run_meta.json"
    )

    assert meta["input"] == "example.tsv"
    assert meta["records"] == 2
    assert meta["applied_changes"] == 1
    assert "timestamp_utc" in meta
    assert "git_commit" in meta


def test_report_contains_disclaimer(tmp_path):

    write_curation_result(
        tmp_path,
        make_result(),
        make_schema(),
    )

    report = (
        tmp_path / "report.md"
    ).read_text(encoding="utf-8")

    assert "certificação FAIR" in report
    assert "Alterações aplicadas" in report
    assert "Diagnóstico dos metadados" in report
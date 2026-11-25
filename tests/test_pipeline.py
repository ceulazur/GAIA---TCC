"""Testes de integração do pipeline completo do GAIA."""

import pandas as pd
import pytest

from gaia.schema import Field, Schema

from gaia.ontology import Ontology

from gaia.pipeline import (
    CONDITIONS,
    PipelineConfig,
    PipelineResult,
    prepare_mapping,
    run_pipeline,
    run_pipeline_detailed,
)


@pytest.fixture
def schema():

    return Schema(
        id_column="Poseidon_ID",
        fields=[
            Field(
                name="Genetic_Sex",
                kind="enum",
                values=("M", "F", "U"),
            ),
            Field(
                name="Country",
                kind="country",
            ),
            Field(
                name="Latitude",
                kind="coord",
                min=-90,
                max=90,
            ),
            Field(
                name="Longitude",
                kind="coord",
                min=-180,
                max=180,
            ),
            Field(
                name="Date_BC_AD_Median",
                kind="year",
            ),
            Field(
                name="Source_Tissue",
                kind="ontology",
                ontology="uberon",
            ),
        ],
    )


@pytest.fixture
def ontology():

    onto = Ontology()

    onto.add(
        "UBERON:9900001",
        "femur",
    )

    return onto


@pytest.fixture
def vocabulary():

    return {
        "Poseidon_ID": {
            "description": "Identificador genético",
            "aliases": ["record_id"],
        },
        "Genetic_Sex": {
            "description": "Sexo genético",
            "aliases": ["sexo_genetico"],
        },
        "Country": {
            "description": "País",
            "aliases": ["pais"],
        },
        "Source_Tissue": {
            "description": "Material anatômico",
            "aliases": ["tissue"],
        },
    }


@pytest.fixture
def metadata():

    return pd.DataFrame({
        "record_id": ["S001", "S002"],
        "sexo_genetico": ["female", "M"],
        "pais": ["Brasil", "PER"],
        "tissue": ["femur", ".."],
        "notes": ["Original note", "Other note"],
    })


def test_complete_pipeline(
    metadata,
    schema,
    ontology,
    vocabulary,
):

    result = run_pipeline_detailed(
        metadata,
        schema,
        onto=ontology,
        vocabulary=vocabulary,
    )

    assert isinstance(
        result,
        PipelineResult,
    )

    assert len(result.curated) == 2

    assert result.curated.loc[
        0, "Genetic_Sex"
    ] == "F"

    assert result.curated.loc[
        0, "Country"
    ] == "BRA"

    assert result.curated.loc[
        0, "Source_Tissue_ID"
    ] == "UBERON:9900001"


def test_pipeline_preserves_original(
    metadata,
    schema,
    ontology,
    vocabulary,
):

    original = metadata.copy(deep=True)

    result = run_pipeline_detailed(
        metadata,
        schema,
        onto=ontology,
        vocabulary=vocabulary,
    )

    pd.testing.assert_frame_equal(
        metadata,
        original,
    )

    pd.testing.assert_frame_equal(
        result.original,
        original,
    )

    pd.testing.assert_frame_equal(
        result.mapped[original.columns],
        original,
    )


def test_pipeline_preserves_unmapped_columns(
    metadata,
    schema,
    vocabulary,
):

    result = run_pipeline_detailed(
        metadata,
        schema,
        vocabulary=vocabulary,
    )

    assert result.curated[
        "notes"
    ].tolist() == metadata["notes"].tolist()


def test_pipeline_preserves_source_alias(
    metadata,
    schema,
    vocabulary,
):

    result = run_pipeline_detailed(
        metadata,
        schema,
        vocabulary=vocabulary,
    )

    assert result.curated.loc[
        0, "sexo_genetico"
    ] == "female"

    assert result.curated.loc[
        0, "Genetic_Sex"
    ] == "F"


def test_pipeline_diagnostics_before_and_after(
    metadata,
    schema,
    vocabulary,
):

    result = run_pipeline_detailed(
        metadata,
        schema,
        vocabulary=vocabulary,
    )

    before = result.diagnostics_before[
        "summary"
    ]["by_code"].get("D04", 0)

    after = result.diagnostics_after[
        "summary"
    ]["by_code"].get("D04", 0)

    assert before > 0

    assert after < before


def test_pipeline_blocks_mapping_conflict(
    schema,
    vocabulary,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Country": ["Brasil"],
        "pais": ["PER"],
    })

    result = run_pipeline_detailed(
        df,
        schema,
        vocabulary=vocabulary,
    )

    assert "Country" in result.blocked_fields

    assert result.curated.loc[
        0, "Country"
    ] == "Brasil"


def test_pipeline_respects_human_rejection(
    schema,
    vocabulary,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Country": ["Brasil"],
    })

    result = run_pipeline_detailed(
        df,
        schema,
        vocabulary=vocabulary,
        mapping_decisions={
            "Country": None,
        },
    )

    assert "Country" in result.blocked_fields

    assert result.curated.loc[
        0, "Country"
    ] == "Brasil"


def test_pipeline_preserves_missing_markers(
    schema,
    ontology,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["U"],
        "Country": [".."],
        "Source_Tissue": ["n/a"],
    })

    result = run_pipeline_detailed(
        df,
        schema,
        onto=ontology,
    )

    assert result.curated.loc[
        0, "Genetic_Sex"
    ] == "U"

    assert result.curated.loc[
        0, "Country"
    ] == ".."

    assert result.curated.loc[
        0, "Source_Tissue"
    ] == "n/a"


def test_pipeline_preserves_duplicate_records(
    schema,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001", "S001"],
        "Genetic_Sex": ["female", "M"],
    })

    result = run_pipeline_detailed(
        df,
        schema,
    )

    assert len(result.curated) == 2

    assert result.curated[
        "Genetic_Sex"
    ].tolist() == ["F", "M"]


def test_pipeline_without_gold(
    schema,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["female"],
    })

    result = run_pipeline_detailed(
        df,
        schema,
    )

    assert result.curated.loc[
        0, "Genetic_Sex"
    ] == "F"


def test_legacy_pipeline_interface(
    schema,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["female"],
    })

    curated, changes = run_pipeline(
        df,
        schema,
        None,
        None,
        CONDITIONS["B0"],
    )

    assert isinstance(
        curated,
        pd.DataFrame,
    )

    assert isinstance(
        changes,
        list,
    )

    assert curated.loc[
        0, "Genetic_Sex"
    ] == "F"


def test_pipeline_rejects_empty_input(
    schema,
):

    with pytest.raises(ValueError):

        run_pipeline_detailed(
            pd.DataFrame(),
            schema,
        )


def test_pipeline_rejects_invalid_mode(
    schema,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
    })

    with pytest.raises(ValueError):

        run_pipeline_detailed(
            df,
            schema,
            cfg=PipelineConfig(
                mode="invalid",
            ),
        )


def test_b1_requires_llm(
    schema,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
    })

    with pytest.raises(ValueError):

        run_pipeline_detailed(
            df,
            schema,
            cfg=CONDITIONS["B1"],
        )


def test_pipeline_execution_metadata(
    schema,
):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["female"],
    })

    result = run_pipeline_detailed(
        df,
        schema,
    )

    assert result.metadata["records"] == 1

    assert result.metadata["applied_changes"] == 1

    assert "started_at" in result.metadata

    assert "finished_at" in result.metadata

    assert result.metadata["elapsed_seconds"] >= 0

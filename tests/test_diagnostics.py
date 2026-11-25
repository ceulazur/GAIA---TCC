"""Testes do diagnóstico integrado de metadados."""

import pandas as pd
import pytest

from gaia.schema import Field, Schema
from gaia.ontology import Ontology

from gaia.diagnostics import (
    diagnose_structure,
    diagnose_identifiers,
    diagnose_missing_values,
    diagnose_formats,
    diagnose_coordinates,
    diagnose_chronology,
    diagnose_ontology,
    diagnose_mapping,
    profile_completeness,
    summarize_diagnostics,
    run_diagnostics,
)


# ============================================================
# Fixtures
# ============================================================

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
    """Ontologia fictícia utilizada exclusivamente nos testes."""

    onto = Ontology()

    onto.add(
        "UBERON:9900001",
        "femur",
        ["thigh bone", "shared term"],
    )

    onto.add(
        "UBERON:9900002",
        "tibia",
        ["shared term"],
    )

    return onto


@pytest.fixture
def valid_data():
    return pd.DataFrame({
        "Poseidon_ID": ["S001", "S002"],
        "Genetic_Sex": ["M", "F"],
        "Country": ["BRA", "PER"],
        "Latitude": ["-23.55", "-12.04"],
        "Longitude": ["-46.63", "-77.03"],
        "Date_BC_AD_Median": ["-2500", "-3700"],
        "Source_Tissue": ["femur", "tibia"],
    })


# ============================================================
# Estrutura
# ============================================================

def test_missing_column(schema, valid_data):

    df = valid_data.drop(columns=["Country"])

    diagnostics = diagnose_structure(df, schema)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D01"
    assert diagnostics[0].field == "Country"


def test_complete_structure(schema, valid_data):

    diagnostics = diagnose_structure(valid_data, schema)

    assert diagnostics == []


# ============================================================
# Identificadores
# ============================================================

def test_missing_identifier():

    df = pd.DataFrame({
        "Poseidon_ID": ["S001", "", ".."],
    })

    diagnostics = diagnose_identifiers(
        df,
        "Poseidon_ID",
    )

    assert len(diagnostics) == 2
    assert all(d.code == "D02" for d in diagnostics)

    assert diagnostics[0].source_row == 2
    assert diagnostics[1].source_row == 3


def test_repeated_identifier():

    df = pd.DataFrame({
        "Poseidon_ID": ["S001", "S001", "S002"],
    })

    diagnostics = diagnose_identifiers(
        df,
        "Poseidon_ID",
    )

    assert len(diagnostics) == 2
    assert all(d.code == "D03" for d in diagnostics)
    assert all(d.record_id == "S001" for d in diagnostics)


# ============================================================
# Disponibilidade
# ============================================================

def test_unknown_genetic_sex(schema):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["U"],
    })

    diagnostics = diagnose_missing_values(df, schema)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D09"
    assert diagnostics[0].severity == "INFO"
    assert diagnostics[0].original_value == "U"


def test_completeness_profile():

    df = pd.DataFrame({
        "Country": ["BRA", "", "unknown", "n/a"],
    })

    profile = profile_completeness(
        df,
        ["Country"],
    )[0]

    assert profile["total"] == 4
    assert profile["present"] == 1
    assert profile["missing"] == 1
    assert profile["unknown"] == 1
    assert profile["unavailable"] == 1
    assert profile["availability_pct"] == 25.0


# ============================================================
# Formatos
# ============================================================

def test_correctable_format(schema):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["female"],
    })

    diagnostics = diagnose_formats(df, schema)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D04"
    assert diagnostics[0].capability == "AUTO_CORRECTABLE"
    assert diagnostics[0].suggested_value == "F"


def test_invalid_coordinate_requires_review(schema):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Latitude": ["150"],
    })

    diagnostics = diagnose_formats(df, schema)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D04"
    assert diagnostics[0].status == "REVIEW_REQUIRED"
    assert diagnostics[0].suggested_value is None


def test_bp_date_is_not_automatically_converted(schema):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Date_BC_AD_Median": ["3500 BP"],
    })

    diagnostics = diagnose_formats(df, schema)

    assert len(diagnostics) == 1
    assert diagnostics[0].status == "REVIEW_REQUIRED"
    assert diagnostics[0].suggested_value is None


# ============================================================
# Geografia
# ============================================================

def test_possible_coordinate_swap():

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Latitude": ["120"],
        "Longitude": ["30"],
    })

    diagnostics = diagnose_coordinates(df)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D05"
    assert diagnostics[0].capability == "DETECT_ONLY"

    assert df.loc[0, "Latitude"] == "120"
    assert df.loc[0, "Longitude"] == "30"


# ============================================================
# Cronologia
# ============================================================

def test_inconsistent_chronology():

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Date_BC_AD_Start": ["-3000"],
        "Date_BC_AD_Median": ["-1000"],
        "Date_BC_AD_Stop": ["-2000"],
    })

    diagnostics = diagnose_chronology(df)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D06"
    assert diagnostics[0].status == "REVIEW_REQUIRED"


def test_consistent_chronology():

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Date_BC_AD_Start": ["-3000"],
        "Date_BC_AD_Median": ["-2500"],
        "Date_BC_AD_Stop": ["-2000"],
    })

    assert diagnose_chronology(df) == []


# ============================================================
# Ontologia
# ============================================================

def test_exact_ontology_match(schema, ontology):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Source_Tissue": ["femur"],
    })

    diagnostics = diagnose_ontology(
        df,
        schema,
        ontology,
    )

    assert diagnostics == []


def test_unrecognized_ontology_term(schema, ontology):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Source_Tissue": ["unrecognized material"],
    })

    diagnostics = diagnose_ontology(
        df,
        schema,
        ontology,
    )

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D07"
    assert diagnostics[0].capability == "SUGGEST_ONLY"


def test_ambiguous_ontology_term(schema, ontology):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Source_Tissue": ["shared term"],
    })

    diagnostics = diagnose_ontology(
        df,
        schema,
        ontology,
    )

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D08"
    assert diagnostics[0].suggested_value is None


# ============================================================
# Mapeamento semântico
# ============================================================

def test_mapping_conflict():

    matches = [{
        "source": "sample_country",
        "target": "Country",
        "status": "CONFLICT",
    }]

    diagnostics = diagnose_mapping(matches)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D10"
    assert diagnostics[0].status == "REVIEW_REQUIRED"


def test_unmapped_column_is_informative():

    matches = [{
        "source": "notes",
        "target": None,
        "status": "UNMAPPED",
    }]

    diagnostics = diagnose_mapping(matches)

    assert len(diagnostics) == 1
    assert diagnostics[0].code == "D13"
    assert diagnostics[0].severity == "INFO"


# ============================================================
# Integração
# ============================================================

def test_diagnostics_preserve_original_data(
    schema,
    ontology,
    valid_data,
):

    df = valid_data.copy(deep=True)

    df.loc[0, "Genetic_Sex"] = "female"
    df.loc[1, "Source_Tissue"] = "shared term"

    original = df.copy(deep=True)

    result = run_diagnostics(
        df,
        schema,
        onto=ontology,
    )

    pd.testing.assert_frame_equal(df, original)

    assert result["summary"]["by_code"]["D04"] == 1
    assert result["summary"]["by_code"]["D08"] == 1


def test_valid_data_has_no_diagnostics(
    schema,
    ontology,
    valid_data,
):

    result = run_diagnostics(
        valid_data,
        schema,
        onto=ontology,
    )

    assert result["summary"]["total_diagnostics"] == 0


def test_ontology_check_skipped(schema, valid_data):

    result = run_diagnostics(
        valid_data,
        schema,
        onto=None,
    )

    assert result["checks"]["ontology"] == "SKIPPED"


def test_summary_counts_unique_affected_records(schema):

    df = pd.DataFrame({
        "Poseidon_ID": ["S001"],
        "Genetic_Sex": ["female"],
        "Latitude": ["150"],
    })

    diagnostics = diagnose_formats(df, schema)

    summary = summarize_diagnostics(diagnostics)

    assert summary["total_diagnostics"] == 2
    assert summary["affected_records"] == 1
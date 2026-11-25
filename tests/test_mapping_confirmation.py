"""Testes de confirmação humana do mapeamento semântico."""

import pandas as pd
import pytest

from gaia.mapping import (
    profile_columns,
    match_columns,
    confirm_mapping,
    apply_mapping,
    get_blocked_fields,
    validate_mapping,
)


@pytest.fixture
def vocabulary():

    return {
        "Country": {
            "description": "País",
            "aliases": ["Country", "pais"],
        },
        "Source_Tissue": {
            "description": "Material anatômico",
            "aliases": ["Source_Tissue", "tissue"],
        },
        "Date_C14_Uncal_BP": {
            "description": "Idade radiocarbônica não calibrada",
            "aliases": ["Date_C14_Uncal_BP"],
        },
    }


class MockLLM:

    def __init__(self, response):
        self.response = response
        self.prompt = ""

    def complete_json(self, prompt, system=""):

        self.prompt = prompt

        return self.response


def test_profile_includes_description():

    df = pd.DataFrame({
        "age": ["2500", "3700"],
    })

    profiles = profile_columns(
        df,
        descriptions={
            "age": "Idade radiocarbônica em BP",
        },
    )

    assert profiles[0]["description"] == (
        "Idade radiocarbônica em BP"
    )


def test_description_is_sent_to_llm(vocabulary):

    df = pd.DataFrame({
        "age": ["2500"],
    })

    llm = MockLLM({
        "results": [{
            "source": "age",
            "target": "Date_C14_Uncal_BP",
            "reason": "Radiocarbon age",
        }],
    })

    matches = match_columns(
        df,
        vocabulary,
        llm=llm,
        descriptions={
            "age": "Uncalibrated radiocarbon age in BP",
        },
    )

    assert "Uncalibrated radiocarbon age in BP" in llm.prompt

    assert matches[0]["target"] == "Date_C14_Uncal_BP"
    assert matches[0]["status"] == "REVIEW_REQUIRED"


def test_llm_proposal_is_not_applied(vocabulary):

    df = pd.DataFrame({
        "material": ["femur"],
    })

    llm = MockLLM({
        "results": [{
            "source": "material",
            "target": "Source_Tissue",
        }],
    })

    matches = match_columns(df, vocabulary, llm=llm)

    output = apply_mapping(df, matches)

    assert "Source_Tissue" not in output.columns

    assert "Source_Tissue" in get_blocked_fields(matches)


def test_human_confirmation(vocabulary):

    df = pd.DataFrame({
        "material": ["femur"],
    })

    matches = match_columns(df, vocabulary)

    confirmed = confirm_mapping(
        matches,
        {"material": "Source_Tissue"},
        vocabulary,
    )

    output = apply_mapping(df, confirmed)

    assert confirmed[0]["method"] == "HUMAN"
    assert confirmed[0]["status"] == "MATCHED"

    assert output["Source_Tissue"].tolist() == ["femur"]

    assert "Source_Tissue" not in df.columns


def test_human_rejection(vocabulary):

    df = pd.DataFrame({
        "pais": ["BRA"],
    })

    matches = match_columns(df, vocabulary)

    confirmed = confirm_mapping(
        matches,
        {"pais": None},
        vocabulary,
    )

    output = apply_mapping(df, confirmed)

    assert confirmed[0]["status"] == "REJECTED"
    assert confirmed[0]["initial_target"] == "Country"

    assert "Country" not in output.columns


def test_invalid_human_target(vocabulary):

    df = pd.DataFrame({
        "material": ["femur"],
    })

    matches = match_columns(df, vocabulary)

    with pytest.raises(ValueError):

        confirm_mapping(
            matches,
            {"material": "Invented_Concept"},
            vocabulary,
        )


def test_multiple_confirmations_create_conflict(vocabulary):

    df = pd.DataFrame({
        "field_a": ["BRA"],
        "field_b": ["PER"],
    })

    matches = match_columns(df, vocabulary)

    confirmed = confirm_mapping(
        matches,
        {
            "field_a": "Country",
            "field_b": "Country",
        },
        vocabulary,
    )

    assert all(
        match["status"] == "CONFLICT"
        for match in confirmed
    )

    assert "Country" in get_blocked_fields(confirmed)

    output = apply_mapping(df, confirmed)

    assert "Country" not in output.columns


def test_human_can_resolve_conflict(vocabulary):

    df = pd.DataFrame({
        "field_a": ["BRA"],
        "field_b": ["PER"],
    })

    matches = match_columns(df, vocabulary)

    confirmed = confirm_mapping(
        matches,
        {
            "field_a": "Country",
            "field_b": "Country",
        },
        vocabulary,
    )

    resolved = confirm_mapping(
        confirmed,
        {"field_b": None},
        vocabulary,
    )

    output = apply_mapping(df, resolved)

    assert output["Country"].tolist() == ["BRA"]

    assert "Country" not in get_blocked_fields(resolved)


def test_existing_column_is_not_overwritten(vocabulary):

    df = pd.DataFrame({
        "Country": ["BRA"],
        "other_country": ["PER"],
    })

    matches = match_columns(df, vocabulary)

    confirmed = confirm_mapping(
        matches,
        {
            "Country": None,
            "other_country": "Country",
        },
        vocabulary,
    )

    validation = validate_mapping(df, confirmed)

    output = apply_mapping(df, confirmed)

    assert "Country" in validation["blocked_fields"]

    assert len(validation["collisions"]) == 1

    assert output["Country"].tolist() == ["BRA"]


def test_duplicate_llm_proposals_are_discarded(vocabulary):

    df = pd.DataFrame({
        "material": ["femur"],
    })

    llm = MockLLM({
        "results": [
            {
                "source": "material",
                "target": "Source_Tissue",
            },
            {
                "source": "material",
                "target": "Country",
            },
        ],
    })

    matches = match_columns(df, vocabulary, llm=llm)

    assert len(matches) == 1

    assert matches[0]["status"] == "UNMAPPED"

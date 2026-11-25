from gaia.mapping import normalize_name


from gaia.mapping import compare_values

from gaia.mapping import resolve_mapping_conflicts


def test_resolve_equivalent_columns():

    matches = [
        {
            "source": "Latitude",
            "target": "Latitude",
            "method": "ALIAS",
            "status": "CONFLICT"
        },
        {
            "source": "AADR_Lat",
            "target": "Latitude",
            "method": "ALIAS",
            "status": "CONFLICT"
        }
    ]

    diagnostics = [
        {
            "target": "Latitude",
            "source_a": "Latitude",
            "source_b": "AADR_Lat",
            "status": "OBSERVED_EQUIVALENCE"
        }
    ]

    result = resolve_mapping_conflicts(
        matches,
        diagnostics
    )

    assert result[0]["status"] == "MATCHED"
    assert result[1]["status"] == "REDUNDANT"

    assert matches[0]["status"] == "CONFLICT"


def test_preserve_divergent_columns():

    matches = [
        {
            "source": "Latitude",
            "target": "Latitude",
            "method": "ALIAS",
            "status": "CONFLICT"
        },
        {
            "source": "AADR_Lat",
            "target": "Latitude",
            "method": "ALIAS",
            "status": "CONFLICT"
        }
    ]

    diagnostics = [
        {
            "target": "Latitude",
            "source_a": "Latitude",
            "source_b": "AADR_Lat",
            "status": "DIVERGENT"
        }
    ]

    result = resolve_mapping_conflicts(
        matches,
        diagnostics
    )

    assert all(
        match["status"] == "CONFLICT"
        for match in result
    )

def test_exact_comparison():

    assert compare_values(
        "60.0", "60.0"
    ) == "EXACT"


def test_numeric_equivalence():

    assert compare_values(
        "60.0", "60", comparison="numeric"
    ) == "NUMERIC_EQUIVALENT"


def test_numeric_divergence():

    assert compare_values(
        "60.0", "61.0", comparison="numeric"
    ) == "DIFFERENT"


def test_text_comparison():

    assert compare_values(
        "001", "1", comparison="text"
    ) == "DIFFERENT"


def test_invalid_numeric_comparison():

    assert compare_values(
        "invalid", "60", comparison="numeric"
    ) == "DIFFERENT"

def test_normalize_name():

    assert normalize_name("Sexo Genético") == "sexogenetico"

    assert normalize_name("Genetic_Sex") == "geneticsex"

    assert normalize_name("GENETIC SEX") == "geneticsex"
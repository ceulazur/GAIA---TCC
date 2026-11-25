
"""Testes de segurança da curadoria de metadados."""

from gaia.rules import (
    norm_year,
    norm_coord,
    parse_coord_float,
    is_swapped
)

from gaia.textutil import (
    classify_value,
    is_blank
)


# ============================================================
# DISPONIBILIDADE DOS METADADOS
# ============================================================

def test_missing_aadr():
    assert is_blank("..")
    assert classify_value("..") == "MISSING"


def test_contextual_missing():
    assert is_blank("n/a (female)")
    assert classify_value("n/a (female)") == "CONTEXT_DEPENDENT"


def test_unknown_genetic_sex():
    assert classify_value("U", "Genetic_Sex") == "UNKNOWN"
    assert not is_blank("U")


# ============================================================
# SEGURANÇA CRONOLÓGICA
# ============================================================

def test_calendar_year():
    assert norm_year("1200 BC") == "-1200"
    assert norm_year("1500 AD") == "1500"


def test_no_automatic_bp_conversion():
    assert norm_year("3150 BP") is None


def test_conflicting_eras():
    assert norm_year("BC 1200 AD") is None


# ============================================================
# SEGURANÇA GEOGRÁFICA
# ============================================================

def test_invalid_minutes():
    assert parse_coord_float("52°75'N") is None


def test_invalid_seconds():
    assert parse_coord_float('52°30\'75"N') is None


def test_possible_coordinate_swap():
    assert is_swapped("120", "45")


def test_impossible_coordinate_swap():
    assert not is_swapped("250", "45")


def test_coordinate_precision():
    assert norm_coord("52,512345", -90, 90) == "52.512345"


def test_invalid_latitude_hemisphere():
    assert norm_coord("52 E", -90, 90) is None


def test_invalid_longitude_hemisphere():
    assert norm_coord("52 N", -180, 180) is None


def test_conflicting_coordinate_sign():
    assert parse_coord_float("-52 N") is None
    assert parse_coord_float("+52 S") is None

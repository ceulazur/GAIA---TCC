
"""Testes de segurança da curadoria de metadados."""

from gaia.rules import (
    norm_year,
    norm_coord,
    parse_coord_float,
    is_swapped,
    row_holds,
)

from gaia.textutil import (
    classify_value,
    is_blank,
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
# ============================================================
# SEGURANÇA DOS AGENTES
# ============================================================

from gaia.agents import (
    Ctx,
    NormalizerAgent,
    OntologyAgent,
)

from gaia.schema import Field, Schema
from gaia.ontology import Ontology


def make_agent_schema():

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


def make_agent_ontology():

    onto = Ontology()

    onto.add(
        "UBERON:9900001",
        "femur",
        ["shared term"],
    )

    onto.add(
        "UBERON:9900002",
        "tibia",
        ["shared term"],
    )

    return onto


class SafetyMockLLM:

    batch_size = 10

    def __init__(self, response):

        self.response = response

    def complete_json(self, prompt, system=""):

        return self.response


def test_agent_preserves_missing_markers():

    ctx = Ctx(schema=make_agent_schema())

    rows = [{
        "Poseidon_ID": "S001",
        "Genetic_Sex": "U",
        "Country": "..",
        "Latitude": "n/a",
        "Longitude": "n/a (unknown)",
    }]

    original = rows[0].copy()

    NormalizerAgent().run(ctx, rows)

    assert rows[0] == original


def test_agent_does_not_swap_coordinates():

    ctx = Ctx(schema=make_agent_schema())

    rows = [{
        "Poseidon_ID": "S001",
        "Latitude": "120",
        "Longitude": "45",
    }]

    NormalizerAgent().run(ctx, rows)

    assert rows[0]["Latitude"] == "120"
    assert rows[0]["Longitude"] == "45"


def test_swap_check_reads_values_before_any_edit():

    ctx = Ctx(schema=make_agent_schema())

    rows = [{
        "Poseidon_ID": "S001",
        "Latitude": "120,50",
        "Longitude": "45,25",
    }]

    NormalizerAgent().run(ctx, rows)

    assert rows[0]["Latitude"] == "120,50"
    assert rows[0]["Longitude"] == "45,25"
    assert [c.rule_id for c in ctx.changes] == ["POSSIBLE_SWAP"] * 2


def test_inconsistent_interval_holds_the_dates():

    ctx = Ctx(schema=make_agent_schema())

    rows = [
        {"Poseidon_ID": "S001", "Date_BC_AD_Start": "900", "Date_BC_AD_Median": "+0800",
         "Date_BC_AD_Stop": "1000", "Country": "Brasil"},
        {"Poseidon_ID": "S002", "Date_BC_AD_Start": "700", "Date_BC_AD_Median": "+0800",
         "Date_BC_AD_Stop": "1000", "Country": "Brasil"},
    ]

    NormalizerAgent().run(ctx, rows)

    # A regra retém só as datas; o resto do registro segue normalizado.
    assert rows[0]["Date_BC_AD_Median"] == "+0800"
    assert rows[0]["Country"] == "BRA"
    assert "DATE_INTERVAL" in [c.rule_id for c in ctx.changes if c.record_id == "S001"]
    assert not any(c.rule_id == "DATE_INTERVAL" for c in ctx.changes if c.record_id == "S002")


def test_blocked_date_column_is_not_interpreted():

    row = {"Date_BC_AD_Start": "900", "Date_BC_AD_Median": "800", "Date_BC_AD_Stop": "1000"}

    assert set(row_holds(row)) == set(row)
    assert row_holds(row, blocked={"Date_BC_AD_Stop"}) == {}


def test_agent_distinguishes_duplicate_ids():

    ctx = Ctx(schema=make_agent_schema())

    rows = [
        {
            "Poseidon_ID": "S001",
            "Genetic_Sex": "female",
        },
        {
            "Poseidon_ID": "S001",
            "Genetic_Sex": "M",
        },
    ]

    NormalizerAgent().run(ctx, rows)

    assert rows[0]["Genetic_Sex"] == "F"
    assert rows[1]["Genetic_Sex"] == "M"


def test_agent_respects_blocked_fields():

    ctx = Ctx(
        schema=make_agent_schema(),
        blocked_fields={"Country"},
    )

    rows = [{
        "Poseidon_ID": "S001",
        "Country": "Brasil",
    }]

    NormalizerAgent().run(ctx, rows)

    assert rows[0]["Country"] == "Brasil"


def test_agent_does_not_invent_missing_columns():

    ctx = Ctx(schema=make_agent_schema())

    rows = [{
        "Poseidon_ID": "S001",
        "Genetic_Sex": "M",
    }]

    NormalizerAgent().run(ctx, rows)

    assert "Country" not in rows[0]
    assert "Latitude" not in rows[0]


def test_agent_abstains_from_ambiguous_bp_conversion():

    ctx = Ctx(
        schema=make_agent_schema(),
        llm=SafetyMockLLM({
            "results": [{
                "i": 0,
                "value": "-1550",
            }],
        }),
    )

    rows = [{
        "Poseidon_ID": "S001",
        "Date_BC_AD_Median": "3500 BP",
    }]

    NormalizerAgent().run(
        ctx,
        rows,
        use_llm=True,
    )

    # A informação original deve ser preservada.
    assert rows[0]["Date_BC_AD_Median"] == "3500 BP"

    # Não deve produzir uma conversão sem
    # contexto cronológico suficiente.
    assert len(ctx.suggestions) == 0

    # A abstenção deve ser registrada na proveniência.
    assert any(
        change.field == "Date_BC_AD_Median"
        and change.origin == "abstain"
        for change in ctx.changes
    )

def test_ontology_preserves_original_description():

    ctx = Ctx(
        schema=make_agent_schema(),
        onto=make_agent_ontology(),
    )

    rows = [{
        "Poseidon_ID": "S001",
        "Source_Tissue": "femur",
    }]

    OntologyAgent().run(ctx, rows)

    assert rows[0]["Source_Tissue"] == "femur"

    assert (
        rows[0]["Source_Tissue_ID"]
        == "UBERON:9900001"
    )

    assert ctx.changes[0].field == "Source_Tissue_ID"


def test_ontology_preserves_existing_id():

    ctx = Ctx(
        schema=make_agent_schema(),
        onto=make_agent_ontology(),
    )

    rows = [{
        "Poseidon_ID": "S001",
        "Source_Tissue": "femur",
        "Source_Tissue_ID": "UBERON:9900002",
    }]

    OntologyAgent().run(ctx, rows)

    assert (
        rows[0]["Source_Tissue_ID"]
        == "UBERON:9900002"
    )

    assert any(
        change.rule_id == "EXISTING_ID_REVIEW"
        for change in ctx.changes
    )


def test_ontology_abstains_on_ambiguity():

    ctx = Ctx(
        schema=make_agent_schema(),
        onto=make_agent_ontology(),
    )

    rows = [{
        "Poseidon_ID": "S001",
        "Source_Tissue": "shared term",
    }]

    OntologyAgent().run(ctx, rows)

    assert rows[0]["Source_Tissue_ID"] == ""

    assert any(
        change.origin == "abstain"
        for change in ctx.changes
    )


def test_ontology_does_not_simplify_complex_material():

    ctx = Ctx(
        schema=make_agent_schema(),
        onto=make_agent_ontology(),
        llm=SafetyMockLLM({
            "results": [{
                "i": 0,
                "term_en": "femur",
            }],
        }),
    )

    rows = [{
        "Poseidon_ID": "S001",
        "Source_Tissue": "multiple (femur; tibia)",
    }]

    OntologyAgent().run(
        ctx,
        rows,
        use_llm=True,
    )

    assert rows[0]["Source_Tissue_ID"] == ""

    assert (
        rows[0]["Source_Tissue"]
        == "multiple (femur; tibia)"
    )


def test_provenance_has_position_and_timestamp():

    ctx = Ctx(schema=make_agent_schema())

    rows = [{
        "Poseidon_ID": "S001",
        "Genetic_Sex": "female",
    }]

    NormalizerAgent().run(ctx, rows)

    change = ctx.changes[0]

    assert change.source_row == 1
    assert change.timestamp.endswith("+00:00")
    assert change.original == "female"
    assert change.final == "F"
# ============================================================
# NORMALIZAÇÃO GEOGRÁFICA
# ============================================================

from gaia.countries import country_to_iso3


def test_portuguese_country_names():

    assert country_to_iso3("Brasil") == "BRA"
    assert country_to_iso3("Alemanha") == "DEU"
    assert country_to_iso3("França") == "FRA"
    assert country_to_iso3("Itália") == "ITA"


def test_country_case_and_accents():

    assert country_to_iso3("BRASIL") == "BRA"
    assert country_to_iso3("brasil") == "BRA"
    assert country_to_iso3("Franca") == "FRA"


def test_country_iso_codes():

    assert country_to_iso3("BR") == "BRA"
    assert country_to_iso3("BRA") == "BRA"


def test_ambiguous_country_names():

    assert country_to_iso3("Korea") is None
    assert country_to_iso3("Coreia") is None
    assert country_to_iso3("Congo") is None


def test_explicit_korean_country_names():

    assert country_to_iso3("Coreia do Sul") == "KOR"
    assert country_to_iso3("Coreia do Norte") == "PRK"


def test_country_no_fuzzy_by_default():

    assert country_to_iso3("Brasill") is None


def test_revised_mapper_refuses_a_more_specific_term():
    """O revisado (padrão) recusa um termo mais específico; o original o aceita."""

    from gaia.agents import OriginalOntologyAgent

    onto = Ontology()
    onto.add("UBERON:9900003", "tooth root", [])
    llm = SafetyMockLLM({"results": [{"i": 0, "term_en": "tooth root", "id": "UBERON:9900003"}]})
    got = {}

    for agent in (OntologyAgent, OriginalOntologyAgent):
        rows = [{"Poseidon_ID": "S001", "Source_Tissue": "dente"}]
        agent().run(Ctx(schema=make_agent_schema(), onto=onto, llm=llm), rows, use_llm=True)
        got[agent.__name__] = rows[0]["Source_Tissue_ID"]

    assert got == {"OntologyAgent": "", "OriginalOntologyAgent": "UBERON:9900003"}


def test_agent_names_used_before_v02_still_work():
    from gaia import agents
    assert agents.NormalizadorAgent is agents.NormalizerAgent
    assert agents.OntologicoAgent is agents.OntologyAgent
    assert agents.OntologicoOriginalAgent is agents.OriginalOntologyAgent

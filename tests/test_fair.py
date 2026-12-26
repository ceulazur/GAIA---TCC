import pandas as pd

from gaia.schema import Field, Schema
from gaia.ontology import Ontology
from gaia.agents import Change

from gaia.pipeline import PipelineResult

from gaia.review import (
    ReviewDecision,
    prepare_review_queue,
    apply_review,
)

from gaia.fair import (
    fair_checks,
    fair_score,
    compare_fair,
    evaluate_review_fair,
)


def make_schema():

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
                name="Source_Tissue",
                kind="ontology",
                ontology="uberon",
            ),
        ],
    )


def make_data():

    return pd.DataFrame({
        "Poseidon_ID": ["S001", "S002"],
        "Genetic_Sex": ["M", "F"],
        "Country": ["BRA", "PER"],
        "Source_Tissue": ["femur", "tibia"],
    })


def make_ontology():

    ontology = Ontology()

    ontology.add(
        "UBERON:9900001",
        "femur",
    )

    ontology.add(
        "UBERON:9900002",
        "tibia",
    )

    return ontology


def get_check(checks, cid):

    return next(
        check
        for check in checks
        if check["id"] == cid
    )


# ============================================================
# Identificadores
# ============================================================

def test_identifier_presence():

    df = make_data()

    df.loc[1, "Poseidon_ID"] = ".."

    checks = fair_checks(
        df,
        make_schema(),
    )

    assert get_check(
        checks, "F1"
    )["score"] == 0.5


def test_identifier_uniqueness():

    df = make_data()

    df.loc[1, "Poseidon_ID"] = "S001"

    checks = fair_checks(
        df,
        make_schema(),
    )

    assert get_check(
        checks, "F2"
    )["score"] == 0.0


def test_missing_identifier_column():

    df = make_data().drop(
        columns=["Poseidon_ID"]
    )

    checks = fair_checks(
        df,
        make_schema(),
    )

    assert get_check(
        checks, "F1"
    )["score"] == 0.0

    assert get_check(
        checks, "F2"
    )["score"] is None


# ============================================================
# Referências
# ============================================================

def test_missing_data_reference_column():

    checks = fair_checks(
        make_data(),
        make_schema(),
    )

    check = get_check(checks, "A1")

    assert check["score"] is None

    assert check["status"] == "NOT_EVALUATED"


def test_data_reference_presence():

    df = make_data()

    df["Data_PID"] = [
        "PRJEB12345",
        "..",
    ]

    checks = fair_checks(
        df,
        make_schema(),
    )

    assert get_check(
        checks, "A1"
    )["score"] == 0.5


# ============================================================
# Formatos
# ============================================================

def test_format_conformity():

    df = make_data()

    df.loc[0, "Country"] = "Brasil"

    checks = fair_checks(
        df,
        make_schema(),
    )

    assert get_check(
        checks, "I1"
    )["score"] == 0.75


def test_format_excludes_missing_values():

    df = make_data()

    df.loc[0, "Country"] = ".."

    checks = fair_checks(
        df,
        make_schema(),
    )

    check = get_check(checks, "I1")

    assert check["score"] == 1.0

    assert check["denominator"] == 3


def test_blocked_fields_are_excluded():

    df = make_data()

    df.loc[0, "Country"] = "XXX"

    checks = fair_checks(
        df,
        make_schema(),
        blocked_fields={"Country"},
    )

    check = get_check(checks, "I1")

    assert check["score"] == 1.0

    assert check["denominator"] == 2


# ============================================================
# Ontologia
# ============================================================

def test_ontology_not_loaded():

    checks = fair_checks(
        make_data(),
        make_schema(),
    )

    check = get_check(checks, "I2")

    assert check["score"] is None

    assert check["status"] == "NOT_EVALUATED"


def test_ontology_coverage():

    df = make_data()

    df["Source_Tissue_ID"] = [
        "UBERON:9900001",
        "",
    ]

    checks = fair_checks(
        df,
        make_schema(),
        onto=make_ontology(),
    )

    assert get_check(
        checks, "I2"
    )["score"] == 0.5


def test_invalid_ontology_identifier():

    df = make_data()

    df["Source_Tissue_ID"] = [
        "UBERON:0000000",
        "",
    ]

    checks = fair_checks(
        df,
        make_schema(),
        onto=make_ontology(),
    )

    assert get_check(
        checks, "I2"
    )["score"] == 0.0


# ============================================================
# Licença
# ============================================================

def test_license_declared():

    checks = fair_checks(
        make_data(),
        make_schema(),
        license_declared="CC0-1.0",
    )

    assert get_check(
        checks, "R1"
    )["score"] == 1.0


def test_license_missing_marker():

    checks = fair_checks(
        make_data(),
        make_schema(),
        license_declared="..",
    )

    assert get_check(
        checks, "R1"
    )["score"] == 0.0


# ============================================================
# Proveniência
# ============================================================

def test_provenance_without_changes():

    df = make_data()

    checks = fair_checks(
        df,
        make_schema(),
        changes=[],
        df_original=df.copy(),
    )

    assert get_check(
        checks, "R2"
    )["score"] is None


def test_provenance_unlogged_change():

    original = make_data()

    curated = original.copy()

    curated.loc[0, "Country"] = "PER"

    checks = fair_checks(
        curated,
        make_schema(),
        changes=[],
        df_original=original,
    )

    assert get_check(
        checks, "R2"
    )["score"] == 0.0


def test_provenance_logged_change():

    original = make_data()

    original.loc[0, "Country"] = "Brasil"

    curated = original.copy()

    curated.loc[0, "Country"] = "BRA"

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

    checks = fair_checks(
        curated,
        make_schema(),
        changes=changes,
        df_original=original,
    )

    assert get_check(
        checks, "R2"
    )["score"] == 1.0


def test_ontology_provenance():

    original = make_data()

    curated = original.copy()

    curated["Source_Tissue_ID"] = [
        "UBERON:9900001",
        "",
    ]

    changes = [
        Change(
            record_id="S001",
            field="Source_Tissue_ID",
            original="",
            final="UBERON:9900001",
            agent="ontology_mapper",
            origin="rule",
            source_row=1,
        )
    ]

    checks = fair_checks(
        curated,
        make_schema(),
        onto=make_ontology(),
        changes=changes,
        df_original=original,
    )

    assert get_check(
        checks, "R2"
    )["score"] == 1.0


# ============================================================
# Qualidade
# ============================================================

def test_completeness_excludes_missing_markers():

    df = make_data()

    df.loc[0, "Country"] = ".."

    df.loc[1, "Genetic_Sex"] = "U"

    checks = fair_checks(
        df,
        make_schema(),
    )

    check = get_check(checks, "Q1")

    assert check["numerator"] == 4

    assert check["denominator"] == 6

    assert check["score"] == 0.6667


# ============================================================
# Comparação
# ============================================================

def test_fair_score_excludes_quality_and_provenance():

    checks = [
        {
            "id": "F1",
            "score": 1.0,
            "aggregate": True,
        },
        {
            "id": "Q1",
            "score": 0.0,
            "aggregate": False,
        },
        {
            "id": "R2",
            "score": 0.0,
            "aggregate": False,
        },
    ]

    assert fair_score(checks) == 1.0


def test_fair_comparison_uses_common_indicators():

    df = make_data()

    before = fair_checks(
        df,
        make_schema(),
    )

    after = fair_checks(
        df,
        make_schema(),
        onto=make_ontology(),
    )

    comparison = compare_fair(
        before,
        after,
    )

    assert "I2" not in comparison[
        "common_indicators"
    ]

    assert comparison["delta"] == 0.0


def test_fair_comparison_detects_improvement():

    original = make_data()

    original.loc[0, "Country"] = "Brasil"

    curated = original.copy()

    curated.loc[0, "Country"] = "BRA"

    before = fair_checks(
        original,
        make_schema(),
    )

    after = fair_checks(
        curated,
        make_schema(),
    )

    comparison = compare_fair(
        before,
        after,
    )

    assert comparison["delta"] > 0
    
    
# ============================================================
# Proveniência humana e avaliação por etapas
# ============================================================

def test_human_provenance():

    original = make_data()

    original.loc[0, "Country"] = "Korea"

    reviewed = original.copy()

    reviewed.loc[0, "Country"] = "KOR"

    changes = [
        Change(
            record_id="S001",
            field="Country",
            original="Korea",
            final="KOR",
            agent="human_reviewer",
            origin="human",
            rule_id="HUMAN_APPROVE",
            justification="Fonte original consultada.",
            source_row=1,
        )
    ]

    checks = fair_checks(
        reviewed,
        make_schema(),
        changes=changes,
        df_original=original,
    )

    check = get_check(checks, "R2")

    assert check["numerator"] == 1

    assert check["denominator"] == 1

    assert check["score"] == 1.0


def test_human_provenance_without_actual_change():

    original = make_data()

    changes = [
        Change(
            record_id="S001",
            field="Country",
            original="BRA",
            final="BRA",
            agent="human_reviewer",
            origin="human",
            rule_id="HUMAN_REJECT",
            source_row=1,
        )
    ]

    checks = fair_checks(
        original.copy(),
        make_schema(),
        changes=changes,
        df_original=original,
    )

    check = get_check(checks, "R2")

    assert check["score"] is None

    assert check["denominator"] == 0


def test_human_provenance_wrong_record():

    original = make_data()

    reviewed = original.copy()

    reviewed.loc[0, "Country"] = "PER"

    changes = [
        Change(
            record_id="S002",
            field="Country",
            original="BRA",
            final="PER",
            agent="human_reviewer",
            origin="human",
            source_row=1,
        )
    ]

    checks = fair_checks(
        reviewed,
        make_schema(),
        changes=changes,
        df_original=original,
    )

    assert get_check(
        checks, "R2"
    )["score"] == 0.0


def make_review_scenario():

    """Cria uma execução controlada com duas etapas.

    O agente normaliza um país.
    O pesquisador confirma uma associação ontológica.
    """

    schema = make_schema()

    onto = make_ontology()

    mapped = make_data()

    mapped.loc[0, "Country"] = "Brasil"

    automatic = mapped.copy(deep=True)

    automatic.loc[0, "Country"] = "BRA"

    automatic["Source_Tissue_ID"] = ["", ""]

    automatic_changes = [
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
            "proposed": "UBERON:9900001",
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
        changes=automatic_changes,
        suggestions=suggestions,
    )

    return result, schema, onto


def test_review_fair_has_three_stages():

    result, schema, onto = make_review_scenario()

    review = apply_review(
        result,
        [],
        schema,
        onto,
    )

    evaluation = evaluate_review_fair(
        result,
        review,
        schema,
        onto,
    )

    assert set(evaluation["stages"]) == {
        "T0",
        "T1",
        "T2",
    }

    assert set(evaluation["comparisons"]) == {
        "automatic",
        "human_review",
    }


def test_review_fair_separates_improvements():

    result, schema, onto = make_review_scenario()

    suggestion = prepare_review_queue(result)[0]

    decision = ReviewDecision(
        suggestion_id=suggestion["suggestion_id"],
        action="APPROVE",
        justification="Associação verificada.",
    )

    review = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    evaluation = evaluate_review_fair(
        result,
        review,
        schema,
        onto,
    )

    t0 = evaluation["stages"]["T0"]["checks"]

    t1 = evaluation["stages"]["T1"]["checks"]

    t2 = evaluation["stages"]["T2"]["checks"]

    # A melhoria de formato pertence à etapa automática.

    assert get_check(t0, "I1")["score"] == 0.75

    assert get_check(t1, "I1")["score"] == 1.0

    assert get_check(t2, "I1")["score"] == 1.0

    # A melhoria ontológica pertence à etapa humana.

    assert get_check(t0, "I2")["score"] == 0.0

    assert get_check(t1, "I2")["score"] == 0.0

    assert get_check(t2, "I2")["score"] == 0.5


def test_review_fair_separates_provenance():

    result, schema, onto = make_review_scenario()

    suggestion = prepare_review_queue(result)[0]

    decision = ReviewDecision(
        suggestion_id=suggestion["suggestion_id"],
        action="APPROVE",
        justification="Conceito verificado.",
    )

    review = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    evaluation = evaluate_review_fair(
        result,
        review,
        schema,
        onto,
    )

    automatic = evaluation["provenance"]["automatic"]

    human = evaluation["provenance"]["human_review"]

    assert automatic["score"] == 1.0

    assert automatic["denominator"] == 1

    assert human["score"] == 1.0

    assert human["denominator"] == 1


def test_review_fair_without_human_changes():

    result, schema, onto = make_review_scenario()

    suggestion = prepare_review_queue(result)[0]

    decision = ReviewDecision(
        suggestion_id=suggestion["suggestion_id"],
        action="REJECT",
        justification="Evidência insuficiente.",
    )

    review = apply_review(
        result,
        [decision],
        schema,
        onto,
    )

    evaluation = evaluate_review_fair(
        result,
        review,
        schema,
        onto,
    )

    assert evaluation["comparisons"][
        "human_review"
    ]["delta"] == 0.0

    assert evaluation["provenance"][
        "human_review"
    ]["score"] is None

    assert evaluation["provenance"][
        "human_review"
    ]["denominator"] == 0

    assert len(review.decisions) == 1

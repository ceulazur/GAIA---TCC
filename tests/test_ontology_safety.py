from gaia.ontology import Ontology


def make_ontology():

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


def test_unique_exact_match():

    onto = make_ontology()

    assert onto.exact("femur") == "UBERON:9900001"


def test_exact_synonym():

    onto = make_ontology()

    assert onto.exact("thigh bone") == "UBERON:9900001"


def test_ambiguous_exact_match():

    onto = make_ontology()

    assert onto.exact("shared term") is None
    assert onto.is_ambiguous("shared term")


def test_all_exact_matches_are_preserved():

    onto = make_ontology()

    assert onto.exact_matches("shared term") == [
        "UBERON:9900001",
        "UBERON:9900002",
    ]


def test_unknown_term():

    onto = make_ontology()

    assert onto.exact("unrecognized material") is None
    assert not onto.is_ambiguous("unrecognized material")


def test_candidates_preserve_ambiguity():

    onto = make_ontology()

    candidates = onto.candidates("shared term")

    identifiers = {
        term_id
        for term_id, _, _ in candidates
    }

    assert "UBERON:9900001" in identifiers
    assert "UBERON:9900002" in identifiers


def test_repeated_synonym_is_not_ambiguous():

    onto = Ontology()

    onto.add(
        "UBERON:9900001",
        "femur",
        ["femur", "femur"],
    )

    assert not onto.is_ambiguous("femur")
    assert onto.exact("femur") == "UBERON:9900001"
# Os identificadores utilizados nesses testes são fictícios 
 # eLes servem exclusivamente para testar o comportamento do código
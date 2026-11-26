import pandas as pd

import helpers
from gaia import rules
from gaia.countries import country_to_iso3
from gaia.fair import fair_checks, fair_score
from gaia.llm import LLM
from gaia.metrics import evaluate
from gaia.perturb import perturb_dataset
from gaia.pipeline import CONDITIONS, run_pipeline


# ---------- regras ----------
def test_year():
    assert rules.norm_year("1200 BC") == "-1200"
    assert rules.norm_year("BC 1200") == "-1200"
    assert rules.norm_year("3150 BP") is None
    assert rules.norm_year("1500 AD") == "1500"
    assert rules.norm_year("-1200") == "-1200"
    assert rules.norm_year("ca. 1200 BC") is None  # regra não sabe; fica para o LLM


def test_coord():
    assert rules.norm_coord("52,5", -90, 90) == "52.5"
    assert rules.norm_coord("13.3 W", -180, 180) == "-13.3"
    assert rules.norm_coord("52\u00b030'N", -90, 90) == "52.5"
    assert rules.norm_coord("120", -90, 90) is None      # fora do intervalo


def test_sex_and_country():

    assert rules.norm_sex("Male") == "M"
    assert rules.norm_sex("fêmea") == "F"
    assert rules.norm_sex("hombre") is None

    # Correspondências determinísticas.
    assert country_to_iso3("Germany") == "DEU"
    assert country_to_iso3("DE") == "DEU"
    assert country_to_iso3("Alemanha") == "DEU"

    # Correspondência aproximada desabilitada por padrão.
    assert country_to_iso3("Germny") is None

    # Correspondência aproximada explicitamente habilitada.
    assert country_to_iso3("Germny", fuzzy=True) == "DEU"

    # Preservação de ambiguidades geográficas.
    assert country_to_iso3("Korea") is None
    assert country_to_iso3("Congo") is None

def test_swapped():
    assert rules.is_swapped("120.5", "35.2") is True
    assert rules.is_swapped("35.2", "120.5") is False


# ---------- ontologia ----------
def test_ontology():
    o = helpers.onto()
    assert o.exact("Petrous Bone") == "UBERON:9900002"
    assert o.has("UBERON:9900001") and not o.has("UBERON:0000000")
    assert o.candidates("temporal bone (petrous)", 3)[0][0] == "UBERON:9900012"


# ---------- perturbação ----------
def test_perturb_is_reproducible_and_scales():
    s, g = helpers.schema(), helpers.gold()
    a, la = perturb_dataset(g, s, 0.3, 1)
    b, lb = perturb_dataset(g, s, 0.3, 1)
    assert a.equals(b) and la.equals(lb)
    _, low = perturb_dataset(g, s, 0.1, 1)
    _, high = perturb_dataset(g, s, 0.6, 1)
    assert len(low) < len(la) < len(high)


# ---------- métricas ----------
def test_metrics_perfect_and_regression():
    s, g, o = helpers.schema(), helpers.gold(), helpers.onto()
    clean_in = g[[s.id_column] + s.names()].copy()
    perfect = g.drop(columns=["split"]).copy()
    m = evaluate(clean_in, perfect, g, s, o)
    assert m["ALL"]["accuracy"] == 1.0 and m["ALL"]["recall"] == 1.0
    broken = perfect.copy()
    broken.loc[0, "Country"] = "XXX"
    m2 = evaluate(clean_in, broken, g, s, o)
    assert m2["ALL"]["regression_rate"] > 0 and m2["ALL"]["accuracy"] < 1.0


# ---------- pipeline ----------
def test_b0_does_not_break_clean_data():
    s, g, o = helpers.schema(), helpers.gold(), helpers.onto()
    clean_in = g[[s.id_column] + s.names()].copy()
    out, _ = run_pipeline(clean_in, s, o, None, CONDITIONS["B0"])
    m = evaluate(clean_in, out, g, s, o)
    assert m["ALL"]["regression_rate"] == 0.0


def test_gaia_with_mock_llm_preserves_automatic_quality(tmp_path):
    s, g, o = helpers.schema(), helpers.gold(), helpers.onto()

    din, log = perturb_dataset(g, s, 0.3, 42)

    out0, _ = run_pipeline(
        din, s, o, None, CONDITIONS["B0"]
    )

    llm = LLM(
        backend="mock",
        cache_dir=str(tmp_path),
        min_interval=0,
        mock_fn=helpers.oracle,
    )

    out2, changes = run_pipeline(
        din, s, o, llm, CONDITIONS["B2"]
    )

    m0 = evaluate(din, out0, g, s, o, log)
    m2 = evaluate(din, out2, g, s, o, log)

    # A abordagem híbrida não deve degradar a qualidade
    # automática neste cenário controlado.
    assert m2["ALL"]["accuracy"] >= m0["ALL"]["accuracy"]

    # Preservação estrutural dos registros.
    assert len(out2) == len(din)

    assert (
        out2[s.id_column].tolist()
        == din[s.id_column].tolist()
    )

    # A abordagem híbrida deve permitir alterações
    # automáticas provenientes do LLM.
    llm_changes = [
         change for change in changes
         if change.origin == "llm"
    ]

    assert llm_changes

# As alterações devem estar registradas e
# representar modificações efetivas.
    for change in llm_changes:
     assert change.original != change.final
     assert change.agent
     assert change.justification

def test_hallucinated_ontology_id_is_rejected(tmp_path):
    s, o = helpers.schema(), helpers.onto()
    df = pd.DataFrame([{"Poseidon_ID": "x1", "Genetic_Sex": "M", "Date_BC_AD_Median": "-100", "Country": "DEU",
                        "Latitude": "50.0000", "Longitude": "10.0000", "Source_Tissue": "zzz unknown thing bone"}])

    def bad(prompt):
        items = __import__("json").loads(prompt.split("ITEMS_JSON: ", 1)[1])
        if prompt.startswith("Choose"):
            return __import__("json").dumps({"results": [{"i": it["i"], "id": "UBERON:0000000"} for it in items]})
        return '{"results": []}'
    llm = LLM(backend="mock", cache_dir=str(tmp_path), min_interval=0, mock_fn=bad)
    out, changes = run_pipeline(df, s, o, llm, CONDITIONS["B2"])
    assert out.loc[0, "Source_Tissue_ID"] == ""
    assert any(c.origin == "abstain" and c.field == "Source_Tissue" for c in changes)


# ---------- cache do LLM ----------
def test_llm_cache(tmp_path):
    calls = []
    llm = LLM(backend="mock", cache_dir=str(tmp_path), min_interval=0, mock_fn=lambda p: calls.append(1) or '{"a": 1}')
    assert llm.complete_json("oi") == {"a": 1}
    assert llm.complete_json("oi") == {"a": 1}
    assert len(calls) == 1 and llm.stats["cache_hits"] == 1


# ---------- FAIR ----------
def test_fair_improves_after_curation(tmp_path):
    s, g, o = helpers.schema(), helpers.gold(), helpers.onto()
    din, _ = perturb_dataset(g, s, 0.6, 3)
    out, changes = run_pipeline(din, s, o, None, CONDITIONS["B0"])
    before = fair_score(fair_checks(din, s, o, license_declared="CC0-1.0"))
    after = fair_score(fair_checks(out, s, o, license_declared="CC0-1.0", changes=changes, df_original=din))
    assert after > before

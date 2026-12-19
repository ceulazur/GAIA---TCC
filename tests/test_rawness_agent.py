"""Testes de gaia.rawness.agent.RawnessAuditorAgent."""

import pandas as pd
import pytest

from gaia.rawness.agent import AGENT, NEW_COLUMNS, RawnessAuditorAgent
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.tags import RawnessCall, eager_role, tags_for


def mk(run, level, extra=()):
    tags = tags_for(level, extra=extra)
    return RawnessCall(run_accession=run, level=level, tags=tags, eager_role=eager_role(level, tags),
                       evidence_source="rawaudit_head", evidence_rank=3)


@pytest.fixture
def reg():
    r = RawnessRegistry()
    r.add(mk("ERR1000001", "R0"))
    r.add(mk("ERR1000002", "R3"))
    r.add(mk("ERR1000003", "R2"))
    r.add(mk("ERR1000004", "R0", extra=("PMD_SELECTED",)))
    r.add(mk("ERR1000005", "R?"))
    return r


@pytest.fixture
def df():
    return pd.DataFrame({
        "Sample_ID": ["A", "B", "C", "D", "E", "F", "G"],
        "Country": ["Brazil", "Peru", "Chile", "Peru", "Brazil", "Peru", "Chile"],
        "Run_ID": [
            "ERR1000001",               # raw
            "ERR1000001;ERR1000002",    # misto
            "ERR9999999",               # sem chamada
            None,                        # sem run
            "ERR1000001;ERR1000003",    # raw + raw
            "ERR1000004",               # bloqueado
            "ERR1000005",               # indeterminado
        ],
    })


def test_annotate_adds_columns_and_keeps_existing(reg, df):
    orig = df.copy()
    out, changes, diags, sugg, summary = RawnessAuditorAgent(reg).annotate(df, id_column="Sample_ID")
    assert list(out.columns) == list(orig.columns) + list(NEW_COLUMNS)
    pd.testing.assert_frame_equal(out[orig.columns], orig)
    pd.testing.assert_frame_equal(df, orig)            # entrada não modificada
    roles = out["Eager_Role"].tolist()
    assert roles == ["raw", "mixed", "unaudited", "", "raw", "blocked", "undetermined"]
    assert out.loc[0, "Read_Processing_Level"] == "R0"
    assert out.loc[0, "Rawness_Tags"] == "RAW_UNTRIMMED"
    assert out.loc[0, "Rawness_Evidence"] == "ERR1000001=R0@rawaudit_head"
    assert out.loc[4, "Read_Processing_Level"] == "R2"
    assert out.loc[4, "Rawness_Tags"] == "RAW_UNTRIMMED;RAW_TRIMMED_LENGTH_FLOOR"
    assert out.loc[3, "Read_Processing_Level"] == ""


def test_mixed_record(reg, df):
    out, changes, diags, sugg, _ = RawnessAuditorAgent(reg).annotate(df, id_column="Sample_ID")
    assert out.loc[1, "Eager_Role"] == "mixed"
    assert out.loc[1, "Read_Processing_Level"] == "R3"
    rw01 = [d for d in diags if d.code == "RW01"]
    assert len(rw01) == 1
    assert rw01[0].record_id == "B" and rw01[0].severity == "ERROR"
    assert rw01[0].original_value == "ERR1000001;ERR1000002" and rw01[0].source_row == 2
    s = [x for x in sugg if x["record_id"] == "B"]
    assert len(s) == 1 and s[0]["status"] == "REVIEW_REQUIRED" and s[0]["agent"] == AGENT
    assert s[0]["proposed"] is None


def test_unknown_run_is_unaudited(reg, df):
    out, changes, diags, sugg, summary = RawnessAuditorAgent(reg).annotate(df, id_column="Sample_ID")
    assert out.loc[2, "Eager_Role"] == "unaudited"
    assert out.loc[2, "Read_Processing_Level"] == "R?"
    assert out.loc[2, "Rawness_Evidence"] == "no call for ERR9999999"
    rw05 = [d for d in diags if d.code == "RW05"]
    assert [d.record_id for d in rw05] == ["C"]
    codes = {d.record_id: d.code for d in diags}
    assert codes == {"B": "RW01", "C": "RW05", "F": "RW03", "G": "RW04"}
    assert {x["record_id"] for x in sugg} == {"B", "G"}
    assert summary["records_with_runs"] == 6
    assert summary["records_audited"] == 5
    assert summary["read_provenance_coverage"] == round(5 / 6, 4)
    assert summary["roles"] == {"raw": 2, "mixed": 1, "unaudited": 1, "blocked": 1, "undetermined": 1}


def test_changes_are_attributed_to_rawness_auditor(reg, df):
    _, changes, _, _, _ = RawnessAuditorAgent(reg).annotate(df, id_column="Sample_ID")
    # 4 colunas x 6 registros com run (o registro sem run não gera Change)
    assert len(changes) == 24
    assert {c.agent for c in changes} == {"rawness_auditor"}
    assert {c.origin for c in changes} == {"rule"}
    assert {c.field for c in changes} == set(NEW_COLUMNS)
    assert all(c.original == "" for c in changes)
    assert "D" not in {c.record_id for c in changes}
    c = next(c for c in changes if c.record_id == "B" and c.field == "Eager_Role")
    assert c.final == "mixed" and c.rule_id == "RAWNESS-Eager_Role" and c.source_row == 2


def test_record_ids_default_to_position(reg):
    df = pd.DataFrame({"Run_ID": ["ERR1000002"]})
    out, changes, diags, _, _ = RawnessAuditorAgent(reg).annotate(df)
    assert out.loc[0, "Eager_Role"] == "export"
    assert changes[0].record_id == "1"
    assert [d.code for d in diags] == ["RW02"]


def test_refuses_to_overwrite_existing_column(reg):
    df = pd.DataFrame({"Run_ID": ["ERR1000001"], "Eager_Role": ["raw"]})
    with pytest.raises(ValueError, match="Eager_Role"):
        RawnessAuditorAgent(reg).annotate(df)


def test_explicit_run_column_and_comma_separator(reg):
    df = pd.DataFrame({"runs_here": ["ERR1000001, ERR1000003"], "Run_ID": ["ERR1000002"]})
    out, *_ = RawnessAuditorAgent(reg, run_column="runs_here").annotate(df)
    assert out.loc[0, "Eager_Role"] == "raw"
    # sem run_column, usa as colunas conhecidas (Run_ID)
    out, *_ = RawnessAuditorAgent(reg).annotate(df)
    assert out.loc[0, "Eager_Role"] == "export"


def test_non_run_tokens_ignored(reg):
    df = pd.DataFrame({"Run_ID": ["n/a", "PRJEB123;ERR1000001"]})
    out, changes, *_ = RawnessAuditorAgent(reg).annotate(df)
    assert out["Eager_Role"].tolist() == ["", "raw"]
    assert len(changes) == 4


def test_partially_audited_record_is_not_raw(reg):
    df = pd.DataFrame({"Run_ID": ["ERR1000001;ERR9999999"]})
    out, _, diags, _, summary = RawnessAuditorAgent(reg).annotate(df)
    assert out.loc[0, "Eager_Role"] == "unaudited"

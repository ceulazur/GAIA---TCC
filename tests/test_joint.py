"""Testes do pipeline único (gaia.joint e comando ``gaia curate``), sem rede e sem bwa."""

import csv
import json

from pathlib import Path

import pytest

from gaia import cli
from gaia.joint import (
    RUN_FIELDS, combine_link, eager_row, fastq_pair, find_duplicates, read_run_list, run_joint, write_joint,
)
from gaia.llm import LLM
from gaia.ontology import Ontology
from gaia.rawness.consistency import read_details
from gaia.rawness.linker import Link
from gaia.rawness.tags import EVIDENCE_RANK, RawnessCall, eager_role, tags_for
from gaia.schema import load_schema

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = load_schema(ROOT / "config" / "fields_joint.yaml")
STUDY = {"A": "PRJEB1", "B": "PRJEB2"}


def record(run, alias, study="PRJEB1", **kw):
    return {"run_accession": run, "sample_accession": "S" + run, "study_accession": study, "sample_alias": alias,
            "library_layout": "SINGLE", "library_strategy": "WGS", "submitted_format": "FASTQ",
            "instrument_model": "Illumina HiSeq 4000", "fastq_ftp": f"ftp.sra.ebi.ac.uk/v/{run}.fastq.gz",
            "head_url": f"https://ftp.sra.ebi.ac.uk/v/{run}.fastq.gz", "fastq_md5": "md5" + run,
            "read_count": "5000000", "base_count": run[3:], "ena_status": "ok", "sra_status": "ok", **kw}


class FakeScout:
    def __init__(self, *records):
        self.records = {r["run_accession"]: r for r in records}
        self.stats = {"bytes": 10, "requests": 1, "cache_hits": 0}

    def lookup(self, runs):
        return {r: self.records[r] for r in runs}


def tagger(levels):
    def tag(path, **kw):
        run = Path(path).name.split(".")[0].split("_")[0]
        lv = levels.get(run, "R0")
        tags = tags_for(lv)
        row = {"run_accession": run, "bytes_read": 100, "modifiers": ""}
        return RawnessCall(run_accession=run, level=lv, tags=tags, eager_role=eager_role(lv, tags), path=str(path),
                           evidence_source="gaia_head_mapped", evidence_rank=EVIDENCE_RANK["gaia_head_mapped"],
                           evidence="fake"), row
    return tag


R = [f"ERR100000{i}" for i in range(1, 8)]


@pytest.fixture
def case(tmp_path):
    """IND1: bruto e exportação; IND2: um run disputado pelos nomes; IND3: sem run; HID9: outro estudo."""

    table = tmp_path / "t.janno"
    table.write_text(
        "Poseidon_ID\tGenetic_Sex\tCountry\tDate_BC_AD_Start\tDate_BC_AD_Median\tDate_BC_AD_Stop\tUDG\n"
        "IND1\tfemale\tBrasil\t100\t150\t200\thalf\n"
        "IND2\tM\tBRA\t100\t300\t200\tminus\n"
        "IND3\tU\tBRA\t100\t150\t200\tn/a\n"
        "HID9\tM\tPeru\t100\t150\t200\thalf\n")
    ssf = tmp_path / "t.ssf"
    ssf.write_text("poseidon_IDs\tudg\tlibrary_built\trun_accession\n"
                   f"IND1\thalf\tds\t{R[0]}\nIND1\thalf\tds\t{R[1]}\nIND2\tminus\tss\t{R[2]}\n"
                   f"IND2\tminus\tss\t{R[3]}\nHID9\thalf\tds\t{R[4]}\n")
    scout = FakeScout(record(R[0], "IND1"), record(R[1], "IND1"), record(R[2], "IND2"), record(R[3], "IND1"),
                      record(R[4], "HID9", "PRJEB2"))
    return table, ssf, scout, tagger({R[1]: "R3"})


def run_case(case, **kw):
    table, ssf, scout, tag = case
    return run_joint(table, read_run_list(ssf), SCHEMA, scout, tag=tag, **kw)


def rows_of(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------- tabela conjunta ------------------------------

def test_one_row_per_individual_and_run(case, tmp_path):
    res = run_case(case)
    out = write_joint(tmp_path / "out", res, SCHEMA)
    rows = rows_of(out / "joint.tsv")
    assert [(r["Poseidon_ID"], r["run_accession"]) for r in rows] == [
        ("IND1", R[0]), ("IND1", R[1]), ("IND2", R[2]), ("IND3", ""), ("HID9", R[4])]
    assert {r["Country"] for r in rows if r["Poseidon_ID"] == "IND1"} == {"BRA"}
    assert {r["Genetic_Sex"] for r in rows if r["Poseidon_ID"] == "IND1"} == {"F"}
    assert [r["level"] for r in rows] == ["R0", "R3", "R0", "", "R0"]
    assert [r["study_accession"] for r in rows] == ["PRJEB1", "PRJEB1", "PRJEB1", "", "PRJEB2"]


def test_parallel_reading_gives_the_same_result(case):
    one, three = run_case(case), run_case(case, workers=3)
    assert one.rows == three.rows and [c.run_accession for c in one.calls] == [c.run_accession for c in three.calls]


def test_disputed_run_is_not_attached_and_goes_to_review(case):
    res = run_case(case)
    assert not any(r["run_accession"] == R[3] for r in res.rows)
    item = [v for v in res.review if v["run_accession"] == R[3] and v["component"] == "linker"]
    assert len(item) == 1 and "IND1" in item[0]["reason"] and "IND2" in item[0]["reason"]
    assert {e["reason"] for e in res.excluded if e["run_accession"] == R[3]} == {"no individual linked"}


def test_date_interval_is_held_in_the_joint_run(case):
    res = run_case(case)
    held = {v["field"] for v in res.review if v["individual"] == "IND2" and v["lane"] == "metadata"}
    assert {"Date_BC_AD_Start", "Date_BC_AD_Median", "Date_BC_AD_Stop"} <= held


def test_every_value_from_the_model_goes_to_review(case, tmp_path):
    onto = Ontology()
    onto.add("UBERON:9900001", "femur", [])
    case[0].write_text("Poseidon_ID\tSource_Tissue\nIND1\tosso da coxa\nIND2\tfemur\nHID9\tfemur\n")
    llm = LLM(backend="mock", cache_dir=tmp_path / "llm", min_interval=0,
              mock_fn=lambda prompt: '{"results": [{"i": 0, "term_en": "femur"}]}')
    res = run_case(case, onto=onto, llm=llm)
    assert {r["Poseidon_ID"]: r["Source_Tissue_ID"] for r in res.rows}["IND1"] == "UBERON:9900001"
    got = [v for v in res.review if v["field"] == "Source_Tissue_ID"]
    assert [v["individual"] for v in got] == ["IND1"] and "UBERON:9900001" in got[0]["reason"]


def test_both_lanes_share_one_log(case):
    res = run_case(case)
    assert {e["lane"] for e in res.log} == {"metadata", "runs"}
    assert {"normalizer", "linker", "rawness_auditor", "consistency_auditor"} <= {e["component"] for e in res.log}
    country = [e for e in res.log if e["field"] == "Country" and e["individual"] == "IND1"]
    assert [(e["old_value"], e["new_value"], e["abstained"]) for e in country] == [("Brasil", "BRA", "False")]
    labels = [e for e in res.log if e["component"] == "consistency_auditor"]
    assert labels and all(e["old_value"] == e["new_value"] for e in labels)


def test_a_table_column_with_a_run_field_name_is_kept(case, tmp_path):
    table = case[0]
    lines = table.read_text().splitlines()
    table.write_text("\n".join([lines[0] + "\tlevel", *(x + "\tmine" for x in lines[1:])]) + "\n")
    res = run_case(case)
    assert res.rows[0]["level"] == "mine" and res.rows[0]["level_audited"] == "R0"
    assert res.summary["individuals_without_runs"] == 1


def test_repeated_individuals_are_refused(case):
    case[0].write_text(case[0].read_text() + "IND1\tF\tBRA\t1\t2\t3\thalf\n")
    with pytest.raises(ValueError, match="repeated"):
        run_case(case)


# ---------------- planilha do eager ----------------------------

def test_eager_sheet_has_only_suitable_runs(case, tmp_path):
    res = run_case(case)
    assert [r["Library_ID"] for r in res.eager] == [R[0], R[2], R[4]]
    assert [(r["UDG_Treatment"], r["Strandedness"], r["SeqType"]) for r in res.eager] == [
        ("half", "double", "SE"), ("none", "single", "SE"), ("half", "double", "SE")]
    assert res.guard.passed
    out = write_joint(tmp_path / "out", res, SCHEMA)
    assert len(rows_of(out / "eager_input.tsv")) == 3
    assert {r["run_accession"]: r["reason"] for r in rows_of(out / "eager_excluded.tsv")}[R[1]] == \
        "reads are export (R3)"


def sheet(call=None, rec=None, run=None, table=None, **kw):
    call = call or RawnessCall(run_accession=R[0], level="R0", eager_role="raw")
    return eager_row(R[0], "IND 1", call, rec or record(R[0], "x"), run or {"udg": "half", "library_built": "ds"},
                     table or {}, kw.pop("files", []), kw.pop("conflicts", []), **kw)


def test_eager_row_never_fills_what_is_not_stated():
    assert sheet()[0]["Sample_Name"] == "IND_1"
    assert "UDG" in sheet(run={"library_built": "ds"})[1]
    assert "mixed" in sheet(run={"udg": "half;minus", "library_built": "ds"})[1]
    assert "strandedness" in sheet(run={"udg": "half"})[1]
    assert "colour" in sheet(rec=record(R[0], "x", instrument_model="Sequencer Y"))[1]
    assert "FASTQ" in sheet(rec=record(R[0], "x", fastq_ftp=""))[1]
    assert "more than one" in sheet(pooled=True)[1]
    assert sheet(rec=record(R[0], "x", instrument_model="NextSeq 500"))[0]["Colour_Chemistry"] == "2"


def test_eager_row_reads_the_aadr_library_type():
    row = sheet(run={"x": ""}, table={"AADR_Library_Type": "ss.minus"})[0]
    assert (row["Strandedness"], row["UDG_Treatment"]) == ("single", "none")
    assert "strandedness" in sheet(run={"x": ""}, table={"AADR_Library_Type": "ss.half,ds.half"})[1]


def test_fastq_pair():
    assert fastq_pair(["a/E_1.fastq.gz", "a/E_2.fastq.gz"]) == ("a/E_1.fastq.gz", "a/E_2.fastq.gz")
    assert fastq_pair(["E.fastq.gz", "E_1.fastq.gz", "E_2.fastq.gz"]) == ("E_1.fastq.gz", "E_2.fastq.gz")
    assert fastq_pair(["E.fastq.gz"]) == ("E.fastq.gz", "")
    assert fastq_pair(["a.fastq.gz", "b.fastq.gz"]) == ("", "")


# ---------------- duplicatas e ligação -------------------------

def test_duplicates_by_md5_or_counts():
    recs = {r: record(r, "x") for r in R[:5]}
    recs[R[1]]["fastq_md5"] = recs[R[0]]["fastq_md5"]
    recs[R[3]].update(base_count=recs[R[2]]["base_count"])
    assert find_duplicates(recs) == {R[0]: [R[1]], R[1]: [R[0]], R[2]: [R[3]], R[3]: [R[2]]}
    for r in recs.values():
        r.update(read_count="900", base_count="90000", fastq_md5="")
    assert find_duplicates(recs) == {}                       # poucas leituras: pode ser coincidência


def test_only_one_of_two_identical_runs_enters_eager(case):
    table, ssf, scout, tag = case
    ssf.write_text("\n".join(ssf.read_text().splitlines()[:2] + [f"IND1\thalf\tds\t{R[5]}"]) + "\n")
    scout.records[R[5]] = record(R[5], "IND1", fastq_md5="md5" + R[0])
    res = run_case(case)
    assert [r["Library_ID"] for r in res.eager] == [R[0]]
    assert res.excluded[0]["reason"] == f"same reads as {R[0]}"
    assert sum(v["field"] == "duplicates" for v in res.review) == 2


@pytest.mark.parametrize("declared, link, guess, status, ids, review", [
    (["A"], Link("r", "A", "linked", "exact"), {"A"}, "declared", ["A"], False),
    (["A"], Link("r"), {"A"}, "declared", ["A"], False),
    (["A"], Link("r", "B", "linked", "exact"), {"A"}, "conflict", [], True),
    (["A"], Link("r", status="conflict", reason="x"), {"A"}, "declared", ["A"], True),
    (["A", "B"], Link("r", "B", "linked", "exact"), {"A", "B"}, "declared", ["A", "B"], False),
    (["A1"], Link("r", "A", "linked", "exact"), {"A"}, "linked", ["A"], True),
    (["A1"], Link("r", "B", "linked", "exact"), {"A"}, "conflict", [], True),
    (["A1"], Link("r"), {"A"}, "linked", ["A"], True),
    (["Z"], Link("r"), set(), "not_in_table", [], True),
    ([], Link("r", "A", "linked", "exact"), set(), "linked", ["A"], False),
    ([], Link("r", "A", "suggested", "llm"), set(), "suggested", [], True),
])
def test_combine_link(declared, link, guess, status, ids, review):
    got = combine_link("r", declared, link, {"A", "B"}, guess)
    assert (got.status, got.individuals, got.review) == (status, ids, review)


# ---------------- estudos só como contagem ---------------------

def test_aggregate_only_study_leaks_into_no_file(case, tmp_path):
    res = run_case(case, aggregate_only=["PRJEB2"])
    out = write_joint(tmp_path / "out", res, SCHEMA)
    files = [f for f in out.rglob("*") if f.is_file()]
    assert len(files) > 12
    for f in files:
        text = f.read_text()
        assert "HID9" not in text and R[4] not in text, f
    assert rows_of(out / "aggregate_counts.tsv") == [
        {"study_accession": "PRJEB2", "level": "R0", "eager_role": "raw", "runs": "1"}]
    assert res.summary["individuals"] == 3


def test_aggregate_only_removes_every_candidate_of_a_disputed_run(case):
    case[2].records[R[3]]["study_accession"] = "PRJEB2"       # disputado entre IND1 e IND2
    res = run_case(case, aggregate_only=["PRJEB2"])
    assert {r["Poseidon_ID"] for r in res.rows} == {"IND3"}
    assert res.summary["aggregate_only"]["other_runs_removed"] == 3


def test_aggregate_only_stops_when_the_study_is_unknown(case):
    case[2].records[R[4]]["study_accession"] = ""
    with pytest.raises(ValueError, match="is not known"):
        run_case(case, aggregate_only=["PRJEB1"])


def test_aggregate_only_stops_on_a_study_that_matches_nothing(case):
    with pytest.raises(ValueError, match="no run belongs"):
        run_case(case, aggregate_only=["PRJEB777"])


def test_second_pass_reuses_the_first(case, tmp_path):
    """Runs que a rede não entregou são tentados de novo; os já decididos não são relidos."""

    table, ssf, scout, tag = case
    opened = []

    def flaky(path, **kw):
        opened.append(Path(path).name)
        if R[2] in path and len(opened) < 6:
            raise ConnectionError("refused")
        return tag(path, **kw)

    first = write_joint(tmp_path / "a", run_case((table, ssf, scout, flaky)), SCHEMA)
    assert json.loads((first / "summary.json").read_text())["read_errors"] == 1
    opened.extend(["x"] * 10)
    n = len(opened)
    calls = first / "runs" / "rawness_calls.tsv"
    res = run_case((table, ssf, scout, flaky), prior=[calls], details=read_details([first / "runs" / "details.tsv"]))
    assert opened[n:] == [f"{R[2]}.fastq.gz"]
    assert res.summary["read_errors"] == 0 and res.summary["roles"] == {"raw": 4, "export": 1}
    assert {d["run_accession"] for d in res.details} == set(R[:5])


# ---------------- entradas e comando ---------------------------

def test_run_list_formats(tmp_path):
    f = tmp_path / "r.txt"
    f.write_text(f"{R[0]}\n\n{R[1]}\n")
    assert list(read_run_list(f)) == R[:2]
    f.write_text(f"poseidon_IDs\trun_accession\nA\t{R[0]}\nB\t{R[0]}\n")
    with pytest.raises(ValueError, match="different individuals"):
        read_run_list(f)


def test_fastq_outside_the_run_list_is_refused(case):
    with pytest.raises(ValueError, match="not in the run list"):
        run_case(case, files=[f"{R[6]}_1.fastq.gz"])


def test_command_writes_everything_and_refuses_a_used_folder(case, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(cli, "ArchiveScout", lambda **kw: case[2])
    monkeypatch.setattr(cli, "run_joint", lambda *a, **kw: run_joint(*a, **kw, tag=case[3]))
    args = ["curate", "--table", str(case[0]), "--runs", str(case[1]), "--out", str(tmp_path / "o")]
    assert cli.main(args) == 0
    got = json.loads((tmp_path / "o" / "summary.json").read_text())
    assert got["runs"] == 5 and got["cost"]["read_bytes"] == 500 and got["cost"]["llm"] is None
    assert set(RUN_FIELDS) <= set(rows_of(tmp_path / "o" / "joint.tsv")[0])
    assert cli.main(args) == 1 and "is not an empty folder" in capsys.readouterr().err


def test_llamacpp_backend(tmp_path, monkeypatch):
    monkeypatch.setenv("LLAMACPP_MODEL", "m1")
    monkeypatch.delenv("LLM_TIMEOUT_S", raising=False)
    llm = LLM(backend="llamacpp", cache_dir=tmp_path, min_interval=0)
    seen = []

    def post(url, headers, body):
        seen.append((url, body))
        return {"choices": [{"message": {"content": '{"a": 1}'}}], "usage": {"prompt_tokens": 7, "completion_tokens": 3}}

    monkeypatch.setattr(llm, "_post", post)
    assert llm.complete_json("p", "s") == {"a": 1} and llm.timeout == 1800
    assert seen[0][0].endswith("/v1/chat/completions") and seen[0][1]["seed"] == 42 and llm.stats["tokens"] == 10

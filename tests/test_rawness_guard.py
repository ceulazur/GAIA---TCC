"""Testes de gaia.rawness.guard (bloqueio pré-eager)."""

import json
from pathlib import Path

import pytest

from gaia.rawness.guard import (
    EAGER_COLUMNS,
    check_eager_input,
    filter_eager_rows,
    read_eager_tsv,
    write_report,
)
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.tags import RawnessCall, eager_role, tags_for


def mk(run, level, extra=(), individual="", path=""):
    tags = tags_for(level, extra=extra)
    return RawnessCall(run_accession=run, level=level, tags=tags, eager_role=eager_role(level, tags),
                       evidence_source="rawaudit_head", evidence_rank=3, individual=individual,
                       path=path)


@pytest.fixture
def reg():
    r = RawnessRegistry()
    r.add(mk("ERR1000001", "R0", individual="IND1"))
    r.add(mk("ERR1000002", "R3", individual="IND1"))
    r.add(mk("ERR1000003", "R2", individual="IND2"))
    r.add(mk("ERR1000004", "R4"))
    r.add(mk("ERR1000005", "R0", extra=("PMD_SELECTED",)))
    r.add(mk("ERR1000006", "R?"))
    r.add(mk("ERR1000007", "R0", individual="IND3"))
    return r


def row(sample, lib, r1="NA", r2="NA", bam="NA"):
    d = {c: "NA" for c in EAGER_COLUMNS}
    d.update(Sample_Name=sample, Library_ID=lib, Lane="1", Colour_Chemistry="4", SeqType="SE",
             Organism="hs", Strandedness="double", UDG_Treatment="none", R1=r1, R2=r2, BAM=bam)
    return d


def fq(ind, run, mate=None):
    return f"/raw/{ind}__{run}{'_' + mate if mate else ''}.fastq.gz"


def codes(rep, severity=None):
    return [i.code for i in rep.issues if severity is None or i.severity == severity]


def test_clean_raw_passes(reg):
    rows = [row("S1", "L1", fq("IND1", "ERR1000001", "1"), fq("IND1", "ERR1000001", "2")),
            row("S2", "L2", fq("IND2", "ERR1000003"))]
    rep = check_eager_input(rows, reg)
    assert rep.passed
    assert rep.issues == []
    g = rep.inputs[0]
    assert (g.row, g.kind, g.run_accession, g.level, g.role) == (2, "fastq", "ERR1000001", "R0", "raw")
    assert len(g.files) == 2
    assert rep.policy == {"allow_exports": False, "strict": False}


def test_G1_mixed_raw_and_export(reg):
    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S1", "L2", fq("IND1", "ERR1000002"))]
    rep = check_eager_input(rows, reg)
    assert not rep.passed
    assert codes(rep, "ERROR") == ["G1_MIXED_RAW_AND_EXPORT"]
    g1 = rep.issues[0]
    assert g1.sample == "S1" and len(g1.inputs) == 2
    assert "ERR1000002" in g1.inputs[0]     # exportações listadas primeiro


def test_bam_column_counts_as_export(reg):
    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S1", "L2", bam="/bams/S1.L2.bam")]
    rep = check_eager_input(rows, reg)
    assert not rep.passed
    assert "G1_MIXED_RAW_AND_EXPORT" in codes(rep)
    bam = rep.inputs[1]
    assert bam.kind == "bam" and bam.role == "export" and "BAM_INPUT" in bam.tags
    assert bam.files == ["/bams/S1.L2.bam"]


def test_G2_export_only_error_vs_allow_exports(reg):
    rows = [row("S4", "L1", fq("X", "ERR1000004")), row("S4", "L2", fq("X", "ERR1000002"))]
    rep = check_eager_input(rows, reg)
    assert not rep.passed
    assert codes(rep) == ["G2_EXPORT_ONLY"]
    assert rep.issues[0].severity == "ERROR"
    rep = check_eager_input(rows, reg, allow_exports=True)
    assert rep.passed
    assert [(i.code, i.severity) for i in rep.issues] == [("G2_EXPORT_ONLY", "WARNING")]


def test_G3_blocked(reg):
    rep = check_eager_input([row("S5", "L1", fq("X", "ERR1000005"))], reg)
    assert not rep.passed
    assert codes(rep) == ["G3_BLOCKED_INPUT"]
    assert "PMD_SELECTED" in rep.issues[0].message


def test_G4_unaudited_warning_vs_strict(reg):
    rows = [row("S6", "L1", fq("X", "ERR7777777"))]
    rep = check_eager_input(rows, reg)
    assert rep.passed
    assert [(i.code, i.severity) for i in rep.issues] == [("G4_UNAUDITED_INPUT", "WARNING")]
    assert rep.inputs[0].role == "unaudited" and rep.inputs[0].run_accession == "ERR7777777"
    rep = check_eager_input(rows, reg, strict=True)
    assert not rep.passed
    assert [(i.code, i.severity) for i in rep.issues] == [("G4_UNAUDITED_INPUT", "ERROR")]


def test_G5_undetermined_warning_vs_strict(reg):
    rows = [row("S7", "L1", fq("X", "ERR1000006"))]
    rep = check_eager_input(rows, reg)
    assert rep.passed and codes(rep, "WARNING") == ["G5_UNDETERMINED_INPUT"]
    assert not check_eager_input(rows, reg, strict=True).passed


@pytest.mark.parametrize("run,code", [("ERR1000006", "G5_UNDETERMINED_INPUT"), ("ERR7777777", "G4_UNAUDITED_INPUT")])
def test_unclassified_file_beside_raw_reads_stops(reg, run, code):
    """Sem classificação, o arquivo pode ser uma exportação (caso real: Lindo 2016, indivíduo 300)."""

    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S1", "L2", fq("IND1", run))]
    rep = check_eager_input(rows, reg)
    assert not rep.passed and codes(rep, "ERROR") == [code]
    assert "may be a mapped export" in rep.issues[0].message
    assert not check_eager_input(rows, reg, allow_exports=True).passed
    # Em outra amostra, o mesmo arquivo não é fundido com leituras brutas: só aviso.
    rows[1]["Sample_Name"] = "S2"
    rep = check_eager_input(rows, reg)
    assert rep.passed and codes(rep, "WARNING") == [code]


@pytest.mark.parametrize("allow", [False, True])
@pytest.mark.parametrize("run,code", [("ERR1000006", "G5_UNDETERMINED_INPUT"), ("ERR7777777", "G4_UNAUDITED_INPUT")])
def test_unclassified_file_beside_export_stops(reg, run, code, allow):
    """Um arquivo sem classificação não pode transformar o bloqueio G2 em aviso."""

    rows = [row("S1", "L1", fq("IND1", "ERR1000002")), row("S1", "L2", fq("IND1", run))]
    rep = check_eager_input(rows, reg, allow_exports=allow)
    assert not rep.passed and codes(rep, "ERROR") == [code]
    assert "may be raw reads" in rep.issues[0].message


def test_G6_duplicate_file(reg):
    f = fq("IND1", "ERR1000001")
    rep = check_eager_input([row("S1", "L1", f), row("S9", "L9", f)], reg)
    assert not rep.passed
    assert codes(rep) == ["G6_DUPLICATE_RUN"]
    assert "listed 2 times" in rep.issues[0].message


def test_G7_mixed_raw_levels(reg):
    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S1", "L2", fq("IND2", "ERR1000003"))]
    rep = check_eager_input(rows, reg)
    assert rep.passed
    assert [(i.code, i.severity) for i in rep.issues] == [("G7_MIXED_RAW_LEVELS", "WARNING")]


def test_G8_split_individual(reg):
    # IND1: bruto em S1, exportação em S2 (amostras distintas, sem G1)
    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S2", "L2", fq("IND1", "ERR1000002"))]
    rep = check_eager_input(rows, reg, allow_exports=True)
    assert rep.passed
    g8 = [i for i in rep.issues if i.code == "G8_SPLIT_INDIVIDUAL"]
    assert len(g8) == 1 and g8[0].severity == "WARNING" and g8[0].sample == "S1;S2"
    assert "IND1" in g8[0].message


def test_G8_uses_individuals_map(reg):
    rows = [row("S1", "L1", fq("A", "ERR1000007")), row("S2", "L2", fq("B", "ERR1000004"))]
    rep = check_eager_input(rows, reg, allow_exports=True)
    assert "G8_SPLIT_INDIVIDUAL" not in codes(rep)
    rep = check_eager_input(rows, reg, allow_exports=True,
                            individuals={"ERR1000007": "P1", "ERR1000004": "P1"})
    assert "G8_SPLIT_INDIVIDUAL" in codes(rep)


def test_lookup_by_path_takes_precedence(reg):
    reg.add(mk("ERR1000008", "R3", path="/raw/custom_name.fastq.gz"))
    rep = check_eager_input([row("S1", "L1", "/somewhere/custom_name.fastq.gz")], reg)
    assert rep.inputs[0].role == "export" and rep.inputs[0].run_accession == "ERR1000008"


def test_write_report_and_json(reg, tmp_path):
    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S1", "L2", fq("IND1", "ERR1000002")),
            row("S6", "L1", fq("X", "ERR7777777"))]
    rep = check_eager_input(rows, reg)
    paths = write_report(rep, tmp_path / "guard")
    assert set(paths) == {"json", "tsv", "issues", "md"}
    for p in paths.values():
        assert (tmp_path / "guard").joinpath(p.split("/")[-1]).exists()
    data = json.loads(Path(paths["json"]).read_text())
    assert data["passed"] is False and len(data["inputs"]) == 3
    assert {i["code"] for i in data["issues"]} == {"G1_MIXED_RAW_AND_EXPORT", "G4_UNAUDITED_INPUT"}
    tsv = Path(paths["tsv"]).read_text().splitlines()
    assert tsv[0].split("\t")[:3] == ["row", "sample", "library"] and len(tsv) == 4
    assert len(Path(paths["issues"]).read_text().splitlines()) == 3
    md = Path(paths["md"]).read_text()
    assert "**Result: STOP**" in md and "## Errors" in md and "## Warnings" in md


def test_filter_eager_rows(reg):
    rows = [row("S1", "L1", fq("IND1", "ERR1000001")), row("S1", "L2", fq("IND1", "ERR1000002")),
            row("S2", "L3", fq("IND2", "ERR1000003")), row("S5", "L4", fq("X", "ERR1000005"))]
    rep = check_eager_input(rows, reg)
    kept = filter_eager_rows(rows, rep)
    assert [r["Library_ID"] for r in kept] == ["L1", "L3"]
    both = filter_eager_rows(rows, rep, keep_roles=("raw", "export"))
    assert [r["Library_ID"] for r in both] == ["L1", "L2", "L3"]


def test_read_eager_tsv(tmp_path):
    p = tmp_path / "e.tsv"
    p.write_text("\t".join(EAGER_COLUMNS) + "\n" + "\t".join(row("S1", "L1", "a.fq").values()) + "\n")
    rows = read_eager_tsv(p)
    assert rows[0]["Sample_Name"] == "S1"
    bad = tmp_path / "bad.tsv"
    bad.write_text("Sample_Name\tR1\nS1\ta.fq\n")
    with pytest.raises(ValueError, match="Library_ID"):
        read_eager_tsv(bad)
    empty = tmp_path / "empty.tsv"
    empty.write_text("\t".join(EAGER_COLUMNS) + "\n")
    assert read_eager_tsv(empty) == []

"""Testes de gaia.rawness.linker com nomes reais do ENA (pacotes Minotaur e AADR)."""

import csv

import pandas as pd
import pytest

from gaia.rawness import cli
from gaia.rawness.agent import RawnessAuditorAgent
from gaia.rawness.cli import main
from gaia.rawness.guard import EAGER_COLUMNS
from gaia.rawness.linker import Individual, Linker, read_individuals, read_links, write_links
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.scout import ArchiveScout
from gaia.rawness.tags import RawnessCall

from test_rawness_scout import BAM, Net


def rec(alias="", library="", files="", run="ERR1000001", study="PRJEB1", sample=""):
    return {"run_accession": run, "sample_alias": alias, "library_name": library, "study_accession": study,
            "submitted_file_names": files, "sample_accession": sample}


def link(ids, **kw):
    return Linker([i if isinstance(i, Individual) else Individual(i) for i in ids]).link_one(rec(**kw))


@pytest.mark.parametrize("ids,names,method", [
    (["VK1", "VK10"], dict(alias="VK1"), "exact"),
    (["PAPV_114.SG"], dict(alias="PAPV114"), "normalized"),
    (["I0231"], dict(alias="I0231.MT", files="I0231.MT.bam"), "embedded"),
    (["BER001"], dict(alias="utigBER001", library="unspecified"), "embedded"),
    (["Ash128"], dict(alias="4", library="Ash128_all"), "embedded"),
    (["19651.SG"], dict(alias="BigBar", files="19651_final.bam;19651_final.bam.bai"), "embedded"),
    (["IRN26"], dict(alias="IRN26R"), "embedded"),
    (["KK1_udg"], dict(alias="Kotias - KK1", library="KK1"), "variant"),
    (["B-03.SG"], dict(alias="B_3.Run1.AR.sort.hg19.dedup.bam"), "variant"),
])
def test_real_naming_styles_are_linked(ids, names, method):
    ln = link(ids, **names)
    assert (ln.status, ln.individual, ln.method) == ("linked", ids[0], method)
    assert ln.needs_review is (method != "exact")


@pytest.mark.parametrize("ids,names", [
    (["VK1"], dict(alias="VK10")), (["VK10"], dict(alias="VK1")),
    (["IRN02", "IRN2"], dict(alias="IRN2GC61")),             # outro código, não IRN2
    (["DUN001.B"], dict(alias="DUN001.A")),                  # outra amostra
    (["IRN01"], dict(alias="IRNS01")), (["B-03"], dict(alias="AB_3")),
    (["125"], dict(alias="1250", files="S_1251.bam")), (["I1"], dict()),
])
def test_other_individuals_are_not_linked(ids, names):
    assert link(ids, **names).status == "unlinked"


def test_identical_alias_with_another_file_is_a_conflict():
    """PRJEB47891: o alias I13890 guarda o arquivo de I13891."""

    names = dict(alias="I13890", library="ERS8208221", files="I13891.bam")
    ln = link(["I13890", "I13891"], **names)
    assert (ln.status, ln.individual, ln.candidates) == ("conflict", "", ["I13890", "I13891"])
    assert link(["I13890"], **names).status == "conflict"    # mesmo sem I13891 na tabela


def test_shared_name_is_ambiguous():
    """O AADR lista Sumidouro6 e Sumidouro6_d para a mesma pessoa (mesmo individual_id)."""

    two = [Individual("Sumidouro6.SG", ("Sumidouro6",)), Individual("Sumidouro6_d.SG", ("Sumidouro6",))]
    ln = link(two, alias="Sumidouro6", files="Sumidouro6_final.bam")
    assert (ln.status, ln.individual, ln.candidates) == ("ambiguous", "", ["Sumidouro6.SG", "Sumidouro6_d.SG"])


def test_short_ids_are_only_matched_whole():
    assert link(["S1"], alias="S1").status == "linked"
    assert link(["S1"], alias="lane.S1.L001").status == "unlinked"


def test_study_restricts_the_individual():
    ind = Individual("B-03", studies=frozenset({"PRJEB2"}))
    assert link([ind], alias="B-03").status == "unlinked"
    assert link([ind], alias="B-03", study="PRJEB2").status == "linked"


def test_one_sample_cannot_be_two_individuals():
    links = Linker([Individual("I1"), Individual("I2")]).link(
        [rec("I1", run="ERR1000001", sample="S"), rec("I2", run="ERR1000002", sample="S")])
    assert {ln.status for ln in links} == {"conflict"} and not any(ln.individual for ln in links)


class Model:
    def __init__(self, reply):
        self.reply, self.prompts = reply, []

    def complete_json(self, prompt, system=""):
        self.prompts.append(prompt)
        return self.reply


@pytest.mark.parametrize("reply,status", [
    ({"items": [{"n": 1, "individual": "IRN01"}]}, "suggested"),
    ({"items": [{"n": 1, "individual": None}]}, "unlinked"),
    ({"items": [{"n": 1, "individual": "IRN77"}]}, "unlinked"),       # inventado
    ({"items": [{"n": 9, "individual": "IRN01"}, "x"]}, "unlinked"),
    (None, "unlinked"), ("x", "unlinked"),
])
def test_model_only_suggests_candidates(tmp_path, reply, status):
    people = [Individual("IRN01"), Individual("IRN02")]
    links = Linker(people, llm=Model(reply)).link([rec("IRNS01")])
    assert links[0].status == status and links[0].needs_review
    write_links(links, tmp_path / "l.tsv")
    assert read_links(tmp_path / "l.tsv") == {}               # sugestão nunca é ligação


def test_model_is_not_asked_about_linked_runs():
    m = Model(None)
    Linker([Individual("I1")], llm=m).link([rec("I1")])
    assert m.prompts == []


def test_model_is_not_asked_to_settle_a_conflict():
    m = Model({"items": [{"n": 1, "individual": "I13890"}]})
    ln = Linker([Individual("I13890"), Individual("I13891")], llm=m).link([rec("I13890", files="I13891.bam")])[0]
    assert m.prompts == [] and (ln.status, ln.individual) == ("conflict", "")


def test_model_outage_keeps_the_rule_links():
    class Down:
        def complete_json(self, *a):
            raise RuntimeError("down")

    linker = Linker([Individual("IRN01"), Individual("IRN02")], llm=Down())
    links = linker.link([rec("IRN01"), rec("IRNS02")])
    assert [ln.status for ln in links] == ["linked", "unlinked"] and linker.llm_errors


def test_read_individuals(tmp_path):
    p = tmp_path / "a.janno"
    p.write_text("Poseidon_ID\tAlternative_IDs\tstudy_accession\nX1\tGrave 4;n/a\tPRJEB1\nX1\tX-one\tPRJEB2\nX2\tn/a\tn/a\n")
    a, b = read_individuals(p)
    assert (a.id, a.aliases, a.studies) == ("X1", ("Grave 4", "X-one"), frozenset({"PRJEB1", "PRJEB2"}))
    assert (b.id, b.studies) == ("X2", frozenset())
    with pytest.raises(ValueError):
        read_individuals(p, id_column="nope")


def test_cli_link_looks_runs_up(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "ArchiveScout",
                        lambda **kw: ArchiveScout(cache_dir=tmp_path / "c", post=Net(), sleep=lambda s: None))
    (tmp_path / "t.tsv").write_text("individual\nS1.rmdup\nS2\n")
    (tmp_path / "r.txt").write_text(f"{BAM}\n")
    out = tmp_path / "links.tsv"
    assert main(["link", "--table", str(tmp_path / "t.tsv"), "--runs", str(tmp_path / "r.txt"), "--out", str(out)]) == 0
    row = next(csv.DictReader(open(out), delimiter="\t"))
    assert (row["individual"], row["sources"], row["method"]) == ("S1.rmdup", "file", "exact")
    assert read_links(out) == {BAM: "S1.rmdup"}


@pytest.mark.parametrize("status,warned", [("linked", True), ("suggested", False)])
def test_guard_uses_links_but_not_suggestions(tmp_path, status, warned):
    """Ligados ao mesmo indivíduo, bruto e exportação em dois Sample_Name disparam G8."""

    calls = tmp_path / "calls.tsv"
    cli.write_calls([RawnessCall(run_accession=r, level=lv, eager_role=role, tags=[], evidence_source="rawaudit_head",
                                 evidence_rank=3) for r, lv, role in (("ERR1000001", "R0", "raw"), ("ERR1000002", "R3", "export"))], calls)
    (tmp_path / "links.tsv").write_text(
        f"run_accession\tindividual\tstatus\nERR1000001\tP\tlinked\nERR1000002\tP\t{status}\n")
    row = {c: "NA" for c in EAGER_COLUMNS}
    with open(tmp_path / "e.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, EAGER_COLUMNS, delimiter="\t")
        w.writeheader()
        for n in "12":
            w.writerow({**row, "Sample_Name": "S" + n, "Library_ID": n, "R1": f"x{n}__ERR100000{n}.fastq.gz"})
    assert main(["guard", "--eager-tsv", str(tmp_path / "e.tsv"), "--calls", str(calls), "--allow-exports",
                 "--individuals", str(tmp_path / "links.tsv"), "--outdir", str(tmp_path / "g")]) == 0
    assert ("G8_SPLIT_INDIVIDUAL" in (tmp_path / "g" / "rawness_guard_issues.tsv").read_text()) is warned


def test_study_runs(tmp_path):
    s = ArchiveScout(cache_dir=tmp_path, post=lambda u, p: b"run_accession\nERR1000002\nERR1000001\n", sleep=lambda x: None)
    assert s.study_runs("PRJEB1") == ["ERR1000001", "ERR1000002"]
    with pytest.raises(ValueError):
        s.study_runs("x; rm")
    bad = ArchiveScout(cache_dir=tmp_path, post=lambda u, p: b"<html>", sleep=lambda x: None)
    with pytest.raises(RuntimeError):
        bad.study_runs("PRJEB1")


def test_agent_uses_links_when_the_table_has_no_runs():
    reg = RawnessRegistry()
    for run, level, role in (("ERR1000001", "R0", "raw"), ("ERR1000002", "R3", "export")):
        reg.add(RawnessCall(run_accession=run, level=level, eager_role=role, tags=[], evidence_source="rawaudit_head", evidence_rank=3))
    df = pd.DataFrame({"ID": ["X", "Y"]})
    out, *_ = RawnessAuditorAgent(reg, links={"ERR1000001": "X", "ERR1000002": "X"}).annotate(df, id_column="ID")
    assert out["Eager_Role"].tolist() == ["mixed", ""]
    assert out.loc[0, "Rawness_Evidence"].endswith("linked_by_name=ERR1000001,ERR1000002")

"""Testes de gaia.rawness.planner, dos limiares em arquivo e dos comandos scout/plan."""

import csv
import json

import pytest

from gaia.rawness import cli, planner as P
from gaia.rawness.cli import main
from gaia.rawness.planner import Planner, Target, settle_from_archive, targets_from_files
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.rules import DEFAULT_RULES, classify, load_rules
from gaia.rawness.scout import ArchiveScout
from gaia.rawness.tags import RawnessCall

from test_rawness_scan import make_records, write_fastq
from test_rawness_scout import BAM, FQ, Net, ena_tsv, sra_xml


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def make_scout(tmp_path, net=None):
    return ArchiveScout(cache_dir=tmp_path / "c", post=net or Net(), sleep=lambda s: None)


def fastq(tmp_path, run, mate="1", n=600):
    return write_fastq(tmp_path / f"IND1__{run}_{mate}.fastq.gz", make_records(n=n), gz=True)


def rec(**kw):
    return {"run_accession": BAM, "meta_submitted_bam": "True", "sra_aligned_share": "1.000000", **kw}


# ---------------- regra do arquivo -----------------------------

def test_archive_settles_only_fully_aligned_bam():
    c = settle_from_archive(rec())
    assert (c.level, c.eager_role, c.evidence_source, c.evidence_rank) == ("R3", "export", "archive_records", 3)


@pytest.mark.parametrize("change", [
    {"meta_submitted_bam": "False"}, {"sra_aligned_share": ""}, {"sra_aligned_share": "0.97"},
    {"sra_aligned_share": "1.5"}, {"sra_aligned_share": "x"},
])
def test_archive_leaves_the_rest_open(change):
    assert settle_from_archive(rec(**change)) is None


# ---------------- escalada -------------------------------------

def test_strong_prior_costs_nothing(tmp_path):
    reg = RawnessRegistry()
    reg.add(RawnessCall(run_accession=BAM, level="R4", eager_role="export", tags=["X"],
                        evidence_source="pilot_v0_full", evidence_rank=4))
    net = Net()
    calls, plan = Planner(reg, make_scout(tmp_path, net)).run([Target(BAM, ["/nowhere/a.fastq.gz"])])
    assert net.log == [] and plan[0].tiers == ["prior"] and plan[0].bytes_read == 0
    assert calls[0].level == "R4" and calls[0].path == "/nowhere/a.fastq.gz"


def test_archive_export_is_settled_without_opening_the_file(tmp_path):
    calls, plan = Planner(scout=make_scout(tmp_path)).run([Target(BAM, ["/nowhere/a.fastq.gz"])])
    assert plan[0].tiers == ["tier0"] and plan[0].settled and calls[0].eager_role == "export"


def test_submitted_fastq_is_never_called_raw_from_the_archive(tmp_path):
    calls, plan = Planner(scout=make_scout(tmp_path), max_tier=0).run([Target(FQ, ["/nowhere/a.fastq.gz"])])
    assert not plan[0].settled and plan[0].next_step == "read_head"
    assert calls[0].eager_role == "undetermined"


def test_head_scan_settles_and_covers_both_mates(tmp_path):
    fs = [str(fastq(tmp_path, FQ, m)) for m in "12"]
    seen = []

    def spy(src, **kw):
        seen.append(src)
        return P.tag_file(src, **kw)

    calls, plan = Planner(scout=make_scout(tmp_path), tag=spy).run(targets_from_files(fs))
    assert plan[0].tiers == ["tier0", "tier2"] and plan[0].level == "R0" and plan[0].bytes_read > 0
    assert seen == fs[:1]                                        # o segundo mate não foi lido
    assert [(c.path, c.mate, c.level) for c in calls] == [(fs[0], "1", "R0"), (fs[1], "2", "R0")]


def test_unreadable_file_is_reported_not_guessed(tmp_path):
    calls, plan = Planner().run([Target(FQ, [str(tmp_path / "missing.fastq.gz")])])
    assert plan[0].next_step == "check_file" and "FileNotFoundError" in plan[0].error
    assert calls[0].eager_role == "undetermined"


def test_archive_outage_falls_through_to_the_reads(tmp_path):
    net = Net(script=lambda *a: OSError("down"))
    _, plan = Planner(scout=make_scout(tmp_path, net)).run([Target(FQ, [str(fastq(tmp_path, FQ))])])
    assert plan[0].level == "R0" and "error" in plan[0].archive_status


def test_no_fastq_recommends_the_submitted_bam(tmp_path):
    net = Net(script=lambda s, r, n: ena_tsv(FQ).replace(
        f"ftp.sra.ebi.ac.uk/vol1/fastq/{FQ}.fastq.gz".encode(), b"") if s == "ena" else None)
    _, plan = Planner(scout=make_scout(tmp_path, net)).run([Target(FQ)])
    assert plan[0].next_step == "read_submitted_bam"


# ---------------- limiares -------------------------------------

def test_rules_file_must_change_version(tmp_path):
    r = json.loads(DEFAULT_RULES.read_text())
    r["classify"]["min_reads"] = 5
    f = tmp_path / "r.json"
    f.write_text(json.dumps(r))
    with pytest.raises(ValueError, match="version"):
        load_rules(f)
    r["version"] = "v1-test"
    f.write_text(json.dumps(r))
    st = {"reads": 10, "min_len": 50, "max_len": 50}
    assert classify(st, {50: 10}, {70: 10})["rules_version"] == "v1"
    assert classify(st, {50: 10}, {70: 10}, rules=load_rules(f))["rules_version"] == "v1-test"


@pytest.mark.parametrize("edit", [
    lambda r: r["classify"].pop("min_reads"), lambda r: r["classify"].update(typo=1),
    lambda r: r["classify"].update(min_reads="many"), lambda r: r.pop("archive"), lambda r: r.pop("version"),
])
def test_malformed_rules_are_refused(tmp_path, edit):
    r = json.loads(DEFAULT_RULES.read_text())
    edit(r)
    (tmp_path / "r.json").write_text(json.dumps(r))
    with pytest.raises(ValueError):
        load_rules(tmp_path / "r.json")


# ---------------- CLI ------------------------------------------

def test_cli_plan_output_feeds_tag_as_prior(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "ArchiveScout", lambda **kw: make_scout(tmp_path))
    (tmp_path / "runs.txt").write_text(f"{BAM}\n{FQ}\n")
    out, plan, recs = (tmp_path / n for n in ("calls.tsv", "plan.tsv", "recs.tsv"))
    assert main(["plan", "--runs", str(tmp_path / "runs.txt"), "--max-tier", "0", "--settled-only",
                 "--out", str(out), "--plan-out", str(plan), "--records-out", str(recs)]) == 0
    assert [r["run_accession"] for r in rows(out)] == [BAM]
    assert [r["settled"] for r in rows(plan)] == ["True", "False"]
    tags = tmp_path / "tags.tsv"
    fq = fastq(tmp_path, FQ)
    assert main(["tag", "--out", str(tags), "--prior", str(out), "--tier0", str(recs),
                 str(tmp_path / f"I__{BAM}.fastq.gz"), str(fq)]) == 0      # o primeiro não existe
    assert [(r["level"], r["evidence_source"]) for r in rows(tags)] == [
        ("R3", "archive_records"), ("R0", "gaia_head_scan")]


def test_cli_scout_writes_records(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "ArchiveScout", lambda **kw: make_scout(tmp_path))
    out = tmp_path / "r.tsv"
    assert main(["scout", BAM, "--out", str(out)]) == 0
    assert rows(out)[0]["run_accession"] == BAM


def test_paired_bam_uses_two_reads_per_spot(tmp_path):
    ena = ena_tsv(BAM).replace(b"SINGLE", b"PAIRED")
    for aligned, settled in ((2000, True), (1000, False)):
        net = Net(script=lambda s, r, n, a=aligned: ena if s == "ena" else sra_xml(BAM, aligned=a, layout="PAIRED"))
        s = ArchiveScout(cache_dir=tmp_path / str(aligned), post=net, sleep=lambda x: None)
        _, plan = Planner(scout=s, max_tier=0).run([Target(BAM)])
        assert plan[0].settled is settled

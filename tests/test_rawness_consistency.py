"""Testes do Consistency Auditor (gaia.rawness.consistency), do agente e do comando ``check``."""

import csv
import gzip
import json

from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from gaia.rawness.agent import CHECK_COLUMNS, ConsistencyAuditorAgent
from gaia.rawness.cli import main
from gaia.rawness.consistency import (
    DEFAULT_CONFIG, Claim, ConsistencyAuditor, check_enrichment, check_layout, check_udg, claims_by_run,
    claims_from_eager, claims_from_record, damage_shape, load_config, norm_capture, norm_layout, norm_udg,
    read_details, summarize,
)
from gaia.rawness.markers import read_targets, sam_markers
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.tags import RawnessCall, eager_role, tags_for

CFG = load_config()
FIXTURE = Path(__file__).parent / "fixtures" / "rawness" / "audited_runs.json.gz"

# Perfis reais: Yaka 19 (sem UDG) e Patterson I16499.MT (UDG parcial). LOW é inventado.
UNTREATED = {"dmg_reads": "12677", "ct_5p1": "0.4381", "ct_5p2": "0.2480", "ct_interior": "0.0230"}
PARTIAL = {"dmg_reads": "10991", "ct_5p1": "0.1068", "ct_5p2": "0.0083", "ct_interior": "0.0008"}
LOW = {"dmg_reads": "40000", "ct_5p1": "0.0040", "ct_5p2": "0.0030", "ct_interior": "0.0020"}


def registry(run="ERR1000001", level="R0", extra=()):
    tags = tags_for(level, extra=extra)
    reg = RawnessRegistry()
    reg.add(RawnessCall(run_accession=run, level=level, tags=tags, eager_role=eager_role(level, tags),
                        evidence_source="rawaudit_head", evidence_rank=3))
    return reg


# ---- vocabulário

@pytest.mark.parametrize("value,want", [
    ("minus", "none"), ("half", "half"), ("ds.half,ds.half", "half"), ("ss.minus", "none"), ("Plus", "full"),
    ("ds.half,ds.minus", "mixed"), ("ss.USER", ""), ("ds.half,ss.USER", ""), ("", ""), (None, ""),
    (float("nan"), ""),
])
def test_norm_udg(value, want):
    assert norm_udg(value) == want


@pytest.mark.parametrize("value,want", [
    ("WGS", "shotgun"), ("Shotgun.diploid", "shotgun"), ("1240K", "1240k"), ("1240k,Twist1.4M", "1240k"),
    ("TwistAncientDNA", "1240k"), ("Targeted-Capture", "capture"), ("OtherCapture", "capture"),
    ("1240k,Shotgun", "mixed"), ("OTHER", ""), ("ReferenceGenome", ""),
])
def test_norm_capture(value, want):
    assert norm_capture(value) == want


def test_norm_layout():
    assert [norm_layout(v) for v in ("PAIRED", "SE", "PE", "?")] == ["paired", "single", "paired", ""]


# ---- UDG

@pytest.mark.parametrize("label,row,verdict,observed", [
    ("none", UNTREATED, "consistent", "untreated"),
    ("half", UNTREATED, "conflict", "untreated"),
    ("full", UNTREATED, "conflict", "untreated"),
    ("half", PARTIAL, "consistent", "partial"),
    ("none", PARTIAL, "conflict", "partial"),
    ("full", PARTIAL, "conflict", "partial"),
    ("full", LOW, "consistent", "low"),
    ("half", LOW, "undecided", "low"),
    ("none", LOW, "undecided", "low"),
    ("mixed", PARTIAL, "undecided", "partial"),
])
def test_udg(label, row, verdict, observed):
    assert check_udg(label, row, CFG)[:2] == (verdict, observed)


def test_udg_abstains_without_enough_reads():
    few = {**UNTREATED, "dmg_reads": "150"}
    assert check_udg("half", few, CFG)[0::2] == ("undecided", "too_few_mapped_reads")
    assert check_udg("half", {}, CFG)[2] == "too_few_mapped_reads"
    # A mesma razão, com 20 vezes menos leituras, deixa de ser significativa.
    small = {"dmg_reads": "600", "ct_5p1": "0.10", "ct_5p2": "0.045", "ct_interior": "0.01"}
    assert check_udg("half", small, CFG)[0] == "undecided"
    assert check_udg("half", {**small, "dmg_reads": "60000"}, CFG)[0] == "conflict"


def test_masked_ends_are_not_read_as_full_udg():
    zero = {"dmg_reads": "13420", "ct_5p1": "0.0", "ct_5p2": "0.0", "ct_interior": "0.0"}
    for label in ("none", "half", "full"):
        assert check_udg(label, zero, CFG)[0::2] == ("undecided", "read_ends_masked")
    assert damage_shape({**PARTIAL, "n_per_read": "4.0"})[1] == "read_ends_masked"


def test_damage_selected_reads_are_not_judged():
    row = {**UNTREATED, "modifiers": "PMD_selected"}
    assert check_udg("half", row, CFG)[0::2] == ("undecided", "damage_selected_reads")


def test_counted_sites_replace_the_estimate():
    row = {"dmg_reads": "60000", "ct_5p1": "0.10", "ct_5p2": "0.045", "ct_interior": "0.01"}
    assert check_udg("half", row, CFG)[0] == "conflict"
    assert check_udg("half", {**row, "ct_5p1_sites": "90", "ct_5p2_sites": "90"}, CFG)[0] == "undecided"


# ---- captura ou shotgun

def on(share, n=5000, mt=0.0):
    return {"on_target_share": str(share), "target_reads": str(n), "mt_share": str(mt)}


@pytest.mark.parametrize("label,row,verdict", [
    ("shotgun", on(0.02), "consistent"), ("shotgun", on(0.24), "conflict"),
    ("1240k", on(0.24), "consistent"), ("1240k", on(0.02), "conflict"),
    ("capture", on(0.24), "consistent"),
    ("capture", on(0.02), "undecided"),          # pode ser exoma
    ("shotgun", on(0.12), "undecided"), ("shotgun", on(0.24, n=60), "undecided"),
    ("shotgun", on(0.24, mt=0.9), "undecided"), ("mixed", on(0.24), "undecided"),
    ("shotgun", {}, "undecided"),
])
def test_enrichment(label, row, verdict):
    assert check_enrichment(label, row, CFG)[0] == verdict


# ---- layout

@pytest.mark.parametrize("label,merged,files,verdict", [
    ("paired", False, 2, "consistent"), ("paired", True, 1, "conflict"), ("paired", False, 1, "conflict"),
    ("paired", False, None, "undecided"), ("single", False, 1, "consistent"), ("single", True, 1, "consistent"),
    ("single", False, 2, "conflict"), ("single", False, None, "undecided"),
])
def test_layout(label, merged, files, verdict):
    assert check_layout(label, merged, files)[0] == verdict


# ---- FASTQ que só tem leituras mapeadas

@pytest.mark.parametrize("level,verdict", [("R0", "consistent"), ("R2", "consistent"), ("R3", "conflict"),
                                           ("R4", "conflict"), ("R1?", "undecided")])
def test_fastq_content(level, verdict):
    rec = {"ERR1000001": {"submitted_format": "FASTQ;FASTQ"}}
    found = ConsistencyAuditor(registry(level=level), records=rec).audit_run("ERR1000001", [])
    assert [(f.check, f.verdict) for f in found] == [("fastq_content", verdict)]


def test_bam_submission_makes_no_fastq_claim():
    assert claims_from_record({"submitted_format": "BAM;BAI"}) == []
    assert claims_from_record({"sra_original_files": "x.fastq.gz"})[0].check == "fastq_content"
    assert claims_from_record({"sra_original_files": "x.bam"}) == []


# ---- auditor

def test_each_source_is_judged_on_its_own():
    """O caso Amjadi: o ENA diz WGS, a tabela diz 1240K e as leituras são de captura."""

    aud = ConsistencyAuditor(details={"ERR1": on(0.24)}, records={"ERR1": {"library_strategy": "WGS"}})
    found = aud.audit({"ERR1": [Claim("enrichment", "1240K", "table", "IRN")]})
    assert {(f.claim_source, f.verdict) for f in found} == {("table", "consistent"), ("archive", "conflict")}
    assert {f.individual for f in found} == {"IRN"}


def test_missing_labels_give_no_finding_and_unknown_ones_are_reported():
    rows = [{"Poseidon_ID": "A", "UDG": "n/a", "Capture_Type": "", "Run_ID": "ERR1000001"},
            {"Poseidon_ID": "B", "UDG": "ss.USER", "Run_ID": "ERR1000002"}]
    found = ConsistencyAuditor().audit(claims_by_run(rows, "Poseidon_ID"))
    assert [(f.individual, f.reason) for f in found] == [("B", "label_not_recognised")]


def test_links_give_runs_to_a_table_without_run_column():
    rows = [{"Poseidon_ID": "A", "UDG": "half"}]
    assert list(claims_by_run(rows, "Poseidon_ID", {"ERR1000009": "A", "ERR1000010": "Z"})) == ["ERR1000009"]


def test_audit_sheet_label_is_used_only_when_no_other():
    aud = ConsistencyAuditor(details={"ERR1": {**PARTIAL, "udg_metadata": "none"}})
    assert [(f.claim_source, f.verdict) for f in aud.audit_run("ERR1", [])] == [("audit_sheet", "conflict")]
    assert [f.claim_source for f in aud.audit_run("ERR1", [Claim("udg", "half", "table")])] == ["table"]


def test_eager_sheet_uses_its_own_file_count():
    rows = [{"Sample_Name": "S", "UDG_Treatment": "none", "SeqType": "SE", "R1": "ERR1000001_1.fastq.gz",
             "R2": "NA", "BAM": "NA"},
            {"Sample_Name": "T", "UDG_Treatment": "half", "SeqType": "PE", "R1": "ERR1000002.fastq.gz",
             "R2": "NA", "BAM": "NA"}]
    rec = {"ERR1000001": {"fastq_ftp": "a_1.fastq.gz;a_2.fastq.gz"}}
    found = ConsistencyAuditor(records=rec).audit(claims_from_eager(rows))
    got = {(f.run_accession, f.claim_source, f.check): f.verdict for f in found}
    assert got["ERR1000001", "eager_sheet", "layout"] == "consistent"
    assert got["ERR1000002", "eager_sheet", "layout"] == "conflict"


def test_real_audited_runs():
    """As 19+83 leituras já auditadas: dois rótulos UDG em conflito (não se sabe se o erro é do rótulo)."""

    runs = json.load(gzip.open(FIXTURE))
    out = {}
    for r in runs:
        label = norm_udg(r["udg"])
        if label:
            row = {**r["markers"], "modifiers": r["expected"]["modifiers"],
                   "n_per_read": int(r["stats"].get("N_bases", 0)) / max(1, int(r["stats"]["reads"]))}
            out[r["tag"]] = check_udg(label, row, CFG)
    assert [t for t, v in out.items() if v[0] == "conflict"] == [
        "Lindo516__SRR5031463", "2022KennettBelize_I3442__ERR7735779"]
    assert sorted(t for t, v in out.items() if v[2] == "read_ends_masked" and "Salazar" in t) == [
        "2023SalazarMachuPicchu_KMA15A1__ERR11518461", "2023SalazarMachuPicchu_MP27__ERR11518499",
        "2023SalazarMachuPicchu_MP84C__ERR11518512"]
    assert sum(v[0] == "consistent" for v in out.values()) >= 40


# ---- limiares

def test_config_changes_need_a_new_version(tmp_path):
    cfg = json.loads(DEFAULT_CONFIG.read_text())
    p = tmp_path / "c.json"
    p.write_text(json.dumps({**cfg, "z": 5}))
    with pytest.raises(ValueError, match="version"):
        load_config(p)
    p.write_text(json.dumps({**cfg, "z": 5, "version": "mine"}))
    assert load_config(p)["z"] == 5
    p.write_text(json.dumps({k: v for k, v in cfg.items() if k != "z"}))
    with pytest.raises(ValueError, match="z"):
        load_config(p)


# ---- marcadores novos

def sam(i, chrom, pos, mapq=37, seq="CAAAAAAAAA", md="10", flag=0):
    return f"R_{i}\t{flag}\t{chrom}\t{pos}\t{mapq}\t{len(seq)}M\t*\t0\t0\t{seq}\t{'I' * len(seq)}\tMD:Z:{md}"


def test_on_target_and_mt_share(tmp_path):
    snp = tmp_path / "sites.snp"
    snp.write_text("rs1 1 0.0 105 A G\nrs2 1 0.0 300 A G\nrs3 23 0.0 50 A G\n")
    bed = tmp_path / "sites.bed"
    bed.write_text("chr1\t104\t105\nchr1\t299\t300\nchrX\t49\t50\n")
    targets = read_targets(snp)
    assert targets == read_targets(bed) == {"1": [105, 300], "X": [50]}
    lines = [sam(0, "1", 96), sam(1, "1", 95), sam(2, "chr1", 300), sam(3, "1", 301), sam(4, "1", 100, mapq=0),
             sam(5, "X", 45), sam(6, "MT", 10), sam(7, "*", 0, flag=4)]
    m = sam_markers(lines, targets)
    assert (m["target_reads"], m["on_target_share"]) == (4, 0.5)   # 96-105 e 300-309 cobrem; 95-104 e 301 não
    assert m["mt_share"] == pytest.approx(1 / 7)
    assert "on_target_share" not in sam_markers(lines)
    assert m["ct_5p1_sites"] == 6                                  # começam em C; mapq 0 fica fora


def test_empty_target_file_is_an_error(tmp_path):
    p = tmp_path / "x.bed"
    p.write_text("# nada\n")
    with pytest.raises(ValueError):
        read_targets(p)


# ---- agente e CLI

def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def test_agent_flags_conflict_and_keeps_labels():
    df = pd.DataFrame({"Poseidon_ID": ["A", "B", "C"], "UDG": ["half", "half", "half"],
                       "Run_ID": ["ERR1000001", "ERR1000002", None]})
    details = {"ERR1000001": UNTREATED, "ERR1000002": PARTIAL}
    agent = ConsistencyAuditorAgent(ConsistencyAuditor(details=details))
    result = SimpleNamespace(
        operational_schema=SimpleNamespace(id_column="Poseidon_ID"), original=df, curated=df.copy(), changes=[],
        suggestions=[], diagnostics_after={"summary": {"total_diagnostics": 1}, "diagnostics": []}, metadata={})
    summary = agent.apply_to_result(result)
    assert result.curated["Label_Check"].tolist() == ["conflict", "consistent", ""]
    assert "table=half:reads=untreated" in result.curated["Label_Check_Details"][0]
    pd.testing.assert_frame_equal(result.curated[df.columns], df)
    assert [d["code"] for d in result.diagnostics_after["diagnostics"]] == ["CA01"]
    assert result.diagnostics_after["summary"]["total_diagnostics"] == 2
    assert [(s["record_id"], s["proposed"], s["status"]) for s in result.suggestions] == [
        ("A", None, "REVIEW_REQUIRED")]
    assert summary["runs_with_conflict"] == 1 and result.metadata["consistency"] == summary
    with pytest.raises(ValueError):
        agent.annotate(result.curated, "Poseidon_ID")
    assert set(CHECK_COLUMNS) <= set(result.curated.columns)


def test_cli_check(tmp_path):
    base = {"tag": "x", "level": "R3", "eager_ready": "False", "mode": "head"}
    write(tmp_path / "d.tsv", [{**base, "run_accession": "ERR1000001", **UNTREATED}])
    write(tmp_path / "r.tsv", [{"run_accession": "ERR1000001", "submitted_format": "FASTQ",
                                "library_layout": "SINGLE", "fastq_ftp": "a.fastq.gz"}])
    write(tmp_path / "t.janno", [{"Poseidon_ID": "A", "UDG": "half"}])
    write(tmp_path / "links.tsv", [{"run_accession": "ERR1000001", "individual": "A", "status": "linked"}])
    out = tmp_path / "out" / "consistency.tsv"
    args = ["check", "--details", str(tmp_path / "d.tsv"), "--records", str(tmp_path / "r.tsv"),
            "--table", str(tmp_path / "t.janno"), "--out", str(out)]
    with pytest.raises(ValueError, match="links"):
        main(args)
    assert main([*args, "--links", str(tmp_path / "links.tsv")]) == 0
    got = {(r["check"], r["verdict"], r["individual"]) for r in csv.DictReader(open(out), delimiter="\t")}
    assert got == {("udg", "conflict", "A"), ("fastq_content", "conflict", "A"), ("layout", "consistent", "A")}


def test_read_details_keeps_the_mate_with_more_mapped_reads(tmp_path):
    write(tmp_path / "d.tsv", [{"tag": "ERR1000001_1.fastq.gz", "dmg_reads": n} for n in ("", "50", "900", "10")])
    assert read_details([tmp_path / "d.tsv"])["ERR1000001"]["dmg_reads"] == "900"


def test_summary_counts_runs_once():
    aud = ConsistencyAuditor(details={"ERR1": {**UNTREATED, **on(0.3)}})
    s = summarize(aud.audit({"ERR1": [Claim("udg", "half", "table"), Claim("enrichment", "WGS", "table")]}))
    assert (s["runs"], s["runs_with_conflict"]) == (1, 1)
    assert s["checks"]["udg"] == {"consistent": 0, "conflict": 1, "undecided": 0}

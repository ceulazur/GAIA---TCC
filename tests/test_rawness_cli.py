"""Testes de gaia.rawness.cli e gaia.rawness.tagger (sem rede e sem bwa)."""

import csv
import json
from pathlib import Path

import pytest

from gaia.rawness import tagger
from gaia.rawness.cli import main, write_calls
from gaia.rawness.guard import EAGER_COLUMNS
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.scan import TRUSEQ13
from gaia.rawness.tags import RawnessCall
from gaia.rawness.tagger import clip_sample, tag_file

from test_rawness_scan import make_records, write_fastq

FIX = Path(__file__).parent / "fixtures" / "rawness"
RAWAUDIT = FIX / "rawaudit_minotaur_summary.tsv"
SCREEN = FIX / "metadata_screen.tsv"


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def raw_fastq(tmp_path, name="IND1__ERR0000001_1.fastq.gz", n=600):
    d = tmp_path / "PRJEB00001"
    d.mkdir(exist_ok=True)
    return write_fastq(d / name, make_records(n=n), gz=name.endswith(".gz"))


# ------------------------------------------------------------
# tag
# ------------------------------------------------------------

def test_cli_tag_raw_fastq(tmp_path):
    fq = raw_fastq(tmp_path)
    out = tmp_path / "out" / "rawness_tags.tsv"
    det = tmp_path / "details.tsv"
    assert main(["tag", "--out", str(out), "--details", str(det), str(fq)]) == 0
    rows = read_tsv(out)
    assert len(rows) == 1
    r = rows[0]
    assert r["level"] == "R0"
    assert r["eager_role"] == "raw"
    assert r["tags"] == "RAW_UNTRIMMED"
    assert r["run_accession"] == "ERR0000001"
    assert r["individual"] == "IND1" and r["study"] == "PRJEB00001" and r["mate"] == "1"
    assert r["evidence_source"] == "gaia_head_scan" and r["evidence_rank"] == "2"
    assert r["rules_version"] == "v1"
    d = read_tsv(det)[0]
    assert d["level"] == "R0" and d["tag"] == fq.name and d["library"] == "ERR0000001"


def test_cli_tag_reuses_strong_prior_without_reading_file(tmp_path):
    missing = tmp_path / "MP84C__ERR11518512.fastq.gz"     # não existe
    out = tmp_path / "calls.tsv"
    assert main(["tag", "--prior", str(RAWAUDIT), "--out", str(out), str(missing)]) == 0
    r = read_tsv(out)[0]
    assert r["level"] == "R3" and r["eager_role"] == "export"
    assert r["evidence_source"] == "rawaudit_head" and r["evidence_rank"] == "3"
    assert r["source_file"] == str(RAWAUDIT)
    assert r["path"] == str(missing)
    assert r["individual"] == "2023SalazarMachuPicchu_MP84C"   # do registro prévio


def test_cli_tag_rescan_reads_the_file(tmp_path):
    missing = tmp_path / "MP84C__ERR11518512.fastq.gz"
    with pytest.raises(FileNotFoundError):
        main(["tag", "--prior", str(RAWAUDIT), "--rescan", "--out", str(tmp_path / "c.tsv"),
              str(missing)])


def test_tag_file_weak_restrictive_prior_wins(tmp_path):
    # Triagem de metadados (rank 1) diz exportação; a leitura diz R0 bruto.
    reg = RawnessRegistry()
    reg.load(SCREEN)
    fq = raw_fastq(tmp_path, "ALON001__ERR16781277.fastq")
    call, row = tag_file(str(fq), registry=reg)
    assert row["level"] == "R0"
    assert call.level == "R3" and call.eager_role == "export"
    assert call.evidence_source == "metadata_screen"
    assert "prior=metadata_screen:R3:export;prior_agrees=False" in call.evidence


def test_tag_file_weak_agreeing_prior_keeps_scan(tmp_path):
    reg = RawnessRegistry()
    reg.add(RawnessCall("ERR0000001", level="R?", tags=["UNDETERMINED", "SUBMITTED_FASTQ"],
                        eager_role="undetermined", evidence_source="metadata_screen", evidence_rank=1))
    fq = raw_fastq(tmp_path, "IND1__ERR0000001.fastq")
    call, row = tag_file(str(fq), registry=reg)
    assert call.level == "R0" and call.eager_role == "raw"
    assert call.evidence_source == "gaia_head_scan"
    assert "prior_agrees=False" in call.evidence


def test_tag_file_with_mapped_sample(tmp_path, monkeypatch):
    """Simula o bwa: amostra mapeada em ordem de coordenadas -> exportação."""

    def fake_map(sample, bwa_index, threads=2):
        assert bwa_index == "ref.fa"
        lines = ["@SQ\tSN:1\tLN:1000000"]
        for i, (name, s, q) in enumerate(sample):
            lines.append("\t".join([name, "0", "1", str(1000 + 10 * i), "37", f"{len(s)}M", "*", "0",
                                    "0", s, q, f"MD:Z:{len(s)}"]))
        return lines

    monkeypatch.setattr(tagger, "map_sample", fake_map)
    fq = raw_fastq(tmp_path, "IND1__ERR0000001.fastq")
    call, row = tag_file(str(fq), bwa_index="ref.fa")
    assert call.evidence_source == "gaia_head_mapped" and call.evidence_rank == 3
    assert "partial_sorted" in row["evidence"]
    assert call.eager_role == "export"


def test_map_sample_requires_bwa(monkeypatch):
    monkeypatch.setattr(tagger.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="bwa"):
        tagger.map_sample([("H_0", "ACGT", "IIII")], "ref.fa")


def test_clip_sample():
    out = clip_sample([
        ("H_0", "A" * 30 + TRUSEQ13 + "CC", "I" * 45),
        ("H_1", "A" * 10 + TRUSEQ13, "I" * 23),
        ("H_2", "C" * 40, "F" * 40),
    ])
    assert out[0] == ("H_0", "A" * 30, "I" * 30)
    assert out[1] == ("H_1", "N" * 25, "!" * 25)
    assert out[2] == ("H_2", "C" * 40, "F" * 40)


# ------------------------------------------------------------
# guard
# ------------------------------------------------------------

def eager_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=EAGER_COLUMNS, delimiter="\t")
        w.writeheader()
        for sample, lib, r1 in rows:
            d = {c: "NA" for c in EAGER_COLUMNS}
            d.update(Sample_Name=sample, Library_ID=lib, R1=r1)
            w.writerow(d)
    return path


@pytest.fixture
def calls_tsv(tmp_path):
    p = tmp_path / "rawness_tags.tsv"
    write_calls([
        RawnessCall("ERR0000001", "R0", ["RAW_UNTRIMMED"], "raw", evidence_source="gaia_head_scan",
                    evidence_rank=2),
        RawnessCall("ERR0000002", "R3", ["MAPPED_EXPORT"], "export", evidence_source="gaia_head_mapped",
                    evidence_rank=3),
        RawnessCall("ERR0000003", "R2", ["RAW_TRIMMED_LENGTH_FLOOR"], "raw",
                    evidence_source="gaia_head_scan", evidence_rank=2),
    ], p)
    return p


def test_cli_guard_mixing_returns_2(tmp_path, calls_tsv, capsys):
    e = eager_tsv(tmp_path / "eager.tsv", [("S1", "L1", "/r/I__ERR0000001.fastq.gz"),
                                           ("S1", "L2", "/r/I__ERR0000002.fastq.gz")])
    out = tmp_path / "guard"
    rc = main(["guard", "--eager-tsv", str(e), "--calls", str(calls_tsv), "--outdir", str(out)])
    assert rc == 2
    assert "STOP" in capsys.readouterr().err
    assert json.loads((out / "rawness_guard.json").read_text())["passed"] is False
    assert (out / "rawness_guard.md").exists()


def test_cli_guard_clean_returns_0(tmp_path, calls_tsv):
    e = eager_tsv(tmp_path / "eager.tsv", [("S1", "L1", "/r/I__ERR0000001.fastq.gz"),
                                           ("S2", "L2", "/r/I__ERR0000003.fastq.gz")])
    clean = tmp_path / "clean.tsv"
    rc = main(["guard", "--eager-tsv", str(e), "--calls", str(calls_tsv), "--outdir",
               str(tmp_path / "g"), "--clean-tsv", str(clean)])
    assert rc == 0
    assert [r["Library_ID"] for r in read_tsv(clean)] == ["L1", "L2"]


def test_cli_guard_allow_exports_strict_and_prior(tmp_path, calls_tsv):
    e = eager_tsv(tmp_path / "eager.tsv", [("S1", "L1", "/r/I__ERR0000002.fastq.gz")])
    args = ["guard", "--eager-tsv", str(e), "--calls", str(calls_tsv), "--outdir", str(tmp_path / "g")]
    assert main(args) == 2
    assert main(args + ["--allow-exports"]) == 0
    e2 = eager_tsv(tmp_path / "eager2.tsv", [("S1", "L1", "/r/I__ERR7777777.fastq.gz")])
    args2 = ["guard", "--eager-tsv", str(e2), "--outdir", str(tmp_path / "g2"), "--prior", str(RAWAUDIT)]
    assert main(args2) == 0
    assert main(args2 + ["--strict"]) == 2


def test_cli_guard_individuals_file(tmp_path, calls_tsv):
    e = eager_tsv(tmp_path / "eager.tsv", [("S1", "L1", "/r/a__ERR0000001.fastq.gz"),
                                           ("S2", "L2", "/r/b__ERR0000002.fastq.gz")])
    ind = tmp_path / "ind.tsv"
    ind.write_text("run_accession\tindividual\nERR0000001\tP1\nERR0000002\tP1\n")
    out = tmp_path / "g"
    rc = main(["guard", "--eager-tsv", str(e), "--calls", str(calls_tsv), "--outdir", str(out),
               "--allow-exports", "--individuals", str(ind)])
    assert rc == 0
    issues = read_tsv(out / "rawness_guard_issues.tsv")
    assert any(i["code"] == "G8_SPLIT_INDIVIDUAL" for i in issues)


# ------------------------------------------------------------
# scan / markers / classify / registry
# ------------------------------------------------------------

def test_cli_scan_markers_classify(tmp_path, capsys):
    fq = raw_fastq(tmp_path, "IND1__ERR0000001.fastq")
    prefix = tmp_path / "s"
    assert main(["scan", str(fq), str(prefix), "--max-reads", "500"]) == 0
    printed = json.loads(capsys.readouterr().out)
    assert printed["reads"] == 500 and printed["adapter_truseq13"] == 250
    sam = tmp_path / "x.sam"
    sam.write_text("@SQ\tSN:1\tLN:1000\nH_0\t0\t1\t10\t37\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\n")
    assert main(["markers", str(sam), str(tmp_path / "m")]) == 0
    assert (tmp_path / "m.markers.tsv").exists()
    out = tmp_path / "row.tsv"
    assert main(["classify", "--stats", f"{prefix}.stats.tsv", "--lenhist", f"{prefix}.lenhist.tsv",
                 "--qualhist", f"{prefix}.qualhist.tsv", "--out", str(out), "--tag", "t1"]) == 0
    r = read_tsv(out)[0]
    assert r["level"] == "R0" and r["tag"] == "t1" and r["eager_ready"] == "True"


def test_cli_registry(tmp_path, capsys):
    out = tmp_path / "reg.tsv"
    assert main(["registry", "--prior", str(RAWAUDIT), "--prior", str(SCREEN), "--out", str(out)]) == 0
    s = json.loads(capsys.readouterr().out)
    assert s["runs"] == 6
    assert len(read_tsv(out)) == 6


def test_cli_requires_command():
    with pytest.raises(SystemExit):
        main([])

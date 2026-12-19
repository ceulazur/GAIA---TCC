"""Testes de gaia.rawness.registry (chamadas prévias de rawness)."""

import csv
from pathlib import Path

import pytest

from gaia.rawness.cli import GAIA_COLUMNS, write_calls
from gaia.rawness.registry import RawnessRegistry, aggregate_role, detect_format
from gaia.rawness.tags import RawnessCall

FIX = Path(__file__).parent / "fixtures" / "rawness"
PILOT = FIX / "pilot_v0_calls.tsv"
RAWAUDIT = FIX / "rawaudit_minotaur_summary.tsv"
AADR = FIX / "aadr_bam_audit.tsv"
SCREEN = FIX / "metadata_screen.tsv"
DUPS = FIX / "duplicate_pairs_v0.tsv"


def header(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n").split("\t")


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def call(run, level="R0", role="raw", rank=2, src="gaia_head_scan", path="", tags=None, **kw):
    return RawnessCall(run_accession=run, level=level, eager_role=role, evidence_rank=rank,
                       evidence_source=src, path=path, tags=tags or [], **kw)


# ------------------------------------------------------------
# Detecção de formato
# ------------------------------------------------------------

@pytest.mark.parametrize("path,fmt", [
    (PILOT, "pilot_v0"),
    (RAWAUDIT, "rawaudit"),
    (AADR, "aadr_bam_audit"),
    (SCREEN, "metadata_screen"),
])
def test_detect_format_real_headers(path, fmt):
    assert detect_format(header(path)) == fmt


def test_detect_format_gaia_and_unknown():
    assert detect_format(GAIA_COLUMNS) == "gaia"
    with pytest.raises(ValueError):
        detect_format(["foo", "bar", "level"])


# ------------------------------------------------------------
# Carga de cada formato
# ------------------------------------------------------------

def test_load_pilot_v0():
    reg = RawnessRegistry()
    assert reg.load(PILOT) == 3
    assert reg.sources == [{"file": str(PILOT), "format": "pilot_v0", "rows": 3}]
    usr2 = reg.get("ERR2231538")
    assert usr2.level == "R4" and usr2.eager_role == "export"
    assert {"MAPPED_EXPORT_FILTERED", "SUBMITTED_BAM", "ARCHIVE_TRANSFORMED", "DEDUPLICATED",
            "MERGED_READS"} <= set(usr2.tags)
    assert usr2.evidence_source == "pilot_v0_full" and usr2.evidence_rank == 4
    assert usr2.individual == "USR2" and usr2.study == "PRJEB20398"
    raw = reg.get("ERR966314")
    assert raw.level == "R0" and raw.tags == ["RAW_UNTRIMMED"] and raw.eager_role == "raw"
    lite = reg.get("SRR21678398")
    assert "SRA_LITE_QUALITIES" in lite.tags      # 'A_SRA_Lite' do v0 normalizado
    assert lite.eager_role == "blocked"


def test_load_rawaudit():
    reg = RawnessRegistry()
    assert reg.load(RAWAUDIT) == 3
    c = reg.get("ERR11518512")
    assert c.level == "R3" and c.eager_role == "export"
    assert c.evidence_source == "rawaudit_head" and c.evidence_rank == 3
    assert {"SUBMITTED_BAM", "FILENAME_PROCESSING_TOKENS", "ARCHIVE_TRANSFORMED"} <= set(c.tags)
    assert reg.get("SRR12854175").eager_role == "raw"
    r4 = reg.get("ERR4059533")
    assert r4.level == "R4" and "TERMINAL_TRIM_SUSPECTED" in r4.tags


def test_load_rawaudit_full_mode_and_duplicate_flag(tmp_path):
    rows = read_rows(RAWAUDIT)
    rows[1]["mode"] = "full"
    rows[1]["duplicate_flags"] = "D_identical:ERR0000009"
    p = tmp_path / "ra.tsv"
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    reg = RawnessRegistry()
    reg.load(p)
    c = reg.get("SRR12854175")
    assert c.evidence_source == "rawaudit_full" and c.evidence_rank == 4
    assert "DUPLICATE_UPLOAD" in c.tags and c.eager_role == "blocked"


def test_load_aadr():
    reg = RawnessRegistry()
    assert reg.load(AADR) == 2
    kept = reg.get("ERR16126908")
    assert kept.level == "R2" and kept.eager_role == "raw"
    assert {"UNALIGNED_READS_KEPT", "SUBMITTED_BAM", "MERGED_READS"} <= set(kept.tags)
    assert kept.evidence_rank == 4 and kept.individual == "I0708.DG"
    exp = reg.get("ERR16126952")
    assert exp.level == "R3" and exp.eager_role == "export"
    assert "ARCHIVE_TRANSFORMED" in exp.tags


def test_load_metadata_screen():
    reg = RawnessRegistry()
    assert reg.load(SCREEN) == 3
    modern = reg.get("ERR3241828")
    assert modern.level == "NA" and "MODERN_REFERENCE" in modern.tags
    assert modern.eager_role == "undetermined"
    exp = reg.get("ERR16781277")
    assert exp.level == "R3" and exp.eager_role == "export" and exp.evidence_rank == 1
    assert exp.study == "PRJEB102023"
    fq = reg.get("ERR2270782")
    assert fq.level == "R?" and "SUBMITTED_FASTQ" in fq.tags


def test_load_csv_delimiter(tmp_path):
    rows = read_rows(SCREEN)
    p = tmp_path / "screen.csv"
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    reg = RawnessRegistry()
    assert reg.load(p) == 3
    assert reg.sources[0]["format"] == "metadata_screen"


def test_gaia_roundtrip(tmp_path):
    calls = [
        call("ERR0000001", "R0", "raw", 2, path="/raw/I1__ERR0000001_1.fastq.gz", mate="1",
             tags=["RAW_UNTRIMMED"], individual="I1", rules_version="v1"),
        call("ERR0000002", "R3", "export", 3, src="gaia_head_mapped", tags=["MAPPED_EXPORT"]),
    ]
    out = tmp_path / "sub" / "rawness_tags.tsv"
    write_calls(calls, out)
    assert header(out) == GAIA_COLUMNS
    reg = RawnessRegistry()
    assert reg.load(out) == 2
    assert reg.sources[0]["format"] == "gaia"
    c = reg.get("ERR0000001")
    assert c.tags == ["RAW_UNTRIMMED"] and c.evidence_rank == 2 and c.mate == "1"
    assert c.path == "/raw/I1__ERR0000001_1.fastq.gz" and c.individual == "I1"
    assert reg.get("ERR0000002").evidence_rank == 3


# ------------------------------------------------------------
# Precedência
# ------------------------------------------------------------

@pytest.mark.parametrize("order", ["screen_first", "gaia_first"])
def test_precedence_by_evidence_rank(tmp_path, order):
    gaia = tmp_path / "g.tsv"
    write_calls([call("ERR16781277", "R0", "raw", 3, src="gaia_head_mapped", tags=["RAW_UNTRIMMED"])], gaia)
    reg = RawnessRegistry()
    files = [SCREEN, gaia] if order == "screen_first" else [gaia, SCREEN]
    for f in files:
        reg.load(f)
    c = reg.get("ERR16781277")
    assert c.evidence_source == "gaia_head_mapped" and c.eager_role == "raw"
    assert len(reg.history["ERR16781277"]) == 2


@pytest.mark.parametrize("first,second", [("raw", "export"), ("export", "raw")])
def test_equal_rank_keeps_most_restrictive(first, second):
    reg = RawnessRegistry()
    reg.add(call("ERR0000001", "R0" if first == "raw" else "R3", first, 2))
    reg.add(call("ERR0000001", "R0" if second == "raw" else "R3", second, 2))
    assert reg.get("ERR0000001").eager_role == "export"


def test_equal_rank_blocked_beats_export():
    reg = RawnessRegistry()
    reg.add(call("ERR0000001", "R3", "export", 4))
    reg.add(call("ERR0000001", "R3", "blocked", 4, tags=["SRA_LITE_QUALITIES"]))
    reg.add(call("ERR0000001", "R0", "raw", 4))
    assert reg.get("ERR0000001").eager_role == "blocked"


def test_add_ignores_calls_without_key():
    reg = RawnessRegistry()
    reg.add(RawnessCall(run_accession=""))
    assert len(reg) == 0


# ------------------------------------------------------------
# Duplicatas e consulta
# ------------------------------------------------------------

def test_load_pilot_duplicates_blocks_both_sides():
    reg = RawnessRegistry()
    reg.add(call("ERR11769655", "R0", "raw", 4, tags=["RAW_UNTRIMMED"]))
    reg.add(call("ERR11769656", "R0", "raw", 4, tags=["RAW_UNTRIMMED"]))
    reg.add(call("SRR21678398", "R0", "raw", 4, tags=["RAW_UNTRIMMED"]))   # par de mates: D_v1 False
    assert reg.load_pilot_duplicates(DUPS) == 2
    for run in ("ERR11769655", "ERR11769656"):
        c = reg.get(run)
        assert "DUPLICATE_UPLOAD" in c.tags and c.eager_role == "blocked"
    assert reg.get("SRR21678398").eager_role == "raw"
    assert reg.load_pilot_duplicates(DUPS) == 0      # idempotente


def test_lookup_by_path_basename_and_by_run():
    reg = RawnessRegistry()
    p1 = "/data/raw/PRJEB1/UC12_12__ERR4017942_1.fastq.gz"
    reg.add(call("ERR4017942", path=p1, mate="1", tags=["RAW_UNTRIMMED"]))
    reg.load(PILOT)
    assert reg.get("/elsewhere/UC12_12__ERR4017942_1.fastq.gz").path == p1
    assert reg.get("ERR4017942").path == p1
    # o outro mate não tem chamada própria: cai na chamada do run
    assert reg.get("UC12_12__ERR4017942_2.fastq.gz").run_accession == "ERR4017942"
    assert reg.get("PRJEB9733__Enoque65__ERR966314.fastq.gz").level == "R0"
    assert reg.get("ERR9999999") is None
    assert "ERR966314" in reg and "ERR9999999" not in reg
    assert len(reg) == 4
    got = reg.lookup_many("ERR4017942; ERR966314,ERR9999999  SRR21678398")
    assert [c.run_accession for c in got] == ["ERR4017942", "ERR966314", "SRR21678398"]
    assert reg.lookup_many("") == [] and reg.lookup_many(None) == []
    assert aggregate_role(got) == "blocked"
    assert aggregate_role([]) == ""


def test_summary():
    reg = RawnessRegistry()
    reg.load(PILOT)
    reg.load(SCREEN)
    s = reg.summary()
    assert s["runs"] == 6
    assert s["levels"]["R4"] == 1 and s["levels"]["NA"] == 1
    assert s["roles"]["blocked"] == 1
    assert s["evidence"] == {"pilot_v0_full": 3, "metadata_screen": 3}
    assert [x["format"] for x in s["sources"]] == ["pilot_v0", "metadata_screen"]


def test_path_lookup_does_not_override_stronger_run_call():
    reg = RawnessRegistry()
    reg.add(call("ERR0000001", "R3", "export", 4, src="rawaudit_full", tags=["MAPPED_EXPORT"]))
    reg.add(call("ERR0000001", "R0", "raw", 2, path="/raw/I1__ERR0000001.fastq.gz",
                 tags=["RAW_UNTRIMMED"]))
    assert reg.get("ERR0000001").evidence_rank == 4
    assert reg.get("/raw/I1__ERR0000001.fastq.gz").evidence_rank == 4


def test_empty_prior_file_is_ignored(tmp_path):
    f = tmp_path / "empty.tsv"
    f.write_text("")
    reg = RawnessRegistry()
    assert reg.load(f) == 0
    assert reg.sources[-1]["format"] == "empty"


def test_gaia_format_accepts_float_rank(tmp_path):
    f = tmp_path / "calls.tsv"
    f.write_text(
        "run_accession\tlevel\ttags\teager_role\tevidence_source\tevidence_rank\trules_version\n"
        "ERR0000009\tR3\tMAPPED_EXPORT\texport\tgaia_head_mapped\t3.0\tv1\n"
    )
    reg = RawnessRegistry()
    reg.load(f)
    assert reg.get("ERR0000009").evidence_rank == 3

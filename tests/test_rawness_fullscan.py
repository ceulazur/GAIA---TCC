"""Tests of gaia.rawness.fullscan: whole-file pass, reuse, damaged files and shared reads."""

import csv
import gzip
import json
import shutil

import pytest

from gaia.rawness import fullscan as F
from gaia.rawness.cli import main
from gaia.rawness.planner import Planner, Target
from gaia.rawness.registry import RawnessRegistry
from gaia.rawness.scan import scan_fastq
from gaia.rawness.tagger import tag_file

from test_rawness_scan import make_records, write_fastq

pytestmark = pytest.mark.skipif(not (shutil.which("cc") or shutil.which("gcc")), reason="needs a C compiler")


@pytest.fixture(autouse=True, scope="module")
def cache(tmp_path_factory):
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("GAIA_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))
        yield


def fq(tmp_path, run="ERR0000001", n=600, mate="", study="PRJEB1", **kw):
    d = tmp_path / study
    d.mkdir(exist_ok=True)
    return write_fastq(d / f"IND__{run}{mate}.fastq.gz", make_records(n=n, run=run, **kw), gz=True)


def test_same_numbers_as_the_head_scan_on_a_short_file(tmp_path):
    path = fq(tmp_path, merged_every=5)
    head, full = scan_fastq(path), F.scan_full(path)
    skip = {"scanner", "scan_mode", "dup_sampled", "dup_distinct"}        # the full pass samples 1 hash in 16
    assert {k: v for k, v in head.stats.items() if k not in skip} == {
        k: v for k, v in full.stats.items() if k in head.stats and k not in skip}
    assert (head.lenhist, head.qualhist) == (full.lenhist, full.qualhist)
    assert full.stats["scan_mode"] == "full" and full.bytes_read == path.stat().st_size


def test_sample_covers_start_middle_and_end(tmp_path):
    sample = F.scan_full(fq(tmp_path, n=12000, length=60), reservoir=500).sample
    blocks = {b: [int(n.split("_")[1]) for n, *_ in sample if n[0] == b] for b in "HRT"}
    assert blocks["H"] == list(range(5000)) and blocks["T"] == list(range(7000, 12000))
    assert len(blocks["R"]) == 500 and max(blocks["R"]) > 9000 and min(blocks["R"]) < 3000


def test_plain_text_and_two_member_gzip(tmp_path):
    recs = make_records(n=200)
    plain = write_fastq(tmp_path / "a.fastq", recs)
    text = plain.read_bytes()
    half = text.index(b"\n@", len(text) // 2) + 1
    both = tmp_path / "b.fastq.gz"
    both.write_bytes(gzip.compress(text[:half]) + gzip.compress(text[half:]))
    assert F.scan_full(plain).stats["reads"] == F.scan_full(both).stats["reads"] == 200


def test_truncated_file_is_an_error_not_a_short_scan(tmp_path):
    path = fq(tmp_path, n=5000)
    path.write_bytes(path.read_bytes()[:-3000])
    with pytest.raises(ValueError, match="truncated or damaged"):
        F.scan_full(path, tmp_path / "scans")
    assert not list((tmp_path / "scans").glob("*.scan.json"))


def test_broken_record_is_an_error(tmp_path):
    path = write_fastq(tmp_path / "x.fastq", make_records(n=50), tail="not a record\n")
    with pytest.raises(ValueError, match="broken FASTQ record"):
        F.scan_full(path)


def test_kept_scan_is_reused_until_the_file_changes(tmp_path, monkeypatch):
    path, keep = fq(tmp_path), tmp_path / "scans"
    first = F.scan_full(path, keep)
    with monkeypatch.context() as m:
        m.setattr(F, "fqscan_binary", lambda: pytest.fail("scanned again"))
        again = F.scan_full(path, keep)
    assert again.stats == first.stats and again.sample == first.sample and again.bytes_read == 0
    fq(tmp_path, n=700)
    assert F.scan_full(path, keep).stats["reads"] == 700


def test_remote_or_missing_file_is_refused(tmp_path):
    with pytest.raises(FileNotFoundError):
        F.scan_full("https://ftp.sra.ebi.ac.uk/x.fastq.gz")


def test_no_compiler_gives_a_clear_message(tmp_path, monkeypatch):
    monkeypatch.setattr(F.shutil, "which", lambda name: None)
    with pytest.raises(RuntimeError, match="C compiler"):
        F.fqscan_binary(tmp_path)


def test_full_pass_marks_the_evidence(tmp_path):
    call, row = tag_file(str(fq(tmp_path)), full=True)
    assert (call.level, call.evidence_source, call.evidence_rank) == ("R0", "gaia_full_scan", 2)
    assert row["mode"] == "full" and row["dup_rate"] == row["dup_rate"]


# ---------------- shared reads -----------------------------

def scans(tmp_path, files):
    for f in files:
        F.scan_full(f, tmp_path / "scans")
    return sorted((tmp_path / "scans").glob("*.sketch.bin"))


def test_same_reads_in_two_runs_are_found_whatever_their_order(tmp_path, monkeypatch):
    recs = make_records(n=130000, length=40, adapter_every=0)
    (tmp_path / "P").mkdir()
    a = write_fastq(tmp_path / "P" / "A__ERR0000001.fastq", recs)
    b = write_fastq(tmp_path / "P" / "B__ERR0000002.fastq", recs[::-1])
    c = write_fastq(tmp_path / "P" / "C__ERR0000003.fastq", make_records(n=2000, length=40, adapter_every=0, seed=9))
    pairs = F.compare_sketches(scans(tmp_path, [a, b, c]))
    assert [(p["flag"], p["D_v1"]) for p in pairs] == [("D_identical", True)] and pairs[0]["jaccard"] == 1
    main(["dups", str(tmp_path / "scans"), "--out", str(tmp_path / "d.tsv")])
    calls = [tag_file(str(x), full=True, scan_dir=str(tmp_path / "scans"))[0] for x in (a, b, c)]
    reg = RawnessRegistry()
    for x in calls:
        reg.add(x)
    reg.load_pilot_duplicates(tmp_path / "d.tsv")
    assert [reg.get(f"ERR000000{i}").eager_role == "blocked" for i in (1, 2, 3)] == [True, True, False]


def test_mates_and_tiny_files_are_not_flagged(tmp_path):
    from array import array
    big, tiny = array("Q", range(5000)).tobytes(), array("Q", range(3)).tobytes()
    for name, data in {"P__A__ERR0000001_1": big, "P__A__ERR0000001_2": big, "P__B__ERR0000002": tiny,
                       "P__C__ERR0000003": tiny}.items():
        (tmp_path / f"{name}.fastq.gz.sketch.bin").write_bytes(data)
    pairs = {(p["a"][3:4] + p["b"][3:4]): p for p in F.compare_sketches(tmp_path.glob("*.sketch.bin"))}
    assert pairs["AA"]["same_run"] and not pairs["AA"]["D_v1"]
    assert pairs["BC"]["flag"] == "D_identical_lowpower" and not pairs["BC"]["D_v1"]


# ---------------- planner ----------------------------------

def test_planner_reads_whole_files_only_when_asked(tmp_path):
    plain = [(f"@r{i}", s, q) for i, (_, s, q) in enumerate(make_records(n=600, adapter_every=0))]
    recs = [(h, s[:50 + i % 40], q[:50 + i % 40]) for i, (h, s, q) in enumerate(plain)]     # trimmed, no tiles
    path = str(write_fastq(tmp_path / "I__ERR0000001.fastq.gz", recs, gz=True))
    tiers = {}
    for mode in F_MODES:
        calls, plan = Planner(full_scan=mode, scan_dir=str(tmp_path / "s")).run([Target("ERR0000001", [path])])
        tiers[mode] = plan[0].tiers
        assert calls[0].level.endswith("?") and not plan[0].settled
    assert tiers == {"never": ["tier2"], "undecided": ["tier2", "tier3"], "always": ["tier3"]}


F_MODES = ("never", "undecided", "always")


def test_planner_settled_head_is_not_read_again(tmp_path):
    _, plan = Planner(full_scan="undecided").run([Target("ERR0000001", [str(fq(tmp_path))])])
    assert plan[0].settled and plan[0].tiers == ["tier2"]


def test_planner_truncated_second_mate_leaves_the_run_open(tmp_path):
    one, two = fq(tmp_path, mate="_1", n=3000), fq(tmp_path, mate="_2", n=3000)
    two.write_bytes(two.read_bytes()[:-2000])
    calls, plan = Planner(full_scan="always").run([Target("ERR0000001", [str(one), str(two)])])
    assert not plan[0].settled and plan[0].next_step == "check_file" and "ValueError" in plan[0].error
    assert {c.eager_role for c in calls} == {"undetermined"}


def test_planner_refuses_an_unknown_mode():
    with pytest.raises(ValueError, match="full_scan"):
        Planner(full_scan="sometimes")


def test_command_line(tmp_path, capsys):
    path = str(fq(tmp_path))
    main(["scan", "--full", "--scan-dir", str(tmp_path / "s"), path, str(tmp_path / "out")])
    assert json.loads(capsys.readouterr().out)["reads"] == 600
    main(["tag", "--full", "--scan-dir", str(tmp_path / "s"), "--out", str(tmp_path / "t.tsv"), path])
    with open(tmp_path / "t.tsv", newline="") as fh:
        assert [r["evidence_source"] for r in csv.DictReader(fh, delimiter="\t")] == ["gaia_full_scan"]
    with pytest.raises(ValueError, match="at least two"):
        main(["dups", str(tmp_path / "s"), "--out", str(tmp_path / "d.tsv")])

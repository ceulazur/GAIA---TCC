"""Tests of gaia.rawness.bamheader. BAM and BAI files are written here, byte by byte, without samtools."""

import csv
import random
import struct
import zlib

import pytest

from gaia.rawness import bamheader as B
from gaia.rawness.cli import main
from gaia.rawness.planner import Planner, Target

EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
CHR1 = 249250621


def bgzf(data, size=20000):
    out = b""
    for i in range(0, len(data), size):
        part = data[i:i + size]
        z = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = z.compress(part) + z.flush()
        out += (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(body) + 25) + body
                + struct.pack("<II", zlib.crc32(part), len(part)))
    return out + EOF_BLOCK


def record(name, flag=0, ref=0, pos=0, mapq=37, seq="ACGTA", qual=None):
    if flag & 4:
        ref, pos, mapq = -1, -1, 0
    n = len(seq)
    codes = [B.SEQ_CODE.index(c) for c in seq] + [0]
    packed = bytes(codes[i] << 4 | codes[i + 1] for i in range(0, n, 2))
    cigar = [] if flag & 4 else [n << 4]
    body = struct.pack("<iiBBHHHiiii", ref, pos, len(name) + 1, mapq, 0, len(cigar), flag, n, -1, -1, 0)
    body += name.encode() + b"\0" + b"".join(struct.pack("<I", c) for c in cigar) + packed + bytes(qual or [30] * n)
    return struct.pack("<i", len(body)) + body


def bam(path, records, header="@HD\tVN:1.6\tSO:coordinate\n", refs=(("1", CHR1), ("2", 1000))):
    text = header.encode()
    data = b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", len(refs))
    for name, n in refs:
        data += struct.pack("<i", len(name) + 1) + name.encode() + b"\0" + struct.pack("<i", n)
    path.write_bytes(bgzf(data + b"".join(records)))
    return path


def bai(mapped, unmapped, unplaced, tail=True):
    out = b"BAI\1" + struct.pack("<i", 2)
    out += struct.pack("<i", 2) + struct.pack("<Ii", 4681, 1) + struct.pack("<QQ", 1, 2)
    out += struct.pack("<Ii", 37450, 2) + struct.pack("<QQQQ", 1, 2, mapped, unmapped)
    out += struct.pack("<i", 1) + struct.pack("<Q", 5)
    out += struct.pack("<ii", 0, 0)
    return out + (struct.pack("<Q", unplaced) if tail else b"")


def reads(n, start=0, seed=1, mapq=(0, 37), **kw):
    rng = random.Random(seed)
    return [record(f"r{start + i}", pos=10 * i, mapq=rng.choice(mapq),
                   seq="".join(rng.choice("ACGT") for _ in range(rng.randint(30, 80))), **kw) for i in range(n)]


def call(path, **kw):
    return B.call_from_bam(B.read_bam(str(path)), **kw)


# ---------------- reading ----------------------------------

def test_header_records_and_orientation(tmp_path):
    head = "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:a\tLB:L1\n@PG\tID:bwa\tPN:bwa\tCL:bwa samse x\n"
    path = bam(tmp_path / "a.bam", [record("f", seq="AACGT", qual=[1, 2, 3, 4, 5]),
                                    record("r", flag=16, seq="AACGT", qual=[1, 2, 3, 4, 5]),
                                    record("second", flag=0x100)], head)
    info = B.read_bam(str(path))
    assert (info.sort_order, info.reference, info.n_references, info.read_groups[0]["LB"]) == (
        "coordinate", "GRCh37", 2, "L1")
    assert [(r[0], r[3], r[4]) for r in info.records] == [("f", "AACGT", '"#$%&'), ("r", "ACGTT", '&%$#"')]


def test_header_larger_than_the_first_request(tmp_path, monkeypatch):
    monkeypatch.setattr(B, "FIRST_BYTES", 300)
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@CO\t{random.Random(i).random()}\n" for i in range(3000))
    info = B.read_bam(str(bam(tmp_path / "a.bam", reads(5), head)))
    assert info.sort_order == "coordinate" and info.bytes_read > 300


@pytest.mark.parametrize("data", [b"", b"hello", EOF_BLOCK])
def test_not_a_bam(tmp_path, data):
    (tmp_path / "x.bam").write_bytes(data)
    with pytest.raises(ValueError):
        B.read_bam(str(tmp_path / "x.bam"))


def test_cram_is_refused():
    with pytest.raises(ValueError, match="CRAM"):
        B.read_bam("x.cram")


def test_index_counts():
    assert B.parse_index(bai(90, 4, 6)) == (90, 10)
    assert B.parse_index(bai(90, 4, 6, tail=False)) is None        # unplaced reads unknown: no claim
    for bad in (b"XXXX", bai(1, 2, 3)[:60]):
        with pytest.raises(ValueError):
            B.parse_index(bad)


# ---------------- commands in the header -------------------

@pytest.mark.parametrize("cl,key", [
    ("samtools view -b -F 4 in.bam", "removed_unaligned"),
    ("samtools view -bF4 in.bam", "removed_unaligned"),
    ("samtools view -b -F 0x904 in.bam", "removed_unaligned"),
    ("samtools view -bq30 in.bam", "mapq_filter"),
    ("samtools rmdup -s in.bam out.bam", "removed_duplicates"),
    ("samtools markdup -r in.bam out.bam", "removed_duplicates"),
    ("sambamba markdup --remove-duplicates in.bam out.bam", "removed_duplicates"),
    ("java -jar DeDup-0.12.8.jar -i x.bam", "removed_duplicates"),
    ("MarkDuplicates INPUT=[a.bam] REMOVE_DUPLICATES=true", "removed_duplicates"),
    ("MarkDuplicates --REMOVE_DUPLICATES true --INPUT a.bam", "removed_duplicates"),
])
def test_filters_are_recognised(cl, key):
    got = B.read_filters([{"ID": "x", "PN": "x", "CL": cl}])
    assert [k for k, v in got.items() if v] == [key]


@pytest.mark.parametrize("cl", [
    "samtools view -b -f 4 in.bam", "samtools view -b -F 1024 in.bam", "samtools view -h in.bam",
    "samtools view -bq1 in.bam", "samtools markdup in.bam out.bam", "samtools sort -@ 4 in.bam",
    "MarkDuplicates INPUT=[a.bam] REMOVE_DUPLICATES=false", "bwa aln -q 30 -F 4 x", "",
])
def test_other_commands_are_not_filters(cl):
    assert not any(B.read_filters([{"ID": "x", "CL": cl}]).values())


# ---------------- decision ---------------------------------

def test_index_without_unaligned_reads_is_an_export(tmp_path):
    path = bam(tmp_path / "a.bam", reads(50))
    (tmp_path / "a.bam.bai").write_bytes(bai(50, 0, 0))
    c = call(path)
    assert (c.level, c.eager_role, c.evidence_source, c.evidence_rank) == ("R3", "export", "bam_index", 3)


def test_header_filters_turn_r3_into_r4(tmp_path):
    path = bam(tmp_path / "a.bam", reads(50), "@HD\tSO:coordinate\n@PG\tID:s\tCL:samtools rmdup -s a b\n")
    (tmp_path / "a.bai").write_bytes(bai(50, 0, 0))
    c = call(path)
    assert c.level == "R4" and "DEDUPLICATED" in c.tags


def test_kept_unaligned_reads_are_never_called_an_export(tmp_path):
    path = bam(tmp_path / "a.bam", reads(2000, mapq=(37,)), "@HD\tSO:coordinate\n@PG\tID:s\tCL:samtools view -F 4\n")
    (tmp_path / "a.bam.bai").write_bytes(bai(2000, 10, 3000))
    c = call(path)
    assert c.level == "R?" and c.eager_role == "undetermined" and "UNALIGNED_READS_KEPT" in c.tags


@pytest.mark.parametrize("extra,level", [(0, "R3"), (40, "R?")])
def test_without_an_index_the_end_of_a_sorted_bam_decides(tmp_path, extra, level):
    path = bam(tmp_path / "a.bam", reads(3000) + [record(f"u{i}", flag=4) for i in range(extra)])
    c = call(path)
    assert (c.level, c.evidence_source) == (level, "bam_tail")


def test_tail_is_read_from_the_middle_of_a_large_file(tmp_path, monkeypatch):
    monkeypatch.setattr(B, "TAIL_BYTES", 5000)
    info = B.read_bam(str(bam(tmp_path / "a.bam", reads(3000) + [record(f"u{i}", flag=4) for i in range(30)])))
    assert 30 <= info.tail_records < 3000 and info.tail_unaligned == 30


def test_order_is_seen_when_the_header_does_not_say(tmp_path):
    info = B.read_bam(str(bam(tmp_path / "a.bam", reads(1500), "@CO\tx\n")))
    assert info.sort_order == "coordinate" and "order_seen_in_records" in info.notes


def test_header_command_alone_is_weaker_evidence(tmp_path):
    rng = random.Random(3)
    recs = reads(1500)
    rng.shuffle(recs)
    c = call(bam(tmp_path / "a.bam", recs, "@HD\tSO:unsorted\n@PG\tID:s\tCL:samtools view -b -F 4 x\n"))
    assert (c.level, c.evidence_source, c.evidence_rank) == ("R3", "bam_header", 2)


def test_unsorted_bam_with_unaligned_reads_is_classified_like_a_fastq(tmp_path):
    rng = random.Random(3)
    recs = reads(1000) + [record(f"u{i}", flag=4, seq="".join(rng.choice("ACGT") for _ in range(rng.randint(30, 80))))
                          for i in range(1000)]
    rng.shuffle(recs)
    c = call(bam(tmp_path / "a.bam", recs, "@HD\tSO:unsorted\n"))
    assert (c.eager_role, c.evidence_source) == ("raw", "bam_records") and c.level in ("R1", "R2")
    assert "NO_FASTQ" not in c.tags


def test_nothing_known_stays_open(tmp_path):
    assert call(bam(tmp_path / "a.bam", reads(10), "@HD\tSO:unsorted\n")).level == "R?"


# ---------------- planner and command line -----------------

REC = {"run_accession": "ERR0000009", "meta_no_fastq": "True", "meta_submitted_bam": "True",
       "submitted_ftp": "ftp.sra.ebi.ac.uk/vol1/run/ERR000/ERR0000009/a.bam;"
                        "ftp.sra.ebi.ac.uk/vol1/run/ERR000/ERR0000009/a.bam.bai"}


class Known:
    stats = {"bytes": 0}

    def __init__(self, rec):
        self.rec = rec

    def lookup(self, runs):
        return {r: self.rec for r in runs}


def test_planner_reads_the_submitted_bam_of_a_run_without_fastq(tmp_path):
    path, asked = bam(tmp_path / "a.bam", reads(50)), []
    (tmp_path / "a.bam.bai").write_bytes(bai(50, 0, 0))

    def fake(url, index):
        asked.append((url, index))
        return B.read_bam(str(path))

    calls, plan = Planner(scout=Known(REC), read_bam=fake).run([Target("ERR0000009")])
    assert asked == [tuple("https://" + u for u in REC["submitted_ftp"].split(";"))]
    assert plan[0].tiers == ["tier0", "tier1"] and plan[0].settled and plan[0].bytes_read > 0
    assert calls[0].level == "R3" and "NO_FASTQ" in calls[0].tags and calls[0].path == asked[0][0]


def test_planner_reports_a_bam_it_could_not_read():
    def fail(url, index):
        raise ConnectionError("refused")

    _, plan = Planner(scout=Known(REC), read_bam=fail).run([Target("ERR0000009")])
    assert plan[0].next_step == "read_submitted_bam" and "refused" in plan[0].error


@pytest.mark.parametrize("ftp", ["", "example.org/a.bam", "ftp.sra.ebi.ac.uk/a.bam;ftp.sra.ebi.ac.uk/b.bam"])
def test_only_one_bam_at_the_archive_is_read(ftp):
    assert B.bam_urls({"submitted_ftp": ftp}) == ("", "")


def test_header_command(tmp_path):
    main(["header", str(bam(tmp_path / "x_ERR0000009.bam", reads(1500))), "--out", str(tmp_path / "h.tsv")])
    with open(tmp_path / "h.tsv", newline="") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert (row["run_accession"], row["level"], row["reference"]) == ("ERR0000009", "R3", "GRCh37")

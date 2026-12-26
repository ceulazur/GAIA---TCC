"""Testes de gaia.rawness.scan (Tier 2: leitura do início do FASTQ)."""

import gzip
import random

import pytest

from gaia.rawness.rules import classify
from gaia.rawness.scan import (
    NEXTERA12,
    TRUSEQ13,
    individual_from_name,
    mate_from_name,
    read_hist,
    read_kv,
    run_accession_from_name,
    scan_fastq,
)

EXPECTED_KEYS = {
    "reads", "bases", "min_len", "max_len", "uniform_qual_reads", "adapter_truseq13",
    "adapter_truseq13_at3p", "adapter_nextera12", "polyG20_3p", "N_bases", "merged_prefix",
    "illumina_named", "tile_transitions", "tile_decreases", "tile_blocks", "dup_sampled",
    "dup_distinct", "bad_records", "spot_named", "spot_decreases", "spot_gaps", "first_header",
    "scanner", "scan_mode",
}


def _rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def make_records(n=600, length=101, adapter_every=2, reads_per_tile=150, run="ERR0000001",
                 shuffle_tiles=False, merged_every=0, quals="#+5?FJ", seed=7):
    """Registros FASTQ sintéticos com cabeçalho Illumina em ordem de instrumento.

    ``adapter_every=k`` coloca o 13-mer TruSeq em 1 de cada k leituras.
    """

    rng = random.Random(seed)
    tiles = [1101 + i // reads_per_tile for i in range(n)]
    if shuffle_tiles:
        rng.shuffle(tiles)
    recs = []
    for i in range(n):
        if adapter_every and i % adapter_every == 0:
            ins = _rand_seq(rng, 40)
            s = ins + TRUSEQ13 + _rand_seq(rng, length - 40 - len(TRUSEQ13))
        else:
            s = _rand_seq(rng, length)
        q = "".join(rng.choice(quals) for _ in range(length))
        prefix = "M_" if merged_every and i % merged_every == 0 else ""
        h = (f"@{run}.{i + 1} {prefix}HWI-ST575:222:C2MNMACXX:6:{tiles[i]}:"
             f"{1000 + i}:{2000 + i}/1")
        recs.append((h, s, q))
    return recs


def write_fastq(path, recs, gz=False, tail=""):
    text = "".join(f"{h}\n{s}\n+\n{q}\n" for h, s, q in recs) + tail
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


# ------------------------------------------------------------
# Leitura
# ------------------------------------------------------------

def test_untrimmed_instrument_order_stats(tmp_path):
    p = write_fastq(tmp_path / "IND1__ERR0000001_1.fastq", make_records())
    res = scan_fastq(p)
    st = res.stats
    assert set(st) == EXPECTED_KEYS
    assert st["reads"] == 600
    assert st["bases"] == 600 * 101
    assert st["min_len"] == st["max_len"] == 101
    assert st["adapter_truseq13"] == 300
    assert st["illumina_named"] == 600
    # 4 tiles em blocos contíguos: 3 transições em 600 leituras (~0)
    assert st["tile_transitions"] == 3
    assert st["tile_transitions"] / st["illumina_named"] < 0.01
    assert st["tile_decreases"] == 0
    assert st["tile_blocks"] == 4
    assert st["spot_named"] == 600
    assert st["spot_decreases"] == st["spot_gaps"] == 0
    assert st["bad_records"] == 0
    assert st["merged_prefix"] == 0
    assert st["first_header"].startswith("@ERR0000001.1 HWI-ST575")
    assert st["scanner"] == "gaia.rawness.scan" and st["scan_mode"] == "head"
    assert res.lenhist == {101: 600}
    assert set(res.qualhist) == {ord(c) for c in "#+5?FJ"}
    assert len(res.sample) == 600


def test_adapter_variants_polyg_and_n(tmp_path):
    q = "F" * 40
    recs = [
        ("@r1", "A" * 27 + TRUSEQ13, q),            # adaptador no fim
        ("@r2", "C" * 10 + TRUSEQ13 + "C" * 17, q),  # adaptador no meio
        ("@r3", "A" * 28 + NEXTERA12, q),
        ("@r4", "ACGT" * 5 + "G" * 20, q),
        ("@r5", "N" * 3 + "ACGT" * 9 + "A", q),
    ]
    res = scan_fastq(write_fastq(tmp_path / "x.fastq", recs))
    st = res.stats
    assert st["adapter_truseq13"] == 2
    assert st["adapter_truseq13_at3p"] == 1
    assert st["adapter_nextera12"] == 1
    assert st["polyG20_3p"] == 1
    assert st["N_bases"] == 3
    assert st["illumina_named"] == 0
    assert st["uniform_qual_reads"] == 5


def test_gz_and_plain_give_same_result(tmp_path):
    recs = make_records(n=300)
    plain = scan_fastq(write_fastq(tmp_path / "a.fastq", recs))
    gz = scan_fastq(write_fastq(tmp_path / "a.fastq.gz", recs, gz=True))
    assert plain.stats == gz.stats
    assert plain.lenhist == gz.lenhist
    assert plain.qualhist == gz.qualhist


def test_crlf_line_endings(tmp_path):
    recs = make_records(n=50)
    p = tmp_path / "crlf.fastq"
    p.write_bytes("".join(f"{h}\r\n{s}\r\n+\r\n{q}\r\n" for h, s, q in recs).encode())
    st = scan_fastq(p).stats
    assert st["reads"] == 50 and st["bad_records"] == 0 and st["max_len"] == 101


def test_max_reads_and_sample_block_names(tmp_path):
    p = write_fastq(tmp_path / "a.fastq", make_records(n=300))
    res = scan_fastq(p, max_reads=120, head_block=100)
    assert res.stats["reads"] == 120
    names = [n for n, _, _ in res.sample]
    assert names[0] == "H_0" and names[99] == "H_99" and names[100] == "R_100"
    assert names[-1] == "R_119"
    assert scan_fastq(p, keep_sample=False).sample == []


def test_merged_prefix_counted(tmp_path):
    recs = make_records(n=100, merged_every=4)                 # M_ após o espaço
    recs += [(f"@M_X{i}", "ACGT" * 10, "F" * 40) for i in range(5)]   # M_ no início
    recs += [(f"@MT_X{i}", "ACGT" * 10, "F" * 40) for i in range(3)]
    st = scan_fastq(write_fastq(tmp_path / "m.fastq", recs)).stats
    assert st["merged_prefix"] == 25 + 5 + 3


def test_sra_lite_qualities(tmp_path):
    rng = random.Random(3)
    recs = [(f"@SRR1234567.{i + 1} {i + 1}/1", _rand_seq(rng, 50),
             "".join(rng.choice("?$") for _ in range(50))) for i in range(200)]
    res = scan_fastq(write_fastq(tmp_path / "SRR1234567.fastq", recs))
    assert set(res.qualhist) == {ord("?"), ord("$")}
    assert res.stats["illumina_named"] == 0
    assert res.stats["spot_named"] == 200 and res.stats["spot_gaps"] == 0
    row = classify(res.stats, res.lenhist, res.qualhist)
    assert "A_SRA_Lite_qualities" in row["flags"]
    assert row["eager_ready"] == "False"


def test_truncated_quality_on_last_record(tmp_path):
    recs = make_records(n=20)
    h, s, q = recs[-1]
    recs[-1] = (h, s, q[:30])
    st = scan_fastq(write_fastq(tmp_path / "t.fastq", recs)).stats
    assert st["reads"] == 19
    assert st["bad_records"] == 1


def test_truncated_after_header(tmp_path):
    recs = make_records(n=20)
    p = write_fastq(tmp_path / "t.fastq", recs, tail="@ERR0000001.21 HWI-ST575:222:X:6:1101:1:1/1\nACG")
    st = scan_fastq(p).stats
    assert st["reads"] == 20
    assert st["bad_records"] == 1


def test_truncated_gzip_member(tmp_path):
    p = write_fastq(tmp_path / "full.fastq.gz", make_records(n=400), gz=True)
    raw = p.read_bytes()
    cut = tmp_path / "cut.fastq.gz"
    cut.write_bytes(raw[: len(raw) // 2])
    # O início do arquivo basta quando max_reads cabe na parte íntegra.
    assert scan_fastq(cut, max_reads=50).stats["reads"] == 50
    # Comportamento atual para gzip local truncado antes de max_reads:
    # erro explícito (só URLs usam descompressão tolerante a truncamento).
    with pytest.raises(EOFError):
        scan_fastq(cut)


def test_shuffled_tiles_and_decreasing_spots(tmp_path):
    recs = make_records(n=400, shuffle_tiles=True)
    recs = recs[::-1]   # números de spot decrescentes
    st = scan_fastq(write_fastq(tmp_path / "s.fastq", recs)).stats
    assert st["tile_transitions"] / st["illumina_named"] > 0.1
    assert st["tile_decreases"] > 0
    assert st["spot_decreases"] == 399


def test_write_roundtrip(tmp_path):
    res = scan_fastq(write_fastq(tmp_path / "a.fastq", make_records(n=50)))
    prefix = tmp_path / "out"
    res.write(prefix)
    for ext in ("stats.tsv", "lenhist.tsv", "qualhist.tsv", "sample.fq"):
        assert (tmp_path / f"out.{ext}").exists()
    kv = read_kv(tmp_path / "out.stats.tsv")
    assert kv["reads"] == "50" and kv["adapter_truseq13"] == "25"
    assert read_hist(tmp_path / "out.lenhist.tsv") == {101: 50}
    assert read_hist(tmp_path / "out.qualhist.tsv") == res.qualhist
    assert (tmp_path / "out.sample.fq").read_text().startswith("@H_0\n")
    assert read_kv(None) == {} and read_hist("") == {}


# ------------------------------------------------------------
# Identificação pelo nome
# ------------------------------------------------------------

@pytest.mark.parametrize("name,run,mate,ind", [
    ("UC12_12__ERR4017942_1.fastq.gz", "ERR4017942", "1", "UC12_12"),
    ("UC12_12__ERR4017942_2.fastq.gz", "ERR4017942", "2", "UC12_12"),
    ("125__SRR5031475.fastq.gz", "SRR5031475", "", "125"),
    ("/data/raw/PRJEB37726/I1__DRR123456_1.fq", "DRR123456", "1", "I1"),
    ("ERR966314.fastq", "ERR966314", "", ""),
    ("https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR401/002/ERR4017942/ERR4017942_1.fastq.gz",
     "ERR4017942", "1", ""),
    ("sample.bam", "", "", ""),
    ("XERR1234567.fastq", "", "", ""),     # sem fronteira antes do acesso
    ("ERR12345.fastq", "", "", ""),        # menos de 6 dígitos
])
def test_name_parsers(name, run, mate, ind):
    assert run_accession_from_name(name) == run
    assert mate_from_name(name) == mate
    assert individual_from_name(name) == ind


def test_remote_head_waits_when_refused_and_stops_when_missing(monkeypatch):
    import io
    import urllib.error

    from gaia.rawness import scan

    def server(*answers):
        queue = list(answers)

        def urlopen(req, timeout):
            a = queue.pop(0)
            if isinstance(a, int):
                raise urllib.error.HTTPError("u", a, "x", {}, None)
            if isinstance(a, Exception):
                raise a
            return a if isinstance(a, io.BytesIO) else io.BytesIO(a)
        monkeypatch.setattr(scan.urllib.request, "urlopen", urlopen)
        return queue

    waits = []
    server(403, urllib.error.URLError("refused"), b"abcdef")
    assert scan._fetch_head("https://x/y", 3, 1, waits.append) == b"abcd" and waits == [3, 6]
    left = server(404, b"abc")
    with pytest.raises(urllib.error.HTTPError):
        scan._fetch_head("https://x/y", 3, 1, waits.append)
    assert len(left) == 1 and waits == [3, 6]
    server(*[403] * 6)
    with pytest.raises(urllib.error.HTTPError):
        scan._fetch_head("https://x/y", 3, 1, waits.append)
    server(b"<html>busy</html>", b"\x1f\x8bxyz")
    assert scan._fetch_head("https://x/y.fastq.gz", 3, 1, waits.append) == b"\x1f\x8bxy"
    cut = io.BytesIO(b"\x1f\x8b")
    cut.headers = {"Content-Length": "4"}
    server(cut, b"\x1f\x8bxyz")
    assert scan._fetch_head("https://x/y.fastq.gz", 3, 1, waits.append) == b"\x1f\x8bxy"

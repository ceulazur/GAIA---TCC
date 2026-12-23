"""Testes de gaia.rawness.scout (sem rede: as respostas são simuladas)."""

import json
import urllib.error

import pytest

from gaia.rawness.scout import (
    ENA_FIELDS, ArchiveScout, ReplyError, aligned_share, derive, parse_ena, parse_sra,
    read_records, write_records,
)

BAM, FQ, GONE = "ERR1000001", "ERR1000002", "ERR1000009"


def ena_tsv(*runs):
    rows = ["\t".join(ENA_FIELDS)]
    for r in runs:
        d = {"run_accession": r, "library_layout": "SINGLE", "study_accession": "PRJEB1",
             "fastq_ftp": f"ftp.sra.ebi.ac.uk/vol1/fastq/{r}.fastq.gz",
             "submitted_format": "BAM;BAI" if r == BAM else "FASTQ",
             "submitted_ftp": f"ftp.sra.ebi.ac.uk/x/S1.rmdup.bam" if r == BAM else "ftp.sra.ebi.ac.uk/x/S2.fq.gz"}
        rows.append("\t".join(d.get(k, "") for k in ENA_FIELDS))
    return ("\n".join(rows) + "\n").encode()


def sra_xml(*runs, aligned=1000, spots=1000, layout="SINGLE"):
    body = ""
    for r in runs:
        aln = (f'<Table name="PRIMARY_ALIGNMENT"><Statistics source="meta"><Rows count="{aligned}"/></Statistics></Table>'
               if r == BAM else "")
        body += (f'<EXPERIMENT_PACKAGE><EXPERIMENT><LIBRARY_LAYOUT><{layout}/></LIBRARY_LAYOUT></EXPERIMENT>'
                 f'<RUN_SET><RUN accession="{r}"><SRAFiles><SRAFile filename="{r}.orig" supertype="Original" '
                 f'semantic_name="bam"/></SRAFiles><Databases><Database>{aln}<Table name="SEQUENCE">'
                 f'<Statistics source="meta"><Rows count="{spots}"/></Statistics></Table></Database></Databases>'
                 f'</RUN></RUN_SET></EXPERIMENT_PACKAGE>')
    return f"<EXPERIMENT_PACKAGE_SET>{body}</EXPERIMENT_PACKAGE_SET>".encode()


class Net:
    """Servidor simulado; ``script`` intercepta chamadas (url, runs, n) antes da resposta normal."""

    def __init__(self, known=(BAM, FQ), script=None):
        self.known, self.script, self.log = set(known), script, []

    def __call__(self, url, params):
        ena = "ebi.ac.uk" in url
        runs = params["includeAccessions" if ena else "id"].split(",")
        self.log.append(("ena" if ena else "sra", runs))
        if self.script:
            r = self.script("ena" if ena else "sra", runs, len(self.log))
            if isinstance(r, Exception):
                raise r
            if r is not None:
                return r
        hit = [r for r in runs if r in self.known]
        return ena_tsv(*hit) if ena else sra_xml(*hit)


def http(code):
    return urllib.error.HTTPError("u", code, "x", {}, None)


def scout(tmp_path, net, **kw):
    return ArchiveScout(cache_dir=tmp_path / "c", post=net, sleep=lambda s: None, **kw)


def test_lookup_derives_archive_fields(tmp_path):
    recs = scout(tmp_path, Net()).lookup([BAM, FQ])
    b, f = recs[BAM], recs[FQ]
    assert (b["meta_submitted_bam"], b["sra_aligned_share"]) == ("True", "1.000000")
    assert b["meta_filename_tokens"] == "dedup"
    assert (f["meta_submitted_bam"], f["meta_submitted_fastq"], f["sra_aligned_share"]) == ("False", "True", "")
    assert b["head_url"].startswith("https://ftp.sra.ebi.ac.uk/")


def test_cache_is_reused_and_refresh_ignores_it(tmp_path):
    scout(tmp_path, Net()).lookup([BAM])
    net = Net()
    s = scout(tmp_path, net)
    assert s.lookup([BAM])[BAM]["ena_status"] == "ok"
    assert net.log == [] and s.stats["cache_hits"] == 1
    scout(tmp_path, net, refresh=True).lookup([BAM])
    assert len(net.log) == 2


def test_corrupt_cache_entry_is_fetched_again(tmp_path):
    s = scout(tmp_path, Net())
    s.lookup([BAM])
    s._cache_path(BAM).write_text("{broken")
    net = Net()
    assert scout(tmp_path, net).lookup([BAM])[BAM]["ena_status"] == "ok"
    assert net.log


def test_failure_is_reported_and_never_cached(tmp_path):
    net = Net(script=lambda src, runs, n: http(503))
    s = scout(tmp_path, net, attempts=3)
    rec = s.lookup([BAM])[BAM]
    assert rec["ena_status"] == rec["sra_status"] == "error:HTTP503"
    assert rec["meta_no_fastq"] == "False"          # sem resposta não se afirma que falta
    assert len(net.log) == 6 and not s._cache_path(BAM).exists()


def test_partial_failure_is_not_cached(tmp_path):
    s = scout(tmp_path, Net(script=lambda src, runs, n: http(500) if src == "sra" else None))
    rec = s.lookup([BAM])[BAM]
    assert rec["ena_status"] == "ok" and rec["sra_status"].startswith("error")
    assert not s._cache_path(BAM).exists()


def test_transient_error_is_retried(tmp_path):
    net = Net(script=lambda src, runs, n: http(429) if n == 1 else None)
    assert scout(tmp_path, net).lookup([BAM])[BAM]["ena_status"] == "ok"


def test_empty_ena_reply_is_confirmed_once(tmp_path):
    net = Net(script=lambda src, runs, n: b"" if n == 1 else None)
    assert scout(tmp_path, net).lookup([BAM])[BAM]["ena_status"] == "ok"


def test_unknown_run_does_not_sink_the_batch(tmp_path):
    """O efetch recusa (400) o lote inteiro quando um acesso não existe."""

    net = Net(script=lambda src, runs, n: http(400) if src == "sra" and GONE in runs else None)
    recs = scout(tmp_path, net).lookup([BAM, GONE, FQ])
    assert recs[BAM]["sra_status"] == recs[FQ]["sra_status"] == "ok"
    assert recs[GONE]["ena_status"] == recs[GONE]["sra_status"] == "not_found"


def test_offline_uses_only_the_cache(tmp_path):
    scout(tmp_path, Net()).lookup([BAM])
    net = Net()
    recs = scout(tmp_path, net, offline=True, refresh=True).lookup([BAM, FQ])
    assert net.log == []
    assert recs[BAM]["ena_status"] == "ok" and recs[FQ]["ena_status"] == "error:offline"


def test_batches_and_order(tmp_path):
    runs = [f"ERR20000{i:02d}" for i in range(7)]
    net = Net(known=runs)
    assert list(scout(tmp_path, net, batch=3).lookup(runs + runs[:2])) == runs
    assert [len(r) for s, r in net.log if s == "ena"] == [3, 3, 1]


@pytest.mark.parametrize("bad", ["ERR1", "PRJEB1", "../../etc/passwd", "ERR1000001,ERR1000002", ""])
def test_invalid_accession_is_refused(tmp_path, bad):
    with pytest.raises(ValueError):
        scout(tmp_path, Net()).lookup([bad])


def test_replies_that_are_not_the_table_are_rejected():
    with pytest.raises(ReplyError):
        parse_ena(b"<html>busy</html>", [BAM])
    with pytest.raises(ReplyError):
        parse_sra(b"<eFetchResult/>", [BAM])
    with pytest.raises(ReplyError):
        parse_sra(b"not xml", [BAM])
    with pytest.raises(ReplyError):
        parse_sra(b'<!DOCTYPE x [<!ENTITY a "b">]><EXPERIMENT_PACKAGE_SET/>', [BAM])
    assert parse_ena(ena_tsv(BAM, FQ), [BAM]).keys() == {BAM}      # runs não pedidos são ignorados


@pytest.mark.parametrize("layout,spots,aln,want", [
    ("SINGLE", "100", "100", "1.000000"), ("PAIRED", "100", "200", "1.000000"),
    ("PAIRED", "100", "100", "0.500000"), ("", "100", "100", ""), ("SINGLE", "0", "0", ""),
    ("SINGLE", "100", "", ""),
])
def test_aligned_share(layout, spots, aln, want):
    assert aligned_share({"library_layout": layout, "sra_spots": spots, "sra_primary_alignments": aln}) == want


def test_head_url_only_from_ebi():
    assert derive({"run_accession": BAM, "fastq_ftp": "evil.example/x_1.fastq.gz"})["head_url"] == ""
    assert derive({"run_accession": BAM, "fastq_ftp": "a.ebi.ac.uk/x_2.fastq.gz;a.ebi.ac.uk/x_1.fastq.gz"}
                  )["head_url"].endswith("x_1.fastq.gz")


def test_records_round_trip(tmp_path):
    recs = scout(tmp_path, Net()).lookup([BAM])
    write_records(recs.values(), tmp_path / "r.tsv")
    back = read_records(tmp_path / "r.tsv")[BAM]
    assert back["sra_aligned_share"] == "1.000000" and back["meta_submitted_bam"] == "True"
    json.dumps(back)

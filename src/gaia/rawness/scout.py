"""Archive Scout (Tier 0): o que o ENA e o SRA registram sobre cada run.

Porta de ``rawaudit/bin/tier0_metadata.py`` com consultas em lote, novas
tentativas, validação da resposta e cache local por acesso. Não lê
nenhuma leitura: só registros do arquivo público.

Cada registro usa as chaves que ``rules.classify`` já aceita como
``tier0`` (``meta_submitted_bam``, ``submitted_format``, ...), mais a
fração alinhada segundo o SRA (``sra_aligned_share``).

Situação de cada fonte (``ena_status``/``sra_status``): ``ok``,
``not_found`` ou ``error:<motivo>``. Só registros completos (``ok`` nas
duas) vão para o cache: uma falha de rede nunca vira resposta guardada.
"""

from __future__ import annotations

import csv
import io
import json
import os
import re
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

from datetime import datetime, timezone
from pathlib import Path

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
SRA_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ENA_FIELDS = (
    "run_accession", "study_accession", "sample_accession", "sample_alias", "library_name",
    "library_layout", "library_strategy", "library_selection", "instrument_model", "read_count",
    "base_count", "fastq_ftp", "fastq_bytes", "fastq_md5", "submitted_ftp", "submitted_format",
    "submitted_bytes", "first_public",
)
RUN_FULL_RE = re.compile(r"[EDS]RR\d{6,}")
CACHE_VERSION = 1

# Palavras de processamento em nomes de arquivos submetidos (rawaudit, sem mudança).
TOKENS = {
    "dedup": r"(rmdup|dedup|uniq|markdup|rmdups|nodup)", "realigned": r"realign",
    "md_tag": r"[._]md[._]", "sorted": r"sort",
    "mapq_filtered": r"(q2[05]|q30|mq2[05]|mq30|mapq)", "filtered": r"(filt|clean)", "pmd": r"pmd",
    "trimmed": r"(trim|clip)", "merged": r"(merged|collapsed)",
    "mapped": r"(mapped|aligned|\.hs37d5|hg19|grch3[78]|hg38|b37)",
}

RECORD_COLUMNS = [
    *ENA_FIELDS, "sra_original_files", "sra_file_types", "sra_layout", "sra_spots",
    "sra_primary_alignments", "sra_aligned_share", "submitted_file_names", "meta_submitted_bam",
    "meta_submitted_fastq", "meta_filename_tokens", "meta_no_fastq", "head_url",
    "ena_status", "sra_status", "fetched_at",
]


class ReplyError(RuntimeError):
    """O servidor respondeu algo que não pode ser usado (nova tentativa)."""


def default_cache_dir() -> Path:
    base = os.environ.get("GAIA_CACHE_DIR") or Path.home() / ".cache" / "gaia"
    return Path(base) / "archive_scout"


def http_post(url: str, params: dict, timeout: int = 60) -> bytes:
    data = urllib.parse.urlencode(params).encode()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "gaia-rawness"})
    with urllib.request.urlopen(req, timeout=timeout) as r:   # noqa: S310 (URLs fixas acima)
        return r.read()


def parse_ena(body: bytes, wanted) -> dict:
    """TSV do ENA -> {run: campos}. Rejeita respostas que não sejam a tabela pedida."""

    text = body.decode("utf-8", "replace")
    if not text.strip():
        return {}
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if "run_accession" not in (reader.fieldnames or []):
        raise ReplyError(f"resposta do ENA sem run_accession: {text[:80]!r}")
    wanted = set(wanted)
    return {r["run_accession"]: {k: (r.get(k) or "") for k in ENA_FIELDS}
            for r in reader if r["run_accession"] in wanted}


def parse_sra(body: bytes, wanted) -> dict:
    """XML do efetch -> {run: arquivos originais, layout e contagens de alinhamento}."""

    if b"<!ENTITY" in body:
        raise ReplyError("XML do SRA com entidades não é aceito")
    try:
        root = ET.fromstring(body)
    except ET.ParseError as e:
        raise ReplyError(f"XML do SRA inválido: {e}") from e
    if root.tag != "EXPERIMENT_PACKAGE_SET":
        raise ReplyError(f"resposta inesperada do SRA: <{root.tag}>")
    wanted = set(wanted)
    out = {}
    for pkg in root.iter("EXPERIMENT_PACKAGE"):
        lay = pkg.find(".//LIBRARY_LAYOUT")
        layout = lay[0].tag if lay is not None and len(lay) else ""
        for run in pkg.iter("RUN"):
            acc = run.get("accession", "")
            if acc not in wanted:
                continue
            files = list(run.iter("SRAFile"))
            rows = {}
            for t in run.iter("Table"):
                n = t.find("./Statistics/Rows")
                if n is not None and str(n.get("count", "")).isdigit():
                    rows[t.get("name")] = int(n.get("count"))
            out[acc] = {
                "sra_original_files": ";".join(f.get("filename") or "" for f in files
                                               if f.get("supertype") == "Original"),
                "sra_file_types": ";".join(sorted({f.get("semantic_name") for f in files if f.get("semantic_name")})),
                "sra_layout": layout,
                "sra_spots": str(rows.get("SEQUENCE", "")),
                "sra_primary_alignments": str(rows.get("PRIMARY_ALIGNMENT", "")),
            }
    return out


def aligned_share(rec: dict) -> str:
    """Alinhamentos primários / leituras esperadas; '' quando o SRA não informa."""

    spots, aln = rec.get("sra_spots") or "", rec.get("sra_primary_alignments") or ""
    layout = (rec.get("library_layout") or rec.get("sra_layout") or "").upper()
    if not (spots.isdigit() and aln.isdigit() and int(spots) > 0) or layout not in ("SINGLE", "PAIRED"):
        return ""
    return f"{int(aln) / (int(spots) * (2 if layout == 'PAIRED' else 1)):.6f}"


def derive(rec: dict) -> dict:
    """Acrescenta os campos ``meta_*``, a fração alinhada e a URL de leitura parcial."""

    fmt = rec.get("submitted_format", "").upper()
    names = [u.rsplit("/", 1)[-1] for u in rec.get("submitted_ftp", "").split(";") if u]
    names += [x for x in rec.get("sra_original_files", "").split(";") if x and x not in names]
    low = [n.lower() for n in names]
    urls = [u for u in rec.get("fastq_ftp", "").split(";") if u]
    pick = [u for u in urls if u.endswith("_1.fastq.gz")] or urls
    host = pick[0].split("/", 1)[0] if pick else ""
    rec["submitted_file_names"] = ";".join(names)
    rec["meta_submitted_bam"] = str("BAM" in fmt or "CRAM" in fmt or any(n.endswith((".bam", ".cram")) for n in low))
    rec["meta_submitted_fastq"] = str("FASTQ" in fmt or any(
        n.endswith((".fq", ".fastq", ".fq.gz", ".fastq.gz")) for n in low))
    rec["meta_filename_tokens"] = ";".join(sorted(k for k, p in TOKENS.items() if any(re.search(p, n) for n in low)))
    # Sem resposta do ENA não se sabe se há FASTQ: não afirmar que falta.
    rec["meta_no_fastq"] = str(rec.get("ena_status") == "ok" and not urls)
    rec["head_url"] = "https://" + pick[0] if host.endswith(".ebi.ac.uk") else ""
    rec["sra_aligned_share"] = aligned_share(rec)
    return rec


class ArchiveScout:
    """Consulta ENA e SRA em lotes, com cache por run."""

    def __init__(self, cache_dir=None, offline=False, refresh=False, batch=100, attempts=4,
                 pause=0.4, post=http_post, sleep=time.sleep):
        self.cache_dir = Path(cache_dir) if cache_dir else default_cache_dir()
        self.offline, self.refresh = offline, refresh
        self.batch, self.attempts, self.pause = batch, attempts, pause
        self.post, self.sleep = post, sleep
        self.stats = {"cache_hits": 0, "requests": 0, "bytes": 0}

    # -- cache ----------------------------------------------------
    def _cache_path(self, run: str) -> Path:
        return self.cache_dir / run[:6] / f"{run}.json"

    def _cached(self, run: str) -> dict | None:
        try:
            d = json.loads(self._cache_path(run).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return None
        if d.get("cache_version") != CACHE_VERSION or d.get("record", {}).get("run_accession") != run:
            return None
        return derive(d["record"])

    def _store(self, rec: dict) -> None:
        path = self._cache_path(rec["run_accession"])
        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump({"cache_version": CACHE_VERSION, "record": rec}, fh)
        os.replace(tmp, path)   # escrita atômica: tarefas paralelas não veem arquivo parcial

    # -- rede -----------------------------------------------------
    def _query(self, url, params, runs, parse, empty_is_error):
        """Uma consulta com novas tentativas. Devolve (achados, erro)."""

        err = ""
        for attempt in range(self.attempts):
            if attempt:
                self.sleep(2 ** attempt)
            elif self.stats["requests"]:
                self.sleep(self.pause)
            self.stats["requests"] += 1
            try:
                body = self.post(url, params)
                self.stats["bytes"] += len(body)
                found = parse(body, runs)
                if found or not empty_is_error or attempt:
                    return found, ""
                err = "empty"      # o ENA às vezes responde 200 vazio sob carga: confirma uma vez
            except urllib.error.HTTPError as e:
                err = f"HTTP{e.code}"
                if e.code < 500 and e.code != 429:
                    break          # pedido recusado: repetir não ajuda
            except (OSError, ReplyError) as e:
                err = type(e).__name__
        return {}, err

    def _ena(self, runs):
        params = {"result": "read_run", "includeAccessionType": "run", "format": "tsv",
                  "limit": "0", "fields": ",".join(ENA_FIELDS), "includeAccessions": ",".join(runs)}
        return self._query(ENA_URL, params, runs, parse_ena, True)

    def _sra(self, runs):
        params = {"db": "sra", "rettype": "full", "retmode": "xml", "id": ",".join(runs)}
        found, err = self._query(SRA_URL, params, runs, parse_sra, False)
        if err == "HTTP400" and len(runs) > 1:
            # Um acesso inexistente derruba o lote inteiro no efetch: divide para isolá-lo.
            mid = len(runs) // 2
            parts = [self._sra(runs[:mid]), self._sra(runs[mid:])]
            return {**parts[0][0], **parts[1][0]}, {**self._errs(runs[:mid], parts[0]), **self._errs(runs[mid:], parts[1])}
        return found, "" if err == "HTTP400" else err

    @staticmethod
    def _errs(runs, part):
        err = part[1]
        return err if isinstance(err, dict) else ({r: err for r in runs} if err else {})

    # -- consulta -------------------------------------------------
    def study_runs(self, study: str) -> list[str]:
        """Runs públicos de um estudo (PRJ.../ERP.../SRP...) segundo o ENA."""

        if not re.fullmatch(r"PRJ[A-Z]{2}\d+|[EDS]RP\d{6,}", study):
            raise ValueError(f"acesso de estudo inválido: {study!r}")
        if self.offline:
            raise ValueError("a lista de runs de um estudo exige rede (sem --offline)")

        def parse(body, _):
            text = body.decode("utf-8", "replace")
            if text.strip() and not text.startswith("run_accession"):
                raise ReplyError("resposta do ENA sem run_accession")
            return [r for r in (ln.split("\t")[0].strip() for ln in text.splitlines()) if RUN_FULL_RE.fullmatch(r)]

        params = {"result": "read_run", "includeAccessionType": "study", "includeAccessions": study,
                  "fields": "run_accession", "format": "tsv", "limit": "0"}
        runs, err = self._query(ENA_URL, params, [], parse, True)
        if err:
            raise RuntimeError(f"ENA não devolveu os runs de {study}: {err}")
        return sorted(set(runs))

    def lookup(self, runs) -> dict:
        """{run: registro} para todos os runs pedidos (nunca omite um run)."""

        runs = list(dict.fromkeys(runs))
        bad = [r for r in runs if not RUN_FULL_RE.fullmatch(r)]
        if bad:
            raise ValueError(f"acesso de run inválido: {bad[:3]}")
        out, todo = {}, []
        for r in runs:
            rec = None if self.refresh and not self.offline else self._cached(r)
            if rec:
                self.stats["cache_hits"] += 1
                out[r] = rec
            else:
                todo.append(r)
        if self.offline:
            for r in todo:
                out[r] = derive({"run_accession": r, "ena_status": "error:offline", "sra_status": "error:offline"})
            return {r: out[r] for r in runs}
        for i in range(0, len(todo), self.batch):
            chunk = todo[i:i + self.batch]
            ena, ena_err = self._ena(chunk)
            missing = [r for r in chunk if r not in ena]
            if ena and missing:                      # resposta parcial: confirma os que faltaram
                extra, ena_err = self._ena(missing)
                ena.update(extra)
            sra, sra_err = self._sra(chunk)
            sra_errs = self._errs(chunk, (sra, sra_err))
            now = datetime.now(timezone.utc).isoformat(timespec="seconds")
            for r in chunk:
                rec = {"run_accession": r, **ena.get(r, {}), **sra.get(r, {}), "fetched_at": now}
                rec["ena_status"] = "ok" if r in ena else (f"error:{ena_err}" if ena_err else "not_found")
                rec["sra_status"] = "ok" if r in sra else (f"error:{sra_errs[r]}" if sra_errs.get(r) else "not_found")
                derive(rec)
                if rec["ena_status"] == rec["sra_status"] == "ok":
                    self._store(rec)
                out[r] = rec
        return {r: out[r] for r in runs}


def write_records(records, path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=RECORD_COLUMNS, delimiter="\t", restval="", extrasaction="ignore")
        w.writeheader()
        w.writerows(records)


def read_records(path) -> dict:
    with open(path, newline="") as fh:
        return {r["run_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}

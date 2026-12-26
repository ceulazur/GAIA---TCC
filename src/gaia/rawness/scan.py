"""Tier 2: leitura do início de um FASTQ, sem referência.

Porta em Python do modo *head* do ``fqscan.c`` (rawaudit). Lê os
primeiros ``max_reads`` registros de um arquivo local (``.fastq``,
``.fastq.gz``, ``.bam`` via ``samtools fastq``) ou de uma URL (requisição
HTTP com ``Range``) e devolve as mesmas chaves de ``<id>.stats.tsv``,
além dos histogramas de comprimento e de qualidade.

Os nomes das chaves são os do fqscan para que ``rules.classify`` aceite
indistintamente a saída do fqscan (modo full) ou desta leitura.
"""

from __future__ import annotations

import gzip
import io
import re
import shutil
import subprocess
import time
import urllib.request
import zlib

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path


TRUSEQ13 = "AGATCGGAAGAGC"
NEXTERA12 = "CTGTCTCTTATA"
RUN_RE = re.compile(r"(?<![A-Z0-9])([EDS]RR\d{6,})")
MATE_RE = re.compile(r"_([12])\.(?:fastq|fq)(?:\.gz)?$")


@dataclass
class ScanResult:
    """Resultado de uma leitura (equivale a stats + lenhist + qualhist)."""

    stats: dict = field(default_factory=dict)
    lenhist: dict = field(default_factory=dict)
    qualhist: dict = field(default_factory=dict)
    sample: list = field(default_factory=list)   # [(nome, seq, qual)] para mapeamento
    bytes_read: int = 0   # custo da leitura; fora de stats, que descreve só o conteúdo

    def write(self, prefix: str | Path, sample_fastq: bool = True) -> None:
        """Escreve os arquivos no formato do fqscan."""

        prefix = str(prefix)
        with open(f"{prefix}.stats.tsv", "w") as fh:
            for k, v in self.stats.items():
                fh.write(f"{k}\t{v}\n")
        with open(f"{prefix}.lenhist.tsv", "w") as fh:
            for k in sorted(self.lenhist):
                fh.write(f"{k}\t{self.lenhist[k]}\n")
        with open(f"{prefix}.qualhist.tsv", "w") as fh:
            for k in sorted(self.qualhist):
                fh.write(f"{k}\t{self.qualhist[k]}\n")
        if sample_fastq:
            with open(f"{prefix}.sample.fq", "w") as fh:
                for name, s, q in self.sample:
                    fh.write(f"@{name}\n{s}\n+\n{q}\n")


# ------------------------------------------------------------
# Identificação do arquivo
# ------------------------------------------------------------

def run_accession_from_name(name: str) -> str:
    """Extrai ERR/SRR/DRR de um nome de arquivo ou URL ('' se ausente)."""

    m = RUN_RE.findall(Path(str(name)).name) or RUN_RE.findall(str(name))
    return m[-1] if m else ""


def mate_from_name(name: str) -> str:
    """'1', '2' ou '' (single-end / desconhecido)."""

    m = MATE_RE.search(str(name))
    return m.group(1) if m else ""


def individual_from_name(name: str) -> str:
    """Convenção do adna_clinical: ``<individuo>__<RUN>[_1|_2].fastq.gz``."""

    base = Path(str(name)).name
    return base.split("__", 1)[0] if "__" in base else ""


# ------------------------------------------------------------
# Fontes de leitura
# ------------------------------------------------------------

REFUSED = (403, 429, 500, 502, 503, 504)        # o ENA responde 403 quando limita o ritmo
RETRY_PAUSES = (3, 6, 12, 30, 60)


def _fetch_head(url: str, head_bytes: int, timeout: int, sleep=time.sleep, tail: bool = False) -> bytes:
    """Início (ou fim, com ``tail``) de um arquivo remoto; espera cada vez mais quando o servidor recusa."""

    req = urllib.request.Request(url, headers={
        "Range": f"bytes=-{head_bytes}" if tail else f"bytes=0-{head_bytes}"})
    for pause in (*RETRY_PAUSES, None):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:   # noqa: S310 (URL do arquivo público)
                raw = r.read(head_bytes + 1)
                sent = getattr(r, "headers", {}).get("Content-Length") or "0"
            if len(raw) < min(int(sent), head_bytes + 1):
                # ``read(n)`` não avisa quando a conexão cai no meio.
                raise ConnectionError(f"resposta incompleta ({len(raw)} de {sent} bytes): {url}")
            if url.endswith(".gz") and raw[:2] != b"\x1f\x8b":
                # Página de erro ou dado estragado com status 200: não pode virar "leituras".
                raise ConnectionError(f"the answer is not a gzip file: {url}")
            return raw
        except OSError as e:                       # HTTPError, URLError e queda no meio da leitura
            if pause is None or getattr(e, "code", 503) not in REFUSED:
                raise
            sleep(pause)
    raise AssertionError("unreachable")


def _open_text(path: str, head_bytes: int, timeout: int = 120):
    """Abre a fonte como texto FASTQ; devolve (texto, função com os bytes lidos da fonte)."""

    p = str(path)
    if p.startswith(("http://", "https://", "ftp://")):
        if p.startswith("ftp://"):
            p = "https://" + p[len("ftp://"):]
        raw = _fetch_head(p, head_bytes, timeout)
        if raw[:2] == b"\x1f\x8b":
            # Fluxo gzip truncado: descomprime o que houver.
            d = zlib.decompressobj(16 + zlib.MAX_WBITS)
            data = d.decompress(raw)
        else:
            data = raw
        return io.StringIO(data.decode("ascii", "replace")), lambda: len(raw)
    if p.endswith((".bam", ".cram")):
        if not shutil.which("samtools"):
            raise RuntimeError("samtools not found: needed to read BAM/CRAM")
        proc = subprocess.Popen(
            ["samtools", "fastq", "-0", "/dev/stdout", p],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
        )
        # Lê só o necessário em memória e encerra o processo (sem deixar órfãos).
        lines = []
        for i, line in enumerate(proc.stdout):
            lines.append(line)
            if i >= head_bytes // 50:
                break
        proc.kill()
        proc.wait()
        # samtools lê por conta própria: não há contagem de bytes do BAM.
        return io.StringIO("".join(lines)), lambda: ""
    src = open(p, "rb")
    magic = src.read(2)
    src.seek(0)
    stream = gzip.GzipFile(fileobj=src) if magic == b"\x1f\x8b" else src
    return _Text(stream, src), src.tell


class _Text(io.TextIOWrapper):
    """Texto sobre ``stream`` que também fecha o arquivo de origem (GzipFile não fecha)."""

    def __init__(self, stream, src):
        super().__init__(stream, encoding="ascii", errors="replace")
        self._src = src

    def close(self):
        super().close()
        self._src.close()


# ------------------------------------------------------------
# Leitura
# ------------------------------------------------------------

def _illumina_lane_tile(header: str):
    """(lane, tile) de um cabeçalho Illumina, como no fqscan; None se ausente."""

    for tok in header[1:].split():
        c = tok.count(":")
        if c >= 4:
            f = []
            for part in tok.split(":")[:16]:
                try:
                    f.append(int(part))
                except ValueError:
                    f.append(-1)
            if len(f) >= 7 and f[1] >= 0 and f[3] >= 0 and f[4] >= 0:
                return f[3], f[4]
            if len(f) >= 5 and f[1] >= 0 and f[2] >= 0:
                return f[1], f[2]
        elif c == 2:
            first = tok.split(":", 1)[0]
            if first.isdigit():
                return 0, int(first)
    return None


def scan_fastq(
    path: str | Path,
    max_reads: int = 20000,
    head_block: int = 5000,
    head_bytes: int = 8_000_000,
    keep_sample: bool = True,
) -> ScanResult:
    """Lê os primeiros ``max_reads`` registros e calcula os marcadores do Tier 2.

    A amostra devolvida segue os nomes do fqscan (``H_i`` para o bloco
    inicial e ``R_i`` para o restante), de modo que ``markers`` possa
    calcular a ordem do arquivo após o mapeamento.
    """

    fh, bytes_read = _open_text(str(path), head_bytes)
    n_bytes = 0
    n = bases = uniform = ad_tru = ad_tru3 = ad_nex = polyg = n_n = 0
    merged = ill = trans = decr = blocks = bad = 0
    spot_named = spot_dec = spot_gap = 0
    pspot = -1
    plane = ptile = None
    lenh: Counter = Counter()
    qh: Counter = Counter()
    dup = set()
    dup_k = 0
    sample = []
    first = ""
    try:
        while n < max_reads:
            h = fh.readline()
            if not h:
                break
            s = fh.readline()
            plus = fh.readline()
            q = fh.readline()
            if not q or not h.startswith("@") or not plus.startswith("+"):
                bad += 1
                break
            h, s, q = h.rstrip("\r\n"), s.rstrip("\r\n").upper(), q.rstrip("\r\n")
            if len(q) != len(s):
                # Último registro truncado por Range/gzip parcial.
                bad += 1
                break
            if n == 0:
                first = h[:511]
            L = len(s)
            bases += L
            lenh[min(L, 1024)] += 1
            qh.update(ord(c) for c in q if ord(c) < 128)
            uniform += int(len(set(q)) <= 1)
            if TRUSEQ13 in s:
                ad_tru += 1
            if L >= 13 and s.endswith(TRUSEQ13):
                ad_tru3 += 1
            if NEXTERA12 in s:
                ad_nex += 1
            if L >= 20 and s[-20:] == "G" * 20:
                polyg += 1
            n_n += s.count("N")
            name = h[1:]
            rest = h.split(" ", 1)[1] if " " in h else ""
            if name.startswith(("M_", "MT_")) or rest.startswith(("M_", "MT_")):
                merged += 1
            head_tok = h.split(" ", 1)[0]
            if "." in head_tok:
                tail = head_tok.split(".", 1)[1]
                digits = re.match(r"\d+", tail)
                if digits:
                    v = int(digits.group(0))
                    spot_named += 1
                    if pspot >= 0:
                        if v < pspot:
                            spot_dec += 1
                        elif v != pspot + 1:
                            spot_gap += 1
                    pspot = v
            lt = _illumina_lane_tile(h)
            if lt is not None:
                ill += 1
                if plane is None:
                    blocks = 1
                elif lt != (plane, ptile):
                    trans += 1
                    blocks += 1
                    if lt < (plane, ptile):
                        decr += 1
                plane, ptile = lt
            dup_k += 1
            dup.add(hash(s))
            if keep_sample:
                tag = "H" if n < head_block else "R"
                sample.append((f"{tag}_{n}", s, q))
            n += 1
    finally:
        try:
            n_bytes = bytes_read()
            fh.close()
        except Exception:   # pragma: no cover - fechamento de pipe
            pass

    lens = [k for k in lenh if k > 0]
    stats = {
        "reads": n,
        "bases": bases,
        "min_len": min(lens) if lens else 0,
        "max_len": max(lens) if lens else 0,
        "uniform_qual_reads": uniform,
        "adapter_truseq13": ad_tru,
        "adapter_truseq13_at3p": ad_tru3,
        "adapter_nextera12": ad_nex,
        "polyG20_3p": polyg,
        "N_bases": n_n,
        "merged_prefix": merged,
        "illumina_named": ill,
        "tile_transitions": trans,
        "tile_decreases": decr,
        "tile_blocks": blocks,
        "dup_sampled": dup_k,
        "dup_distinct": len(dup),
        "bad_records": bad,
        "spot_named": spot_named,
        "spot_decreases": spot_dec,
        "spot_gaps": spot_gap,
        "first_header": first.replace("\t", " "),
        "scanner": "gaia.rawness.scan",
        "scan_mode": "head",
    }
    return ScanResult(stats=stats, lenhist=dict(lenh), qualhist=dict(qh), sample=sample,
                      bytes_read=n_bytes or 0)


# ------------------------------------------------------------
# Leitura de arquivos já produzidos pelo fqscan / rawaudit
# ------------------------------------------------------------

def read_kv(path: str | Path | None) -> dict:
    """Lê um arquivo chave<TAB>valor (stats, markers, tier0)."""

    d: dict = {}
    if not path:
        return d
    with open(path) as fh:
        for line in fh:
            if "\t" in line:
                k, v = line.rstrip("\n").split("\t", 1)
                d[k] = v
    return d


def read_hist(path: str | Path | None) -> dict:
    d: dict = {}
    if not path:
        return d
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) == 2:
                d[int(parts[0])] = int(parts[1])
    return d

"""Tier 1: what the submitted BAM says about itself, without downloading it.

Used for runs that the archive serves without FASTQ. Four pieces, all small:

``header``  sort order, programs (``@PG``) with their command lines, reference;
``index``   ``.bai``/``.csi`` beside the BAM: it counts mapped and unmapped records,
            so it says exactly whether the unaligned reads were kept;
``sample``  the alignment records that follow the header in the bytes already read;
``tail``    without an index, the last records of a coordinate-sorted BAM, where the
            unaligned reads are.

Decision (``call_from_bam``)
----------------------------
- no unaligned record according to the index (or the tail): export (R3, or R4 when the header or the
  records show duplicate removal or a mapping-quality filter);
- no index, but a header command removed the unaligned reads: export, weaker evidence;
- unaligned reads kept and file not coordinate-sorted: the first records are a fair
  sample of the library, so they are classified like the head of a FASTQ;
- anything else stays ``R?``. In a coordinate-sorted BAM the unaligned reads come last,
  so its first records cannot show the original level.

CRAM is not decoded here: such runs stay open.
"""

from __future__ import annotations

import re
import struct
import tempfile
import zlib

from dataclasses import dataclass, field
from pathlib import Path

from .rules import classify, load_rules
from .scan import _fetch_head, scan_fastq
from .tags import EVIDENCE_RANK, RawnessCall, eager_role, tags_for

FIRST_BYTES = 1_000_000
MAX_HEADER_BYTES = 32_000_000       # some BAMs carry tens of thousands of @PG/@SQ lines
MAX_INDEX_BYTES = 64_000_000
TAIL_BYTES = 300_000
SAMPLE_RECORDS = 20000
MIN_SAMPLE = 1000                   # records needed to read a filter from the sample itself
MIN_UNALIGNED = 20
MAPQ_FILTER = 10                    # samtools view -q N counts as a filter from this N on
SEQ_CODE = "=ACMGRSVTWYHKDBN"
COMP = str.maketrans("ACGTN", "TGCAN")
CHR1 = {249250621: "GRCh37", 248956422: "GRCh38", 248387328: "CHM13v2", 247249719: "hg18"}


@dataclass
class BamInfo:
    sort_order: str = ""
    programs: list = field(default_factory=list)      # [{"PN":..., "VN":..., "CL":...}]
    read_groups: list = field(default_factory=list)
    reference: str = ""
    n_references: int = 0
    removed_unaligned: str = ""        # command that dropped unaligned reads
    removed_duplicates: str = ""
    mapq_filter: str = ""
    index_mapped: int | None = None
    index_unmapped: int | None = None
    records: list = field(default_factory=list)       # [(name, flag, mapq, seq, qual, ref, pos)]
    tail_records: int = 0               # 0 = the end of the file was not read
    tail_unaligned: int = 0
    bytes_read: int = 0
    notes: list = field(default_factory=list)

    @property
    def index_aligned_share(self) -> float | None:
        if self.index_mapped is None or not self.index_mapped + self.index_unmapped:
            return None
        return self.index_mapped / (self.index_mapped + self.index_unmapped)

    @property
    def sample_unaligned(self) -> int:
        return sum(bool(r[1] & 4) for r in self.records)

    def to_row(self) -> dict:
        share = self.index_aligned_share
        return {
            "sort_order": self.sort_order, "reference": self.reference, "n_references": self.n_references,
            "n_read_groups": len(self.read_groups),
            "programs": " > ".join(dict.fromkeys(
                p.get("PN") or p.get("ID", "") for p in self.programs)),
            "removed_unaligned": self.removed_unaligned, "removed_duplicates": self.removed_duplicates,
            "mapq_filter": self.mapq_filter,
            "index_mapped": "" if self.index_mapped is None else self.index_mapped,
            "index_unmapped": "" if self.index_unmapped is None else self.index_unmapped,
            "index_aligned_share": "" if share is None else f"{share:.6f}",
            "sample_records": len(self.records), "sample_unaligned": self.sample_unaligned,
            "tail_records": self.tail_records, "tail_unaligned": self.tail_unaligned,
            "bytes_read": self.bytes_read, "notes": ";".join(self.notes),
        }


# ------------------------------------------------------------
# Reading
# ------------------------------------------------------------

def _is_remote(path: str) -> bool:
    return path.startswith(("http://", "https://", "ftp://"))


def _head(path: str, n: int) -> tuple[bytes, bool]:
    """First ``n`` bytes and whether the file ends there."""

    if _is_remote(path):
        if path.startswith("ftp://"):
            path = "https://" + path[len("ftp://"):]
        raw = _fetch_head(path, n, 120)
    else:
        with open(path, "rb") as fh:
            raw = fh.read(n + 1)
    return raw[:n], len(raw) <= n


def _bgzf(raw: bytes) -> bytes:
    """Decompresses consecutive gzip members; an incomplete last member gives what it has."""

    out = []
    while raw[:2] == b"\x1f\x8b":
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            out.append(d.decompress(raw))
        except zlib.error:
            break
        if not d.eof:
            break
        raw = d.unused_data
    return b"".join(out)


def _header_end(data: bytes) -> tuple[str, list, int] | None:
    """(text, [(reference, length)], offset of the first record); None = not enough bytes."""

    if len(data) < 12:
        return None
    n_text = struct.unpack_from("<i", data, 4)[0]
    pos = 8 + n_text
    if len(data) < pos + 4:
        return None
    text = data[8:pos].split(b"\0", 1)[0].decode("utf-8", "replace")
    n_ref = struct.unpack_from("<i", data, pos)[0]
    pos += 4
    refs = []
    for _ in range(n_ref):
        if len(data) < pos + 4:
            return None
        n = struct.unpack_from("<i", data, pos)[0]
        if len(data) < pos + 8 + n:
            return None
        refs.append((data[pos + 4:pos + 3 + n].decode("ascii", "replace"),
                     struct.unpack_from("<i", data, pos + 4 + n)[0]))
        pos += 8 + n
    return text, refs, pos


def _records(data: bytes, pos: int, limit: int) -> list:
    """Primary records in original read orientation: (name, flag, mapq, seq, qual, ref, pos)."""

    out = []
    while len(out) < limit and len(data) >= pos + 4:
        size = struct.unpack_from("<i", data, pos)[0]
        if size < 32 or len(data) < pos + 4 + size:
            break
        ref, start, n_name, mapq, _, n_cigar, flag, n_seq = struct.unpack_from("<iiBBHHHi", data, pos + 4)
        p = pos + 36
        name = data[p:p + n_name - 1].decode("ascii", "replace")
        p += n_name + 4 * n_cigar
        packed = data[p:p + (n_seq + 1) // 2]
        seq = "".join(SEQ_CODE[b >> 4] + SEQ_CODE[b & 15] for b in packed)[:n_seq]
        p += len(packed)
        qual = "".join(chr(min(q, 93) + 33) for q in data[p:p + n_seq])
        if flag & 0x10:
            seq, qual = seq.translate(COMP)[::-1], qual[::-1]
        if not flag & 0x900:
            out.append((name, flag, mapq, seq, qual, ref, start))
        pos += 4 + size
    return out


def _tail_blocks(raw: bytes) -> bytes:
    """Decompresses the BGZF blocks of the end of a file, starting at the first whole one."""

    start = raw.find(b"\x1f\x8b\x08\x04")
    while start >= 0:
        pos = start
        while pos + 18 <= len(raw) and raw[pos:pos + 4] == b"\x1f\x8b\x08\x04" and raw[pos + 12:pos + 14] == b"BC":
            pos += struct.unpack_from("<H", raw, pos + 16)[0] + 1
        if pos == len(raw):                      # the chain of block sizes ends exactly with the file
            return _bgzf(raw[start:])
        start = raw.find(b"\x1f\x8b\x08\x04", start + 1)
    return b""


def _tail_flags(data: bytes, n_ref: int) -> list[int]:
    """Flags of the last records. A record may start in an earlier block, so the start is searched."""

    def sizes(pos):
        """Offsets of a chain of plausible records from ``pos`` to the exact end of the data."""

        out = []
        while pos + 36 <= len(data):
            size, ref, start, n_name, _, _, n_cigar, _, n_seq = struct.unpack_from("<iiiBBHHHi", data, pos)
            need = 32 + n_name + 4 * n_cigar + (n_seq + 1) // 2 + n_seq
            if not (n_name and -1 <= ref < n_ref and start >= -1 and 0 <= n_seq < 1 << 20 and size >= need
                    and size < 1 << 24):
                return None
            out.append(pos)
            pos += 4 + size
        return out if pos == len(data) and out else None

    for first in range(min(len(data), 1 << 17)):
        chain = sizes(first)
        if chain:
            return [struct.unpack_from("<H", data, p + 18)[0] for p in chain]
    return []


def _read_tail(path: str, info: BamInfo) -> None:
    if _is_remote(path):
        raw = _fetch_head(path.replace("ftp://", "https://", 1), TAIL_BYTES, 120, tail=True)[-TAIL_BYTES:]
    else:
        with open(path, "rb") as fh:
            fh.seek(max(0, Path(path).stat().st_size - TAIL_BYTES))
            raw = fh.read()
    info.bytes_read += len(raw)
    flags = _tail_flags(_tail_blocks(raw), info.n_references)
    if not flags:
        info.notes.append("tail_not_read")
    info.tail_records, info.tail_unaligned = len(flags), sum(bool(f & 4) for f in flags)


def parse_index(raw: bytes) -> tuple[int, int] | None:
    """(mapped, unmapped) records of a BAI or CSI index; None when it carries no counts."""

    if raw[:2] == b"\x1f\x8b":
        raw = _bgzf(raw)
    csi = raw[:4] == b"CSI\1"
    if not csi and raw[:4] != b"BAI\1":
        raise ValueError("not a BAI or CSI index")
    pos, special = 4, 37450
    if csi:
        _, depth, n_aux = struct.unpack_from("<iii", raw, pos)
        pos += 12 + n_aux
        special = ((1 << (3 * (depth + 1))) - 1) // 7 + 1
    try:
        n_ref = struct.unpack_from("<i", raw, pos)[0]
        pos += 4
        mapped = unmapped = 0
        counted = False
        for _ in range(n_ref):
            n_bin = struct.unpack_from("<i", raw, pos)[0]
            pos += 4
            for _ in range(n_bin):
                number = struct.unpack_from("<I", raw, pos)[0]
                pos += 12 if csi else 4
                n_chunk = struct.unpack_from("<i", raw, pos)[0]
                pos += 4
                if number == special and n_chunk == 2:
                    m, u = struct.unpack_from("<QQ", raw, pos + 16)
                    mapped, unmapped, counted = mapped + m, unmapped + u, True
                pos += 16 * n_chunk
            if not csi:
                pos += 4 + 8 * struct.unpack_from("<i", raw, pos)[0]
        if len(raw) < pos:
            raise ValueError("truncated index")
    except struct.error as e:
        raise ValueError("truncated index") from e
    if len(raw) < pos + 8:               # the count of unplaced reads is optional in the format
        return None
    unmapped += struct.unpack_from("<Q", raw, pos)[0]
    return (mapped, unmapped) if counted or unmapped else None


# ------------------------------------------------------------
# Meaning of the header
# ------------------------------------------------------------

def _fields(line: str) -> dict:
    return dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)


def _view_option(cl: str, letter: str) -> list[str]:
    """Values of a one-letter option of ``samtools view`` (``-F 4``, ``-F4``, ``-bF 0x4``)."""

    return re.findall(rf"(?:^|\s)-[a-zA-Z]*{letter}[\s=]*(0x[0-9a-fA-F]+|\d+)", cl)


def read_filters(programs) -> dict:
    """Commands in ``@PG`` that removed unaligned reads, duplicates or low mapping qualities."""

    out = {"removed_unaligned": "", "removed_duplicates": "", "mapq_filter": ""}
    for p in programs:
        cl, name = p.get("CL", ""), (p.get("PN") or p.get("ID", "")).lower()
        for part in cl.split("|") if "samtools" in cl else [cl]:
            if re.search(r"\bsamtools\S*\s+view\b", part):
                if any(int(v, 0) & 4 for v in _view_option(part, "F")):
                    out["removed_unaligned"] = out["removed_unaligned"] or part.strip()[:200]
                if any(int(v, 0) >= MAPQ_FILTER for v in _view_option(part, "q")):
                    out["mapq_filter"] = out["mapq_filter"] or part.strip()[:200]
            low = part.lower()
            if (re.search(r"remove_(?:sequencing_)?duplicates[=\s]+true", low)
                    or re.search(r"\bsamtools\S*\s+rmdup\b", low)
                    or re.search(r"\bmarkdup\b.*\s(?:-[a-qs-z]*r[a-z]*|--remove-duplicates)\b", low)
                    or re.search(r"\b(?:bam-rmdup|dedup(?:-[\d.]+)?\.jar|filteruniquesamcons)", low)
                    or name in ("dedup", "bam-rmdup")):
                out["removed_duplicates"] = out["removed_duplicates"] or (part.strip()[:200] or name)
    return out


def _looks_sorted(records) -> bool:
    at = [(r[5], r[6]) for r in records if not r[1] & 4]
    return len(at) >= MIN_SAMPLE and all(a <= b for a, b in zip(at, at[1:]))


def read_bam(path: str, index: str = "", sample: int = SAMPLE_RECORDS) -> BamInfo:
    """Header, first records and (when given or found beside the file) index counts of a BAM."""

    path = str(path)
    if path.endswith(".cram"):
        raise ValueError(f"CRAM headers are not read: {path}")
    n, info = FIRST_BYTES, BamInfo()
    while True:
        raw, complete = _head(path, n)
        data = _bgzf(raw)
        if data[:4] != b"BAM\1":
            raise ValueError(f"not a BAM file: {path}")
        parsed = _header_end(data)
        if parsed or complete or n >= MAX_HEADER_BYTES:
            break
        n = min(n * 8, MAX_HEADER_BYTES)
    if not parsed:
        raise ValueError(f"BAM header truncated or larger than {MAX_HEADER_BYTES} bytes: {path}")
    text, refs, pos = parsed
    info.bytes_read = len(raw)
    for line in text.splitlines():
        if line.startswith("@HD"):
            info.sort_order = _fields(line).get("SO", "")
        elif line.startswith("@PG"):
            info.programs.append(_fields(line))
        elif line.startswith("@RG"):
            info.read_groups.append(_fields(line))
    info.n_references = len(refs)
    info.reference = next((CHR1[n] for _, n in refs if n in CHR1), "")
    for k, v in read_filters(info.programs).items():
        setattr(info, k, v)
    info.records = _records(data, pos, sample)
    if info.sort_order != "coordinate" and _looks_sorted(info.records):
        info.sort_order = "coordinate"          # many BAMs lack @HD or were sorted without updating it
        info.notes.append("order_seen_in_records")
    if not index and not _is_remote(path):
        index = next((c for c in (f"{path}.bai", f"{path[:-4]}.bai", f"{path}.csi") if Path(c).is_file()), "")
    if index:
        try:
            raw, complete = _head(index, MAX_INDEX_BYTES)
            info.bytes_read += len(raw)
            counts = parse_index(raw) if complete else None
            if counts:
                info.index_mapped, info.index_unmapped = counts
            else:
                info.notes.append("index_without_counts")
        except (OSError, ValueError) as e:
            info.notes.append(f"index_not_read:{type(e).__name__}")
    if info.index_mapped is None and info.sort_order == "coordinate":
        try:
            _read_tail(path, info)
        except OSError as e:
            info.notes.append(f"tail_not_read:{type(e).__name__}")
    return info


def bam_urls(rec: dict) -> tuple[str, str]:
    """(BAM, index) of a run among the files its submitter deposited, from an archive record."""

    urls = ["https://" + u for u in (rec.get("submitted_ftp") or "").split(";")
            if u.split("/", 1)[0].endswith(".ebi.ac.uk")]
    bams = [u for u in urls if u.lower().endswith(".bam")]
    if len(bams) != 1:                  # several BAMs: no single file describes the run
        return "", ""
    index = next((u for u in urls if u.lower() in (
        bams[0].lower() + ".bai", bams[0][:-4].lower() + ".bai", bams[0].lower() + ".csi")), "")
    return bams[0], index


# ------------------------------------------------------------
# Decision
# ------------------------------------------------------------

def call_from_bam(info: BamInfo, run: str = "", study: str = "", rules: dict | None = None,
                  no_fastq: bool = False) -> RawnessCall:
    rules = rules or load_rules()
    share, seen = info.index_aligned_share, len(info.records)
    floor = rules["archive"]["all_aligned_min_share"]
    aligned = [r[2] for r in info.records if not r[1] & 4]
    # Only a large sample without any low quality can speak for itself; header commands always can.
    low = sum(q < 20 for q in aligned)
    sample_filter = len(aligned) >= MIN_SAMPLE and low == 0
    ev = [f"sort={info.sort_order or 'unknown'}"]
    if share is not None:
        ev.append(f"index_aligned_share={share:.4f}")
    ev += [k for k in ("removed_unaligned", "removed_duplicates", "mapq_filter") if getattr(info, k)]
    if sample_filter:
        ev.append("no_low_mapq_in_sample")
    if info.tail_records:
        ev.append(f"unaligned_at_end={info.tail_unaligned}/{info.tail_records}")
    ev += info.notes
    no_tail = info.tail_records >= MIN_UNALIGNED and not info.tail_unaligned
    measured = "bam_index" if share is not None else "bam_tail" if info.tail_records else "bam_header"
    source, level, extra, advice = "bam_header", "R?", [], ""
    kept = info.sample_unaligned >= 1 or info.tail_unaligned >= 1 or (share is not None and share < floor)
    if kept:
        extra.append("UNALIGNED_READS_KEPT")
        source = measured
        if info.sort_order != "coordinate" and seen >= MIN_SAMPLE and info.sample_unaligned >= MIN_UNALIGNED:
            row = _classify_records(info.records, rules)
            level, source = row["level"].rstrip("?") or "R?", "bam_records"
            ev += [e for e in row["evidence"].split(";") if e and e != "no_mapped_sample"]
            if level not in ("R0", "R1", "R2"):
                level = "R?"
        advice = "submitted BAM keeps the unaligned reads: convert it to FASTQ (samtools fastq) and scan it"
    elif share is not None or no_tail or info.removed_unaligned:
        source = measured
        level = "R4" if info.removed_duplicates or info.mapq_filter or sample_filter else "R3"
        advice = "NOT RAW: the submitted BAM holds only aligned reads; request raw reads"
    if info.removed_duplicates:
        extra.append("DEDUPLICATED")
    tags = tags_for(level, "", "A_submitted_BAM" + ";A_no_fastq" * no_fastq, "submitter" if level in ("R3", "R4") else "", extra)
    return RawnessCall(
        run_accession=run, level=level, tags=tags, eager_role=eager_role(level, tags),
        transformer="submitter" if level in ("R3", "R4") else "none", study=study,
        evidence_source=source, evidence_rank=EVIDENCE_RANK[source], evidence=";".join(ev), advice=advice,
        rules_version=rules["version"],
    )


def _classify_records(records, rules) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".fastq", prefix="gaia_bam_") as fh:
        for name, _, _, s, q, *_ in records:
            fh.write(f"@{name}\n{s}\n+\n{q}\n")
        fh.flush()
        res = scan_fastq(fh.name, max_reads=len(records), keep_sample=False)
    return classify(res.stats, res.lenhist, res.qualhist, rules=rules)

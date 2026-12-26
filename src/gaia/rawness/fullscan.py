"""Tier 3 full pass: reads every record of a local FASTQ or BAM.

The head scan (``scan``) sees the first reads only. The full pass adds what
the head cannot show:

- the duplicate-removal signature (RULES_v1 uses it to tell R4 from R3);
- a uniform sample of the whole file (plus its first and last block) to map;
- a FracMinHash sketch, to find the same reads deposited under two runs;
- proof that the file can be read to its end.

The work is done by ``native/fqscan.c`` (from rawaudit, unchanged), compiled
once with the system C compiler. It reads about one million reads per second.
``GAIA_FQSCAN`` may point to a binary built elsewhere.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile

from array import array
from collections import defaultdict
from pathlib import Path

from .scan import ScanResult, read_hist, read_kv, run_accession_from_name

SOURCE = Path(__file__).with_name("native") / "fqscan.c"
PARTS = ("stats.tsv", "lenhist.tsv", "qualhist.tsv", "sample.fq", "sketch.bin")
BLOCK = 5000                    # reads kept from each end of the file (as in rawaudit)
IDENTICAL_JACCARD = 0.9         # rules v1 of the duplicate search
OVERLAP_CONTAINMENT = 0.5
MIN_HASHES = 1000               # about 2 million distinct reads
DUP_COLUMNS = ["a", "b", "shared", "na", "nb", "jaccard", "max_cont", "same_run", "flag", "D_v1"]


def _source_id() -> str:
    return hashlib.sha256(SOURCE.read_bytes()).hexdigest()[:16]


def fqscan_binary(cache_dir: str | Path | None = None) -> str:
    """Path of the compiled scanner; compiles it on first use."""

    given = os.environ.get("GAIA_FQSCAN")
    if given:
        if not os.access(given, os.X_OK):
            raise RuntimeError(f"GAIA_FQSCAN is not an executable file: {given}")
        return given
    base = Path(cache_dir or os.environ.get("GAIA_CACHE_DIR") or Path.home() / ".cache" / "gaia") / "bin"
    target = base / f"fqscan-{_source_id()}"
    if os.access(target, os.X_OK):
        return str(target)
    cc = shutil.which(os.environ.get("CC") or "cc") or shutil.which("gcc") or shutil.which("clang")
    if not cc:
        raise RuntimeError("the full scan needs a C compiler (cc, gcc or clang), or GAIA_FQSCAN")
    base.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=base, suffix=".tmp")
    os.close(fd)
    try:
        res = subprocess.run([cc, "-O2", "-o", tmp, str(SOURCE)], capture_output=True, text=True)
        if res.returncode:
            raise RuntimeError(f"could not compile fqscan.c: {res.stderr.strip()[-400:]}")
        os.chmod(tmp, 0o755)
        os.replace(tmp, target)         # atomic: parallel tasks never see half a binary
    finally:
        Path(tmp).unlink(missing_ok=True)
    return str(target)


def _reader(path: str) -> list[str]:
    """Command that writes the file as plain FASTQ."""

    if path.endswith((".bam", ".cram")):
        if not shutil.which("samtools"):
            raise RuntimeError("samtools not found: needed to read BAM/CRAM")
        return ["samtools", "fastq", path]
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    if not gz:
        return ["cat", path]
    return [shutil.which("pigz") or "gzip", "-dc", path]


def _stamp(path: str, reservoir: int) -> dict:
    st = os.stat(path)
    return {"path": os.path.realpath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns, "reservoir": reservoir,
            "scanner": _source_id()}


def _load(prefix: Path) -> ScanResult:
    stats = {k: int(v) if v.isdigit() else v for k, v in read_kv(f"{prefix}.stats.tsv").items()}
    sample = []
    with open(f"{prefix}.sample.fq") as fh:
        for name in fh:
            s, _, q = fh.readline(), fh.readline(), fh.readline()
            sample.append((name[1:].rstrip("\n"), s.rstrip("\n"), q.rstrip("\n")))
    return ScanResult(stats={**stats, "scanner": "fqscan", "scan_mode": "full"},
                      lenhist=read_hist(f"{prefix}.lenhist.tsv"), qualhist=read_hist(f"{prefix}.qualhist.tsv"),
                      sample=sample)


def scan_full(path: str | Path, out_dir: str | Path | None = None, reservoir: int = 20000) -> ScanResult:
    """Reads the whole file. With ``out_dir`` the result is kept there and reused while the file is unchanged.

    A file that cannot be read to its end (truncated or damaged) raises ``ValueError``:
    a partial pass must never look like a full one.
    """

    path = os.path.abspath(str(path))
    if not os.path.isfile(path):
        raise FileNotFoundError(f"file not found (a full scan needs a local file): {path}")
    stamp = _stamp(path, reservoir)
    real = Path(os.path.realpath(path))
    name = f"{real.parent.name}__{real.name}"          # study folder + file, as in rawaudit
    keep = Path(out_dir) if out_dir else None
    if keep:
        keep.mkdir(parents=True, exist_ok=True)
        done = keep / f"{name}.scan.json"
        try:
            if json.loads(done.read_text()) == stamp and all((keep / f"{name}.{p}").is_file() for p in PARTS):
                res = _load(keep / name)
                res.bytes_read = 0
                return res
        except (OSError, ValueError):
            pass
        done.unlink(missing_ok=True)
    binary = fqscan_binary()
    with tempfile.TemporaryDirectory(prefix=".fqscan_", dir=keep) as tmp, \
            open(Path(tmp) / "reader.err", "w+") as err:
        prefix = Path(tmp) / name
        reader = subprocess.Popen(_reader(path), stdout=subprocess.PIPE, stderr=err)
        scanner = subprocess.Popen([binary, str(prefix), str(reservoir), str(BLOCK), str(BLOCK)],
                                   stdin=reader.stdout, stderr=subprocess.PIPE)
        reader.stdout.close()           # the reader gets SIGPIPE if the scanner stops early
        message = scanner.communicate()[1].decode("utf-8", "replace").strip()
        read_rc = reader.wait()
        err.seek(0)
        damage = err.read().strip()[-300:]
        if read_rc and damage and "write error" not in damage and "roken pipe" not in damage:
            raise ValueError(f"truncated or damaged file: {path}: {damage}")
        if scanner.returncode == 3:
            n = read_kv(f"{prefix}.stats.tsv").get("reads", "?")
            raise ValueError(f"broken FASTQ record(s) in a file of {n} reads: {path}")
        if scanner.returncode:
            raise RuntimeError(f"fqscan failed ({scanner.returncode}): {message or path}")
        if read_rc:
            raise ValueError(f"file could not be read to its end: {path}: {damage}")
        res = _load(prefix)
        res.bytes_read = stamp["size"]
        if keep:
            for part in PARTS:
                os.replace(f"{prefix}.{part}", keep / f"{name}.{part}")
            done.write_text(json.dumps(stamp))
    return res


# ------------------------------------------------------------
# The same reads under two files
# ------------------------------------------------------------

def compare_sketches(paths, min_hashes: int = MIN_HASHES) -> list[dict]:
    """Pairs of ``*.sketch.bin`` that share reads (port of rawaudit's ``sketch_dups.py``).

    ``D_identical``: Jaccard >= 0.9. ``D_overlap``: one file holds at least half of the other.
    Mates of one run are listed and never flagged: a short insert makes R2 the reverse
    complement of R1. This finds shared *reads*, not two libraries of one individual.
    """

    names, sizes, owners = [], [], defaultdict(list)
    for i, p in enumerate(sorted(map(str, paths))):
        a = array("Q")
        a.frombytes(Path(p).read_bytes())
        hashes = set(a)
        names.append(Path(p).name.removesuffix(".sketch.bin"))
        sizes.append(len(hashes))
        for h in hashes:
            owners[h].append(i)
    shared: dict = defaultdict(int)
    for who in owners.values():
        for x in range(len(who)):
            for y in range(x + 1, len(who)):
                shared[who[x], who[y]] += 1
    out = []
    for (x, y), k in sorted(shared.items(), key=lambda t: (-t[1], t[0])):
        na, nb = sizes[x], sizes[y]
        jac, cont = k / (na + nb - k), max(k / na, k / nb)
        run = run_accession_from_name(names[x])
        same = bool(run) and run == run_accession_from_name(names[y])
        flag = ""
        if not same and jac >= IDENTICAL_JACCARD:
            # A handful of hashes can agree by chance (low-complexity reads): report, do not block.
            flag = "D_identical" if min(na, nb) >= 50 else "D_identical_lowpower"
        elif not same and cont >= OVERLAP_CONTAINMENT and min(na, nb) >= 50:
            flag = "D_overlap" if min(na, nb) >= min_hashes else "D_overlap_lowpower"
        if cont >= 0.05 or flag:
            out.append({"a": names[x], "b": names[y], "shared": k, "na": na, "nb": nb,
                        "jaccard": round(jac, 4), "max_cont": round(cont, 4), "same_run": same, "flag": flag,
                        # The registry blocks on this column; low-power matches are only reported.
                        "D_v1": flag in ("D_identical", "D_overlap")})
    return out


def write_duplicates(rows, path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=DUP_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

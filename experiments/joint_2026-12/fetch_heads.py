"""First N reads of each R0/R1 library of an eager sheet; one connection at a time, with pauses.

    python3 -I fetch_heads.py eager_input.tsv audit_summary.tsv OUT/fq N

Writes OUT/eager18_heads.tsv with local paths. Cut-short, damaged or non-gzip replies are fetched again.
"""
import csv, gzip, sys, time, urllib.request, zlib
from pathlib import Path
sheet, audit, out, N = sys.argv[1], sys.argv[2], Path(sys.argv[3]), int(sys.argv[4])
level = {}
for r in csv.DictReader(open(audit), delimiter="\t"):
    level[r["run_accession"]] = r["level"]
def head(url, n):
    size, data = 1_000_000, b""
    while True:
        for k in range(12):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "gaia-rawness", "Range": f"bytes={len(data)}-{len(data)+size-1}"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    chunk = r.read(size); st = r.status
                    if len(chunk) != int(r.headers["Content-Length"]): raise ConnectionError("cut short")
                if st != 206 or (not data and chunk[:2] != b"\x1f\x8b"):
                    raise ConnectionError(f"bad reply {st} {chunk[:20]!r}")
                try:                                   # a damaged chunk is fetched again
                    buf = data + chunk
                    while buf:
                        d = zlib.decompressobj(31); d.decompress(buf); buf = d.unused_data
                        if not d.eof: break
                except zlib.error as e:
                    raise ConnectionError(f"damaged data {e}")
                break
            except OSError as e:
                print("retry", url.rsplit("/", 1)[-1], e, flush=True); time.sleep(min(15, 2 * 2 ** k))
        else:
            raise LookupError(url)
        data += chunk
        text, buf = b"", data
        while buf:                                  # multi-member gzip
            d = zlib.decompressobj(31); text += d.decompress(buf); buf = d.unused_data
            if not d.eof: break
        lines = text.split(b"\n")
        if (len(lines) - 1) // 4 >= n or len(chunk) < size:
            m = min(n, (len(lines) - 1) // 4)
            return b"\n".join(lines[:4 * m]) + b"\n", len(data), m
rows = list(csv.DictReader(open(sheet), delimiter="\t")); keep, total = [], 0
for r in rows:
    if level.get(r["Library_ID"]) not in ("R0", "R1"): continue
    got = {}
    for c in ("R1", "R2"):
        if r[c] in ("", "NA"): continue
        f = out / r[c].rsplit("/", 1)[-1]
        if not f.exists():
            try: txt, b, m = head(r[c], N)
            except LookupError as e: print("SKIPPED", r["Library_ID"], e, flush=True); break
            total += b; got[c] = m
            f.write_bytes(gzip.compress(txt, 1)); time.sleep(0.5)
        r[c] = str(f)
    else:
        keep.append(r); print(r["Library_ID"], level[r["Library_ID"]], r["SeqType"], got, flush=True)
with open(out.parent / "eager18_heads.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(keep)
print(len(keep), "libraries", total, "bytes")

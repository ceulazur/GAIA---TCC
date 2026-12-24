"""Tier 3: marcadores de uma amostra mapeada (ordem, mapeamento e dano).

Porta sem dependências (sem pysam/numpy/scipy) do ``read_markers.py``
do rawaudit. Entrada: SAM em texto produzido por ``bwa samse`` sobre a
amostra de ``scan`` (nomes ``H_i``/``R_i``/``T_i``, ordem do arquivo
preservada). Saída: dicionário com as mesmas chaves de ``markers.tsv``.

Uso típico (feito pelo módulo Nextflow ou pela CLI):

    bwa aln -l 32 -n 0.01 -o 2 REF sample.fq > s.sai
    bwa samse REF s.sai sample.fq > sample.sam
    python -m gaia.rawness markers sample.sam PREFIX
"""

from __future__ import annotations

import gzip
import re

from bisect import bisect_left
from collections import Counter, defaultdict

NP = 15
COMP = str.maketrans("ACGTN", "TGCAN")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")


def _ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        r = (i + j) / 2.0
        for k in range(i, j + 1):
            ranks[order[k]] = r
        i = j + 1
    return ranks


def spearman(x, y) -> float:
    if len(x) < 3:
        return float("nan")
    rx, ry = _ranks(list(x)), _ranks(list(y))
    n = len(rx)
    mx, my = sum(rx) / n, sum(ry) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    return sxy / (sxx * syy) ** 0.5 if sxx > 0 and syy > 0 else float("nan")


def _aligned_ref_bases(seq: str, cigar: str, md: str):
    """[(posição na query, base de referência)] para operações M/=/X."""

    md_bases = []
    for num, dele, mm in MD_RE.findall(md):
        if num:
            md_bases.extend([None] * int(num))
        elif mm:
            md_bases.append(mm)
        # deleções (^XYZ) não consomem posições alinhadas
    out = []
    qpos = 0
    k = 0
    for length, op in CIGAR_RE.findall(cigar):
        length = int(length)
        if op in "M=X":
            for _ in range(length):
                rb = md_bases[k] if k < len(md_bases) else None
                out.append((qpos, rb if rb is not None else seq[qpos]))
                qpos += 1
                k += 1
        elif op in "IS":
            qpos += length
    return out


def read_targets(path) -> dict:
    """Sítios de captura por cromossomo: EIGENSTRAT ``.snp`` (posição na 4ª coluna) ou BED."""

    path = str(path)
    bed = path.endswith((".bed", ".bed.gz"))
    names = {"23": "X", "24": "Y", "90": "MT"}
    out = defaultdict(list)
    with (gzip.open if path.endswith(".gz") else open)(path, "rt") as fh:
        for line in fh:
            f = line.split()
            if len(f) < 3 or f[0].startswith(("#", "track", "browser")):
                continue
            if bed:                              # intervalos largos entram base a base
                out[f[0].removeprefix("chr")].extend(range(int(f[1]) + 1, int(f[2]) + 1))
            else:
                out[names.get(f[1], f[1])].append(int(f[3]))
    if not out:
        raise ValueError(f"{path}: nenhum sítio lido")
    return {c: sorted(v) for c, v in out.items()}


def sam_markers(sam_lines, targets: dict | None = None) -> dict:
    """Calcula os marcadores a partir de linhas SAM (iterável de str).

    Com ``targets`` (``read_targets``) mede também a fração das leituras
    autossômicas únicas que cobre algum sítio: ~2% em shotgun, dezenas
    de % em captura.
    """

    contigs = []
    blocks = defaultdict(list)
    ct5 = [[0, 0] for _ in range(NP)]
    ga3 = [[0, 0] for _ in range(NP)]
    n_dmg = n_term = 0
    n_mapped = n_mt = n_auto = n_on = 0
    seen = set()
    counted = set()
    for line in sam_lines:
        if not line or line.startswith("@"):
            if line.startswith("@SQ"):
                for f in line.split("\t"):
                    if f.startswith("SN:"):
                        contigs.append(f[3:])
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        qname, flag, rname, pos, mapq, cigar, seq = f[0], int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9]
        if flag & 0x900:
            continue
        if "_" not in qname:
            continue
        blk, idx = qname.split("_", 1)
        try:
            idx = int(idx)
        except ValueError:
            continue
        unmapped = bool(flag & 0x4)
        blocks[blk].append((idx, not unmapped, mapq, None if unmapped else rname, -1 if unmapped else pos))
        if not unmapped and idx not in counted:
            counted.add(idx)
            chrom = rname.removeprefix("chr")
            n_mapped += 1
            n_mt += chrom in ("MT", "M")
            if targets and mapq >= 25 and chrom.isdigit():
                span = sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in "MDN=X")
                sites = targets.get(chrom, [])
                k = bisect_left(sites, pos)
                n_auto += 1
                n_on += k < len(sites) and sites[k] < pos + span
        if unmapped or mapq < 25 or idx in seen:
            continue
        md = next((t[5:] for t in f[11:] if t.startswith("MD:Z:")), None)
        if md is None:
            continue
        seen.add(idx)
        L = len(seq)
        rev = bool(flag & 0x10)
        rd = {}
        for qp, rb in _aligned_ref_bases(seq, cigar, md):
            qb = seq[qp]
            if rev:
                rd[L - 1 - qp] = (qb.translate(COMP), rb.translate(COMP))
            else:
                rd[qp] = (qb, rb)
        n_dmg += 1
        term = False
        for p in range(NP):
            if p in rd:
                qb, rb = rd[p]
                if rb == "C":
                    ct5[p][1] += 1
                    if qb == "T":
                        ct5[p][0] += 1
                        if p < 3:
                            term = True
            e = L - 1 - p
            if e in rd:
                qb, rb = rd[e]
                if rb == "G":
                    ga3[p][1] += 1
                    if qb == "A":
                        ga3[p][0] += 1
                        if p < 3:
                            term = True
        n_term += term

    crank = {c: i for i, c in enumerate(contigs)}
    M: dict = {}
    for blk, name in (("H", "head"), ("R", "res"), ("T", "tail")):
        d = sorted(blocks.get(blk, []))
        if not d:
            continue
        M[f"{name}_n"] = len(d)
        M[f"{name}_map_frac"] = sum(1 for x in d if x[1]) / len(d)
        M[f"{name}_q25_frac"] = sum(1 for x in d if x[2] >= 25) / len(d)
        g = [x for x in d if x[1] and x[2] >= 20]
        M[f"{name}_n_ordered"] = len(g)
        if len(g) >= 20:
            c = [x[3] for x in g]
            p = [x[4] for x in g]
            key = [crank.get(ci, len(crank)) * 1e10 + pi for ci, pi in zip(c, p)]
            M[f"{name}_rho"] = spearman(list(range(len(g))), key)
            same = [c[i + 1] == c[i] for i in range(len(c) - 1)]
            cnt = Counter(c)
            tot = sum(cnt.values())
            exp = sum((v / tot) ** 2 for v in cnt.values())
            obs = sum(same) / len(same) if same else float("nan")
            M[f"{name}_contig_cohesion"] = (obs - exp) / (1 - exp) if exp < 1 else float("nan")
            mono = [p[i + 1] >= p[i] for i in range(len(p) - 1) if same[i]]
            M[f"{name}_within_monotone"] = sum(mono) / len(mono) if len(mono) >= 10 else float("nan")
            M[f"{name}_top_contigs"] = ";".join(f"{k}:{v}" for k, v in cnt.most_common(3))

    def frac(x):
        return x[0] / x[1] if x[1] else float("nan")

    M["dmg_reads"] = n_dmg
    M["ct_5p1"] = frac(ct5[0])
    M["ct_5p2"] = frac(ct5[1])
    M["ct_5p1_sites"], M["ct_5p2_sites"] = ct5[0][1], ct5[1][1]
    M["ct_5p3"] = frac(ct5[2])
    M["ct_interior"] = sum(x[0] for x in ct5[10:]) / max(1, sum(x[1] for x in ct5[10:]))
    M["ga_3p1"] = frac(ga3[0])
    M["ga_interior"] = sum(x[0] for x in ga3[10:]) / max(1, sum(x[1] for x in ga3[10:]))
    M["frac_reads_terminal_damage"] = n_term / n_dmg if n_dmg else float("nan")
    M["mt_share"] = n_mt / n_mapped if n_mapped else float("nan")
    if targets:
        M["target_reads"] = n_auto
        M["on_target_share"] = n_on / n_auto if n_auto else float("nan")
    M["markers_source"] = "gaia.rawness.markers"
    return M


def write_markers(markers: dict, path) -> None:
    with open(path, "w") as fh:
        for k, v in markers.items():
            fh.write(f"{k}\t{v}\n")

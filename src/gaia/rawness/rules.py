"""Classificador de rawness, RULES_v1 (rawaudit, congelado em 3 dez 2026).

Porta fiel de ``rawaudit/bin/classify.py``. Combina:

- Tier 0: metadados do arquivo (ENA filereport + arquivo original no SRA)
- Tier 2: estatísticas intrínsecas das leituras (``scan`` ou fqscan)
- Tier 3: marcadores da amostra mapeada (``markers``), quando houver

e devolve nível (R0-R4, ``R?``, ``NA``), modificadores, flags de
arquivo, transformador (submitter/archive) e o conselho para o eager.

Os limiares são os de ``docs/RULES_v1.md``; não os altere sem registrar
uma nova versão de regras (``RULES_VERSION``).
"""

from __future__ import annotations

import math

from . import RULES_VERSION

LEVEL_DESCRIPTION = {
    "R0": "demultiplexado, sem trimming (bruto, como recomendado)",
    "R1": "adaptadores removidos/leituras fundidas, sem piso de comprimento",
    "R2": "adaptadores removidos com comprimento mínimo rígido",
    "R3": "exportação de leituras mapeadas (somente leituras alinhadas)",
    "R4": "R3 + deduplicado ou filtrado por MAPQ",
}


def _num(d: dict, k: str) -> float:
    try:
        return float(d.get(k, "nan"))
    except (TypeError, ValueError):
        return float("nan")


def _int(d: dict, k: str) -> int:
    try:
        return int(float(d.get(k, 0) or 0))
    except (TypeError, ValueError):
        return 0


def _ok(x: float) -> bool:
    return not math.isnan(x)


def classify(
    stats: dict,
    lenhist: dict,
    qualhist: dict,
    markers: dict | None = None,
    tier0: dict | None = None,
    mode: str = "head",
    udg: str = "unknown",
    tag: str = "",
    sample: str = "",
    library: str = "",
) -> dict:
    """Aplica RULES_v1 e devolve uma linha (dict) no formato de ``audit_summary.tsv``."""

    T0 = tier0 or {}
    S = stats or {}
    M = markers or {}
    lh = {int(k): int(v) for k, v in (lenhist or {}).items()}
    qh = {int(k): int(v) for k, v in (qualhist or {}).items()}
    n = max(1, _int(S, "reads"))
    row = {
        "tag": tag, "sample": sample, "library": library, "mode": mode,
        "udg_metadata": udg or "unknown", "run_accession": T0.get("run_accession", ""),
        "reads_scanned": n,
    }
    flags, ev, mods, warn = [], [], [], []

    # ---- Tier 0
    meta_bam = str(T0.get("meta_submitted_bam", "False")) == "True"
    if meta_bam:
        flags.append("A_submitted_BAM")
    if str(T0.get("meta_no_fastq", "False")) == "True":
        flags.append("A_no_fastq")
    if T0.get("meta_filename_tokens", ""):
        flags.append("name:" + T0["meta_filename_tokens"].replace(";", ","))
    row["submitted_format"] = T0.get("submitted_format", "")
    row["sra_original_files"] = T0.get("sra_original_files", "")

    # ---- Tier 2
    lmin, lmax = _int(S, "min_len"), _int(S, "max_len")
    adapter = _int(S, "adapter_truseq13") / n
    ill = _int(S, "illumina_named")
    tile_ratio = _int(S, "tile_transitions") / ill if ill else float("nan")
    qchars = sorted(qh)
    sralite = bool(qchars) and (
        (len(qchars) <= 2 and set(qchars) <= {ord("?"), ord("$")})
        or _int(S, "uniform_qual_reads") / n > 0.99
    )
    dup_s = _int(S, "dup_sampled")
    dup_rate = 1 - _int(S, "dup_distinct") / dup_s if dup_s else float("nan")
    floor_ratio = lh.get(lmin, 0) / max(1, sum(lh.get(L, 0) for L in range(lmin, lmin + 5)) / 5)
    merged = _int(S, "merged_prefix") / n
    row.update(
        min_len=lmin, max_len=lmax, adapter_frac=round(adapter, 5), tile_block_ratio=tile_ratio,
        qual_alphabet_size=len(qchars), dup_rate=dup_rate if mode == "full" else float("nan"),
    )
    if sralite:
        flags.append("A_SRA_Lite_qualities")
    tile_shuf = ill / n > 0.5 and _ok(tile_ratio) and tile_ratio > 0.1
    untrim = adapter >= 0.05 or lmin == lmax
    floor = lmin >= 20 and lmin < lmax and floor_ratio >= 0.5
    dedup = mode == "full" and dup_s >= 10000 and _ok(dup_rate) and dup_rate < 0.005
    for name, v in (("tile_shuffled", tile_shuf), ("untrimmed", untrim),
                    ("length_floor", floor), ("dedup_signature", dedup)):
        if v:
            ev.append(name)
    if merged > 0.01:
        mods.append("merged_reads")

    # ---- Tier 3
    g = lambda k: _num(M, k)   # noqa: E731
    mapped_tier = bool(M)
    sorted_ = g("res_n_ordered") >= 200 and (g("res_within_monotone") >= 0.9 or g("res_contig_cohesion") >= 0.8)
    part = (not sorted_) and any(
        g(f"{b}_n_ordered") >= 50 and g(f"{b}_within_monotone") >= 0.9 for b in ("head", "tail")
    )
    monly = g("res_map_frac") >= 0.95 and g("res_q25_frac") >= 0.80 and adapter < 0.01
    for name, v in (("sorted", sorted_), ("partial_sorted", part), ("mapped_only", monly)):
        if v:
            ev.append(name)

    dmg_n = g("dmg_reads")
    pos1, pos2, inter = g("ct_5p1"), g("ct_5p2"), g("ct_interior")
    term = g("frac_reads_terminal_damage")
    row.update(dmg_reads=dmg_n, ct_5p1=pos1, ct_5p2=pos2, ct_interior=inter,
               ga_3p1=g("ga_3p1"), frac_reads_terminal_damage=term)
    dprof = "not_assessed"
    if _ok(dmg_n) and dmg_n >= 200:
        if term >= 0.5:
            dprof = "damage_selected"
            mods.append("PMD_selected")
        elif pos1 < 0.02:
            dprof = "flat (full-UDG, modern, or damage removed)"
        elif pos1 >= 3 * max(pos2, 1e-6) and pos2 < 2 * max(inter, 1e-6) + 0.01:
            dprof = "terminal-only (UDG-half-like)"
        elif pos1 >= 0.15:
            dprof = "smooth_high (non-UDG)"
        else:
            dprof = "smooth_low (non-UDG trimmed, or low damage)"
            if udg in ("none", "minus") and not untrim and dmg_n >= 1000 and pos1 < 0.10:
                mods.append("terminal_trim_suspected")
    row["damage_profile"] = dprof

    # ---- nível
    tile_mid = ill / n > 0.5 and _ok(tile_ratio) and 0.01 <= tile_ratio <= 0.1
    if tile_mid:
        ev.append("tile_order_ambiguous")
    instrument_order = ill / n > 0.5 and _ok(tile_ratio) and tile_ratio < 0.01
    if instrument_order:
        ev.append("tile_instrument_order")
    export = sorted_ or part or tile_shuf or monly
    if export:
        level = "R4" if (dedup or g("res_q25_frac") >= 0.95) else "R3"
    else:
        level = "R0" if untrim else ("R2" if floor else "R1")
    if n < 100:
        level = "NA"
        ev.append("too_few_reads_scanned")
    elif not export and meta_bam and not (g("res_n_ordered") >= 200):
        level += "?"
        ev.append("undetermined_head_unmappable")
    elif not export and not mapped_tier and not untrim and not instrument_order:
        # Extensão GAIA: sem amostra mapeada não é possível excluir uma
        # exportação não ordenada de leituras já trimadas. São decisivos
        # sem mapeamento: adaptadores presentes (R0) ou ordem de
        # instrumento preservada (exportações nunca a mantêm).
        level += "?"
        ev.append("no_mapped_sample")
    transformer = "archive" if (meta_bam and export) else ("submitter" if export else "none")
    if sralite:
        transformer = transformer + "+archive_quality" if transformer != "none" else "archive_quality"
    row.update(level=level, transformer=transformer, modifiers=";".join(mods),
               flags=";".join(flags), evidence=";".join(ev))

    # ---- conselho para o eager
    if level in ("R3", "R4"):
        warn.append("NOT RAW: unmapped/off-target reads absent; endogenous %, complexity (preseq) "
                    "and metagenomic screening invalid; request raw reads")
        if level == "R4":
            warn.append("already deduplicated/MAPQ-filtered: duplication rate meaningless")
    if level.rstrip("?") in ("R1", "R2"):
        warn.append("adapter-trimmed upstream"
                    + (f" with length floor {lmin} bp" if level.startswith("R2") else "")
                    + ": reads below the floor are missing")
    if "PMD_selected" in mods:
        warn.append("damage-selected reads: damage authentication and contamination estimates invalid")
    if "terminal_trim_suspected" in mods:
        warn.append("terminal bases may have been clipped: damage patterns under-estimated")
    if sralite:
        warn.append("SRA Lite qualities (Q30/Q3 only): base qualities lost; quality-based filters "
                    "and damage rescaling invalid")
    if level.endswith("?") or level == "NA":
        warn.append("UNDETERMINED: rerun with a mapped sample (--bwa_index) or in full mode")
    if tile_mid:
        warn.append("tile order neither raw nor shuffled (concatenated or name-sorted files?)")
    if meta_bam and not export and not level.endswith("?"):
        warn.append("submitted as BAM but reads look raw (likely unaligned BAM container)")
    row["eager_advice"] = " | ".join(warn) if warn else "consistent with raw reads"
    row["eager_ready"] = str(
        level in ("R0", "R1", "R2") and "PMD_selected" not in mods and not tile_mid and not sralite
    )
    row["rules_version"] = RULES_VERSION
    return row

"""Testes de gaia.rawness.markers (Tier 3: ordem, mapeamento e dano de um SAM)."""

import math
import random

import pytest

from gaia.rawness.markers import _aligned_ref_bases, sam_markers, spearman, write_markers
from gaia.rawness.rules import classify

HEADER = [
    "@HD\tVN:1.6\tSO:unsorted",
    "@SQ\tSN:1\tLN:249250621",
    "@SQ\tSN:2\tLN:243199373",
    "@PG\tID:bwa\tPN:bwa",
]


def sam(qname, flag, rname, pos, mapq, cigar, seq, md=None):
    f = [qname, str(flag), rname, str(pos), str(mapq), cigar, "*", "0", "0", seq, "I" * len(seq)]
    if md is not None:
        f.append(f"MD:Z:{md}")
        f.append("NM:i:0")
    return "\t".join(f)


def block(n, contig_pos, prefix="R", start=0, seq="ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"):
    """Uma leitura por (contig, pos), na ordem dada; nomes ``<prefix>_<idx>``."""

    return [sam(f"{prefix}_{start + i}", 0, c, p, 37, f"{len(seq)}M", seq, str(len(seq)))
            for i, (c, p) in enumerate(contig_pos[:n])]


def sorted_positions(n):
    half = n // 2
    return [("1", 1000 + 50 * i) for i in range(half)] + [("2", 1000 + 50 * i) for i in range(n - half)]


# ------------------------------------------------------------
# Ordem
# ------------------------------------------------------------

def test_coordinate_sorted_block():
    lines = HEADER + block(100, sorted_positions(100))
    m = sam_markers(lines)
    assert m["res_n"] == 100
    assert m["res_map_frac"] == 1.0
    assert m["res_q25_frac"] == 1.0
    assert m["res_n_ordered"] == 100
    assert m["res_within_monotone"] == pytest.approx(1.0)
    assert m["res_rho"] == pytest.approx(1.0)
    assert m["res_contig_cohesion"] > 0.9
    assert m["res_top_contigs"] == "1:50;2:50"
    assert m["markers_source"] == "gaia.rawness.markers"
    assert "head_n" not in m and "tail_n" not in m


def test_shuffled_block_low_monotonicity():
    pos = sorted_positions(200)
    random.Random(11).shuffle(pos)
    m = sam_markers(HEADER + block(200, pos))
    assert m["res_within_monotone"] < 0.75
    assert abs(m["res_rho"]) < 0.3
    assert m["res_contig_cohesion"] < 0.3


def test_sorted_markers_drive_rules_to_R3():
    m = sam_markers(HEADER + block(300, sorted_positions(300)))
    st = {"reads": 1000, "min_len": 30, "max_len": 100, "adapter_truseq13": 0}
    lh = {L: 10 for L in range(30, 101)}
    row = classify(st, lh, {70: 10, 60: 5}, markers=m)
    assert "sorted" in row["evidence"].split(";")
    # q25 = 1.0 >= 0.95 -> R4
    assert row["level"] == "R4"


def test_blocks_order_index_not_file_order_and_unmapped():
    # Linhas fora de ordem no SAM: a ordem do arquivo é dada pelo índice do nome.
    lines = block(40, sorted_positions(40), prefix="H")[::-1]
    lines += [sam(f"H_{40 + i}", 4, "*", 0, 0, "*", "ACGT" * 10) for i in range(10)]
    m = sam_markers(HEADER + lines)
    assert m["head_n"] == 50
    assert m["head_map_frac"] == pytest.approx(0.8)
    assert m["head_within_monotone"] == pytest.approx(1.0)


def test_few_ordered_reads_give_no_order_markers():
    m = sam_markers(HEADER + block(10, sorted_positions(10), prefix="T"))
    assert m["tail_n"] == 10 and m["tail_n_ordered"] == 10
    assert "tail_rho" not in m


def test_secondary_and_bad_names_are_skipped():
    lines = HEADER + block(30, sorted_positions(30))
    lines.append(sam("R_0", 256, "2", 5, 0, "40M", "A" * 40, "40"))     # secundária
    lines.append(sam("R_1", 2048, "2", 5, 60, "40M", "A" * 40, "40"))   # suplementar
    lines.append(sam("noblock", 0, "1", 5, 60, "40M", "A" * 40, "40"))
    lines.append(sam("R_x", 0, "1", 5, 60, "40M", "A" * 40, "40"))
    lines.append("short\tline")
    m = sam_markers(lines)
    assert m["res_n"] == 30
    assert m["dmg_reads"] == 30


def test_write_markers(tmp_path):
    m = sam_markers(HEADER + block(30, sorted_positions(30)))
    p = tmp_path / "x.markers.tsv"
    write_markers(m, p)
    from gaia.rawness.scan import read_kv
    kv = read_kv(p)
    assert kv["res_n"] == "30" and kv["dmg_reads"] == "30"


# ------------------------------------------------------------
# Dano
# ------------------------------------------------------------

X39 = "A" * 39


def test_forward_and_reverse_ct_damage():
    lines = HEADER + [
        # forward sem dano: ref C na 5', leitura C
        sam("R_0", 0, "1", 100, 37, "40M", "C" + X39, "40"),
        # forward com C->T na posição 1 (5')
        sam("R_1", 0, "1", 200, 37, "40M", "T" + X39, "0C39"),
        # reverse com C->T na 5' da leitura = G->A no fim do SEQ do SAM
        sam("R_2", 16, "1", 300, 37, "40M", X39 + "A", "39G0"),
        # reverse sem dano: ref G no fim do SEQ, SEQ G
        sam("R_3", 16, "1", 400, 37, "40M", X39 + "G", "40"),
    ]
    m = sam_markers(lines)
    assert m["dmg_reads"] == 4
    assert m["ct_5p1"] == pytest.approx(0.5)
    assert m["frac_reads_terminal_damage"] == pytest.approx(0.5)
    # nenhuma posição 3' com referência G (na orientação da leitura)
    assert math.isnan(m["ga_3p1"])


def test_reverse_strand_ga_damage_at_read_3prime():
    # reverse: SEQ do SAM começa com T sobre referência C -> na orientação
    # da leitura é G->A na extremidade 3'.
    lines = HEADER + [
        sam("R_0", 16, "1", 100, 37, "40M", "T" + X39, "0C39"),
        sam("R_1", 16, "1", 200, 37, "40M", "C" + X39, "40"),
    ]
    m = sam_markers(lines)
    assert m["ga_3p1"] == pytest.approx(0.5)
    assert math.isnan(m["ct_5p1"])
    assert m["frac_reads_terminal_damage"] == pytest.approx(0.5)


def test_damage_ignores_low_mapq_and_missing_md():
    lines = HEADER + [
        sam("R_0", 0, "1", 100, 20, "40M", "T" + X39, "0C39"),   # MAPQ < 25
        sam("R_1", 0, "1", 200, 37, "40M", "T" + X39),            # sem MD
        sam("R_2", 0, "1", 300, 37, "40M", "C" + X39, "40"),
    ]
    m = sam_markers(lines)
    assert m["dmg_reads"] == 1
    assert m["ct_5p1"] == 0.0
    assert m["frac_reads_terminal_damage"] == 0.0


def test_no_damage_reads_gives_nan():
    m = sam_markers(HEADER)
    assert m["dmg_reads"] == 0
    assert math.isnan(m["frac_reads_terminal_damage"])
    assert m["ct_interior"] == 0.0


# ------------------------------------------------------------
# CIGAR + MD
# ------------------------------------------------------------

def test_aligned_ref_bases_with_clip_insertion_deletion():
    seq = "GGACGTACTGA"            # 11 bases
    cigar = "2S3M1I2M1D3M"          # 2+3+1+2+3 = 11 da query; 8 alinhadas
    md = "1T3^A0C2"                 # mismatch T na 2a alinhada, deleção A, mismatch C na 6a
    out = _aligned_ref_bases(seq, cigar, md)
    assert [q for q, _ in out] == [2, 3, 4, 6, 7, 8, 9, 10]
    ref = dict(out)
    assert ref[3] == "T"
    assert ref[8] == "C"
    for q in (2, 4, 6, 7, 9, 10):
        assert ref[q] == seq[q]


def test_aligned_ref_bases_eq_x_and_hardclip():
    out = _aligned_ref_bases("ACGT", "1H2=2X", "2G0T0")
    assert out == [(0, "A"), (1, "C"), (2, "G"), (3, "T")]
    out = _aligned_ref_bases("ACGT", "4M", "0T3")
    assert out[0] == (0, "T")


def test_spearman():
    assert spearman([1, 2, 3, 4], [10, 20, 30, 40]) == pytest.approx(1.0)
    assert spearman([1, 2, 3, 4], [4, 3, 2, 1]) == pytest.approx(-1.0)
    assert spearman([1, 2, 3], [5, 5, 6]) == pytest.approx(0.8660254)
    assert math.isnan(spearman([1, 2], [1, 2]))
    assert math.isnan(spearman([1, 2, 3], [7, 7, 7]))

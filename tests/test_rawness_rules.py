"""Testes de gaia.rawness.rules.classify (RULES_v1)."""

import math

import pytest

from gaia.rawness.rules import classify
from gaia.rawness.tags import eager_role, tags_for

QUAL = {ord(c): 1000 for c in "#+5?FJ"}


def stats(n=1000, adapters=0, lmin=30, lmax=100, ill=None, trans=0, merged=0, uniform=0,
          dup_sampled=None, dup_distinct=None):
    return {
        "reads": n, "min_len": lmin, "max_len": lmax, "adapter_truseq13": adapters,
        "illumina_named": n if ill is None else ill, "tile_transitions": trans,
        "merged_prefix": merged, "uniform_qual_reads": uniform,
        "dup_sampled": n if dup_sampled is None else dup_sampled,
        "dup_distinct": n if dup_distinct is None else dup_distinct,
    }


def floor_hist(lmin=30, lmax=100):
    """Piso rígido: muitas leituras exatamente em lmin."""
    return {L: (200 if L == lmin else 20) for L in range(lmin, lmax + 1)}


def smooth_hist(lmin=30, lmax=100):
    """Sem piso: quase nada em lmin."""
    return {L: (1 if L == lmin else 20) for L in range(lmin, lmax + 1)}


def ev(row):
    return set(filter(None, row["evidence"].split(";")))


SORTED = {"res_n_ordered": 500, "res_within_monotone": 0.99, "res_q25_frac": 0.85,
          "res_map_frac": 0.5, "res_contig_cohesion": 0.9}
UNSORTED = {"res_n_ordered": 500, "res_within_monotone": 0.5, "res_q25_frac": 0.3,
            "res_map_frac": 0.3, "res_contig_cohesion": 0.0}


# ------------------------------------------------------------
# Níveis
# ------------------------------------------------------------

def test_R0_adapters():
    row = classify(stats(adapters=100), smooth_hist(), QUAL, tag="t", sample="s", library="l")
    assert row["level"] == "R0"
    assert {"untrimmed", "tile_instrument_order"} <= ev(row)
    assert row["adapter_frac"] == pytest.approx(0.1)
    assert row["eager_ready"] == "True"
    assert row["transformer"] == "none"
    assert row["eager_advice"] == "consistent with raw reads"
    assert row["rules_version"] == "v1"
    assert (row["tag"], row["sample"], row["library"]) == ("t", "s", "l")


def test_R0_threshold_is_5_percent():
    assert classify(stats(adapters=50), smooth_hist(), QUAL)["level"] == "R0"
    assert classify(stats(adapters=49), smooth_hist(), QUAL)["level"] == "R1"


def test_R0_adapters_decisive_without_instrument_order_or_markers():
    row = classify(stats(adapters=100, ill=0), smooth_hist(), QUAL)
    assert row["level"] == "R0"
    assert "no_mapped_sample" not in ev(row)


def test_R0_fixed_length():
    row = classify(stats(lmin=101, lmax=101, ill=0), {101: 1000}, QUAL)
    assert row["level"] == "R0"
    assert "untrimmed" in ev(row)


def test_R2_length_floor():
    row = classify(stats(), floor_hist(), QUAL)
    assert row["level"] == "R2"
    assert "length_floor" in ev(row)
    assert row["eager_ready"] == "True"
    assert "length floor 30 bp" in row["eager_advice"]


def test_R2_floor_needs_min_20():
    row = classify(stats(lmin=15), floor_hist(lmin=15), QUAL)
    assert row["level"] == "R1"


def test_R1_without_floor():
    row = classify(stats(), smooth_hist(), QUAL)
    assert row["level"] == "R1"
    assert "adapter-trimmed upstream: reads below" in row["eager_advice"]


def test_trimmed_without_markers_or_instrument_order_is_undetermined():
    row = classify(stats(ill=0), floor_hist(), QUAL)
    assert row["level"] == "R2?"
    assert "no_mapped_sample" in ev(row)
    assert row["eager_ready"] == "False"
    assert "UNDETERMINED" in row["eager_advice"]
    tags = tags_for(row["level"], row["modifiers"], row["flags"], row["transformer"])
    assert tags == ["UNDETERMINED"]
    assert eager_role(row["level"], tags) == "undetermined"
    assert classify(stats(ill=0), smooth_hist(), QUAL)["level"] == "R1?"


def test_instrument_order_evidence_avoids_question_mark():
    row = classify(stats(trans=5), floor_hist(), QUAL)
    assert "tile_instrument_order" in ev(row)
    assert "no_mapped_sample" not in ev(row)
    assert not row["level"].endswith("?")


@pytest.mark.parametrize("markers,level", [
    ({"res_map_frac": 1.0, "res_q25_frac": 0.76}, "R2?"),          # shuffled export, many low MAPQ
    ({"head_map_frac": 1.0, "head_q25_frac": 0.85}, "R2?"),        # file of up to 5,000 reads: no "res" part
    ({"res_map_frac": 0.94, "res_q25_frac": 0.75, "head_map_frac": 0.96}, "R2"),
    ({"res_map_frac": 1.0, "res_q25_frac": 0.81}, "R3"),
])
def test_trimmed_reads_that_nearly_all_align_are_not_called_raw(markers, level):
    row = classify(stats(ill=0), floor_hist(), QUAL, markers={"res_n": 15000, **markers})
    assert row["level"] == level
    assert ("nearly_all_reads_align" in ev(row)) == level.endswith("?")
    if level.endswith("?"):
        assert "check the origin of the file" in row["eager_advice"]


def test_unsorted_markers_avoid_question_mark():
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=UNSORTED)
    assert row["level"] == "R2"
    assert "no_mapped_sample" not in ev(row)


def test_tile_order_ambiguous():
    row = classify(stats(trans=50), floor_hist(), QUAL)   # razão 0.05
    assert "tile_order_ambiguous" in ev(row)
    assert "tile_instrument_order" not in ev(row)
    assert row["level"] == "R2?"
    assert row["eager_ready"] == "False"
    assert "tile order neither raw nor shuffled" in row["eager_advice"]


def test_tile_shuffled_is_export():
    row = classify(stats(trans=500), floor_hist(), QUAL)
    assert "tile_shuffled" in ev(row)
    assert row["level"] == "R3"
    assert row["transformer"] == "submitter"
    assert row["eager_ready"] == "False"
    assert row["eager_advice"].startswith("NOT RAW")


def test_R3_sorted_markers():
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=SORTED)
    assert "sorted" in ev(row)
    assert row["level"] == "R3"
    assert row["eager_ready"] == "False"


def test_R3_sorted_by_cohesion_only():
    m = dict(SORTED, res_within_monotone=0.5, res_contig_cohesion=0.85)
    assert classify(stats(ill=0), floor_hist(), QUAL, markers=m)["level"] == "R3"


def test_sorted_needs_200_ordered_reads():
    m = dict(SORTED, res_n_ordered=150)
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=m)
    assert "sorted" not in ev(row)
    assert row["level"] == "R2"


def test_R4_via_q25():
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=dict(SORTED, res_q25_frac=0.95))
    assert row["level"] == "R4"
    assert "already deduplicated/MAPQ-filtered" in row["eager_advice"]


def test_partial_sorted():
    m = dict(UNSORTED, head_n_ordered=60, head_within_monotone=0.95)
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=m)
    assert "partial_sorted" in ev(row)
    assert row["level"] == "R3"


def test_mapped_only():
    m = dict(UNSORTED, res_map_frac=0.97, res_q25_frac=0.85)
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=m)
    assert "mapped_only" in ev(row)
    assert row["level"] == "R3"
    # adaptadores >= 1% impedem mapped_only
    row = classify(stats(ill=0, adapters=20), floor_hist(), QUAL, markers=m)
    assert "mapped_only" not in ev(row)


def test_dedup_signature_full_mode_gives_R4():
    st = stats(n=20000, trans=10000, dup_sampled=20000, dup_distinct=19995)
    row = classify(st, floor_hist(), QUAL, mode="full")
    assert "dedup_signature" in ev(row)
    assert row["level"] == "R4"
    assert row["dup_rate"] == pytest.approx(0.00025)
    # em modo head a taxa de duplicação não é usada
    row = classify(st, floor_hist(), QUAL, mode="head")
    assert "dedup_signature" not in ev(row)
    assert math.isnan(row["dup_rate"])
    assert row["level"] == "R3"


# ------------------------------------------------------------
# Modificadores e flags
# ------------------------------------------------------------

def test_pmd_selected():
    m = {"dmg_reads": 300, "frac_reads_terminal_damage": 0.6, "ct_5p1": 0.4, "ct_5p2": 0.2,
         "ct_interior": 0.01, "ga_3p1": 0.3}
    row = classify(stats(adapters=100), smooth_hist(), QUAL, markers=m)
    assert "PMD_selected" in row["modifiers"].split(";")
    assert row["damage_profile"] == "damage_selected"
    assert row["level"] == "R0"
    assert row["eager_ready"] == "False"
    assert "damage-selected reads" in row["eager_advice"]
    tags = tags_for(row["level"], row["modifiers"], row["flags"], row["transformer"])
    assert eager_role(row["level"], tags) == "blocked"


def test_pmd_requires_200_informative_reads():
    m = {"dmg_reads": 199, "frac_reads_terminal_damage": 0.9}
    row = classify(stats(adapters=100), smooth_hist(), QUAL, markers=m)
    assert "PMD_selected" not in row["modifiers"]
    assert row["damage_profile"] == "not_assessed"


@pytest.mark.parametrize("p1,p2,inter,profile", [
    (0.01, 0.01, 0.01, "flat (full-UDG, modern, or damage removed)"),
    (0.12, 0.02, 0.01, "terminal-only (UDG-half-like)"),
    (0.30, 0.20, 0.01, "smooth_high (non-UDG)"),
    (0.08, 0.06, 0.01, "smooth_low (non-UDG trimmed, or low damage)"),
])
def test_damage_profiles(p1, p2, inter, profile):
    m = {"dmg_reads": 500, "frac_reads_terminal_damage": 0.2, "ct_5p1": p1, "ct_5p2": p2,
         "ct_interior": inter}
    assert classify(stats(adapters=100), smooth_hist(), QUAL, markers=m)["damage_profile"] == profile


def test_terminal_trim_suspected():
    m = {"dmg_reads": 1500, "frac_reads_terminal_damage": 0.2, "ct_5p1": 0.08, "ct_5p2": 0.06,
         "ct_interior": 0.01}
    row = classify(stats(), floor_hist(), QUAL, markers=m, udg="none")
    assert "terminal_trim_suspected" in row["modifiers"]
    assert "terminal bases may have been clipped" in row["eager_advice"]
    # não se aplica a UDG desconhecido nem a leituras não trimadas
    assert "terminal_trim_suspected" not in classify(stats(), floor_hist(), QUAL, markers=m)["modifiers"]
    assert "terminal_trim_suspected" not in classify(
        stats(adapters=100), floor_hist(), QUAL, markers=m, udg="none")["modifiers"]


def test_merged_reads_modifier():
    row = classify(stats(adapters=100, merged=20), smooth_hist(), QUAL)
    assert "merged_reads" in row["modifiers"]
    assert "merged_reads" not in classify(stats(adapters=100, merged=10), smooth_hist(), QUAL)["modifiers"]


def test_sra_lite_alphabet():
    q = {ord("?"): 5000, ord("$"): 100}
    row = classify(stats(adapters=100), smooth_hist(), q)
    assert "A_SRA_Lite_qualities" in row["flags"]
    assert row["eager_ready"] == "False"
    assert row["transformer"] == "archive_quality"
    assert row["qual_alphabet_size"] == 2
    assert "SRA Lite qualities" in row["eager_advice"]


def test_sra_lite_uniform_reads_and_export():
    row = classify(stats(trans=500, uniform=995), floor_hist(), QUAL)
    assert "A_SRA_Lite_qualities" in row["flags"]
    assert row["transformer"] == "submitter+archive_quality"


def test_too_few_reads_is_NA():
    row = classify(stats(n=99, adapters=50), smooth_hist(), QUAL)
    assert row["level"] == "NA"
    assert "too_few_reads_scanned" in ev(row)
    assert row["eager_ready"] == "False"
    assert classify({}, {}, {})["level"] == "NA"


def test_submitted_bam_with_export_is_archive_transformer():
    t0 = {"meta_submitted_bam": "True", "run_accession": "ERR0000001", "submitted_format": "BAM;BAI",
          "sra_original_files": "x.bam"}
    row = classify(stats(ill=0), floor_hist(), QUAL, markers=SORTED, tier0=t0)
    assert row["level"] == "R3"
    assert row["transformer"] == "archive"
    assert "A_submitted_BAM" in row["flags"]
    assert row["run_accession"] == "ERR0000001"
    assert row["submitted_format"] == "BAM;BAI"
    tags = tags_for(row["level"], row["modifiers"], row["flags"], row["transformer"])
    assert {"MAPPED_EXPORT", "SUBMITTED_BAM", "ARCHIVE_TRANSFORMED"} <= set(tags)


def test_submitted_bam_without_mapped_sample_is_undetermined():
    t0 = {"meta_submitted_bam": "True"}
    row = classify(stats(adapters=100), smooth_hist(), QUAL, tier0=t0)
    assert row["level"] == "R0?"
    assert "undetermined_head_unmappable" in ev(row)


def test_submitted_bam_raw_with_mapped_sample():
    t0 = {"meta_submitted_bam": "True"}
    row = classify(stats(adapters=100), smooth_hist(), QUAL, tier0=t0, markers=UNSORTED)
    assert row["level"] == "R0"
    assert row["transformer"] == "none"
    assert "likely unaligned BAM container" in row["eager_advice"]


def test_tier0_no_fastq_and_filename_tokens():
    t0 = {"meta_no_fastq": "True", "meta_filename_tokens": "rmdup;q30"}
    row = classify(stats(adapters=100), smooth_hist(), QUAL, tier0=t0)
    flags = row["flags"].split(";")
    assert "A_no_fastq" in flags
    assert "name:rmdup,q30" in flags
    tags = tags_for(row["level"], row["modifiers"], row["flags"], row["transformer"])
    assert {"NO_FASTQ", "FILENAME_PROCESSING_TOKENS"} <= set(tags)


def test_string_inputs_from_files_are_accepted():
    # read_kv/read_hist devolvem strings / chaves int: classify deve aceitar ambos.
    st = {k: str(v) for k, v in stats(adapters=100).items()}
    lh = {str(k): str(v) for k, v in smooth_hist().items()}
    m = {k: str(v) for k, v in UNSORTED.items()}
    row = classify(st, lh, QUAL, markers=m)
    assert row["level"] == "R0"

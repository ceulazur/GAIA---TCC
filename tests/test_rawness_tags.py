"""Testes de gaia.rawness.tags (vocabulário controlado e papel no eager)."""

import pytest

from gaia.rawness.tags import (
    BLOCKING_TAGS,
    EVIDENCE_RANK,
    LEVEL_TAG,
    RAWNESS_TAGS,
    RawnessCall,
    eager_role,
    tags_for,
    worst_role,
)


@pytest.mark.parametrize("level,tag,role", [
    ("R0", "RAW_UNTRIMMED", "raw"),
    ("R1", "RAW_TRIMMED", "raw"),
    ("R2", "RAW_TRIMMED_LENGTH_FLOOR", "raw"),
    ("R3", "MAPPED_EXPORT", "export"),
    ("R4", "MAPPED_EXPORT_FILTERED", "export"),
    ("R?", "UNDETERMINED", "undetermined"),
    ("R1?", "UNDETERMINED", "undetermined"),
    ("R2?", "UNDETERMINED", "undetermined"),
    ("NA", "UNDETERMINED", "undetermined"),
    ("", "UNDETERMINED", "undetermined"),
])
def test_level_tags_and_roles(level, tag, role):
    tags = tags_for(level)
    assert tags == [tag]
    assert eager_role(level, tags) == role


def test_all_emitted_tags_are_in_vocabulary():
    assert set(LEVEL_TAG.values()) <= set(RAWNESS_TAGS)
    assert BLOCKING_TAGS <= set(RAWNESS_TAGS)
    tags = tags_for("R3", "PMD_selected;terminal_trim_suspected,merged_reads",
                    "A_submitted_BAM;A_SRA_Lite_qualities;A_no_fastq;name:rmdup", "archive")
    assert set(tags) <= set(RAWNESS_TAGS)
    assert tags == ["MAPPED_EXPORT", "PMD_SELECTED", "TERMINAL_TRIM_SUSPECTED", "MERGED_READS",
                    "SUBMITTED_BAM", "SRA_LITE_QUALITIES", "NO_FASTQ",
                    "FILENAME_PROCESSING_TOKENS", "ARCHIVE_TRANSFORMED"]


@pytest.mark.parametrize("blocking,mods,flags,extra", [
    ("PMD_SELECTED", "PMD_selected", "", ()),
    ("SRA_LITE_QUALITIES", "", "A_SRA_Lite_qualities", ()),
    ("DUPLICATE_UPLOAD", "", "", ("DUPLICATE_UPLOAD",)),
])
@pytest.mark.parametrize("level", ["R0", "R2", "R3", "R4", "R?"])
def test_blocking_tags_win_over_any_level(blocking, mods, flags, extra, level):
    tags = tags_for(level, mods, flags, "", extra)
    assert blocking in tags
    assert eager_role(level, tags) == "blocked"


def test_transformer_tags():
    assert "ARCHIVE_TRANSFORMED" in tags_for("R4", transformer="archive")
    # archive_quality (SRA Lite) num R0 não é exportação transformada pelo arquivo
    assert "ARCHIVE_TRANSFORMED" not in tags_for("R0", transformer="archive_quality")
    assert "SUBMITTER_TRANSFORMED" in tags_for("R3", transformer="submitter")
    assert "SUBMITTER_TRANSFORMED" in tags_for("R3", transformer="submitter+archive_quality")
    assert tags_for("R0", transformer="none") == ["RAW_UNTRIMMED"]


def test_extra_tags_deduplicated_and_export_tags():
    tags = tags_for("R3", extra=("MAPPED_EXPORT", "", "DEDUPLICATED", "DEDUPLICATED"))
    assert tags == ["MAPPED_EXPORT", "DEDUPLICATED"]
    assert eager_role("R?", ["DEDUPLICATED"]) == "export"
    assert eager_role("R0", ["RAW_UNTRIMMED", "MERGED_READS", "SUBMITTED_BAM"]) == "raw"


def test_worst_role():
    assert worst_role([]) == ""
    assert worst_role(["", None]) == ""
    assert worst_role(["raw"]) == "raw"
    assert worst_role(["raw", "undetermined"]) == "undetermined"
    assert worst_role(["raw", "export", "undetermined"]) == "export"
    assert worst_role(["export", "blocked", "raw"]) == "blocked"
    # papel desconhecido (ex.: unaudited) pesa como undetermined
    assert worst_role(["raw", "unaudited"]) == "unaudited"
    assert worst_role(iter(["raw", "export"])) == "export"


def test_rawness_call_to_row():
    c = RawnessCall("ERR0000001", level="R0", tags=["RAW_UNTRIMMED", "MERGED_READS"], eager_role="raw")
    row = c.to_row()
    assert row["tags"] == "RAW_UNTRIMMED;MERGED_READS"
    assert row["run_accession"] == "ERR0000001"
    assert c.tags == ["RAW_UNTRIMMED", "MERGED_READS"]   # não altera o objeto
    assert RawnessCall("x").eager_role == "undetermined"


def test_evidence_rank_order():
    assert EVIDENCE_RANK["metadata_screen"] < EVIDENCE_RANK["gaia_head_scan"] \
        < EVIDENCE_RANK["gaia_head_mapped"] == EVIDENCE_RANK["rawaudit_head"] \
        < EVIDENCE_RANK["rawaudit_full"] == EVIDENCE_RANK["aadr_bam_audit"]

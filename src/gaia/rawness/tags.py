"""Vocabulário controlado de tags de rawness e papel para o nf-core/eager.

Cada chamada (nível + modificadores + flags) vira:

- ``tags``: lista ordenada de termos controlados (``RAWNESS_TAGS``);
- ``eager_role``: como o arquivo pode entrar no eager
    * ``raw``          leituras brutas (R0-R2) sem bloqueios
    * ``export``       exportação mapeada/processada (R3/R4, deduplicada)
    * ``blocked``      não deve entrar em nenhuma análise (SRA Lite, PMD, duplicata)
    * ``undetermined`` evidência insuficiente (``R?``, ``NA``, só metadados)

O ``guard`` usa ``eager_role`` para impedir que exportações mapeadas
sejam combinadas com leituras brutas novas na mesma amostra.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

RAWNESS_TAGS = {
    # nível de processamento
    "RAW_UNTRIMMED": "R0: demultiplexed, untrimmed reads (recommended deposit)",
    "RAW_TRIMMED": "R1: adapter-trimmed or merged, no hard length floor",
    "RAW_TRIMMED_LENGTH_FLOOR": "R2: adapter-trimmed with a hard minimum length",
    "MAPPED_EXPORT": "R3: only reads that aligned to a reference (exported from a BAM)",
    "MAPPED_EXPORT_FILTERED": "R4: mapped export, deduplicated and/or MAPQ-filtered",
    "UNDETERMINED": "processing level could not be decided from the available evidence",
    # modificadores
    "PMD_SELECTED": "damage-selected reads (PMDtools-like filter)",
    "TERMINAL_TRIM_SUSPECTED": "terminal bases probably clipped (damage under-estimated)",
    "MERGED_READS": "paired reads already collapsed (M_/MT_ names)",
    "DEDUPLICATED": "PCR duplicates already removed",
    # arquivo
    "SUBMITTED_BAM": "submitter deposited BAM/CRAM; FASTQ is an archive conversion",
    "SUBMITTED_FASTQ": "submitter deposited FASTQ",
    "UNALIGNED_READS_KEPT": "submitted BAM keeps unaligned reads",
    "SRA_LITE_QUALITIES": "base qualities replaced by SRA Lite placeholders (Q30/Q3)",
    "NO_FASTQ": "archive serves no FASTQ for this run",
    "FILENAME_PROCESSING_TOKENS": "submitted file name carries processing words (rmdup, realign, q30, ...)",
    "ARCHIVE_TRANSFORMED": "the archive (not the submitter) changed the reads",
    "SUBMITTER_TRANSFORMED": "the submitter deposited processed reads",
    "DUPLICATE_UPLOAD": "same reads deposited under another accession",
    "MODERN_REFERENCE": "modern reference panel, not ancient DNA",
}

LEVEL_TAG = {
    "R0": "RAW_UNTRIMMED",
    "R1": "RAW_TRIMMED",
    "R2": "RAW_TRIMMED_LENGTH_FLOOR",
    "R3": "MAPPED_EXPORT",
    "R4": "MAPPED_EXPORT_FILTERED",
}

BLOCKING_TAGS = {"SRA_LITE_QUALITIES", "PMD_SELECTED", "DUPLICATE_UPLOAD"}
EXPORT_TAGS = {"MAPPED_EXPORT", "MAPPED_EXPORT_FILTERED", "DEDUPLICATED"}

# Força da evidência (maior vence no registro).
EVIDENCE_RANK = {
    "rawaudit_full": 4,          # passagem completa + amostra mapeada
    "pilot_v0_full": 4,
    "aadr_bam_audit": 4,         # cabeçalho e leituras do BAM
    "gaia_full_mapped": 4,       # passagem completa + amostra mapeada, feita pelo GAIA
    "rawaudit_head": 3,          # início do arquivo + amostra mapeada
    "gaia_head_mapped": 3,
    "archive_records": 3,        # BAM submetido só com leituras alinhadas (SRA)
    "bam_index": 3,              # contagens do índice do BAM submetido
    "bam_tail": 3,               # fim de um BAM ordenado, onde ficam as leituras não alinhadas
    "bam_records": 3,            # primeiros registros de um BAM não ordenado, com leituras não alinhadas
    "bam_header": 2,             # só o que os comandos no cabeçalho do BAM declaram
    "gaia_full_scan": 2,         # arquivo inteiro, sem mapeamento
    "gaia_head_scan": 2,         # início do arquivo, sem mapeamento
    "metadata_screen": 1,        # só metadados de arquivo (ENA/SRA)
}


@dataclass
class RawnessCall:
    """Chamada harmonizada para um run (ou arquivo)."""

    run_accession: str
    level: str = "R?"
    tags: list = field(default_factory=list)
    eager_role: str = "undetermined"
    transformer: str = ""
    individual: str = ""
    study: str = ""
    path: str = ""
    mate: str = ""
    evidence_source: str = ""
    evidence_rank: int = 0
    source_file: str = ""
    evidence: str = ""
    advice: str = ""
    rules_version: str = ""

    def to_row(self) -> dict:
        d = asdict(self)
        d["tags"] = ";".join(self.tags)
        return d


def tags_for(level: str, modifiers="", flags="", transformer="", extra=()) -> list:
    """Converte nível/modificadores/flags (formato rawaudit) em tags controladas."""

    tags = []
    base = (level or "").rstrip("?")
    if base in LEVEL_TAG and not level.endswith("?"):
        tags.append(LEVEL_TAG[base])
    else:
        tags.append("UNDETERMINED")
    mods = {m for m in str(modifiers or "").replace(",", ";").split(";") if m}
    fl = {f for f in str(flags or "").split(";") if f}
    if "PMD_selected" in mods:
        tags.append("PMD_SELECTED")
    if "terminal_trim_suspected" in mods:
        tags.append("TERMINAL_TRIM_SUSPECTED")
    if "merged_reads" in mods:
        tags.append("MERGED_READS")
    if "A_submitted_BAM" in fl:
        tags.append("SUBMITTED_BAM")
    if "A_SRA_Lite_qualities" in fl:
        tags.append("SRA_LITE_QUALITIES")
    if "A_no_fastq" in fl:
        tags.append("NO_FASTQ")
    if any(f.startswith("name:") for f in fl):
        tags.append("FILENAME_PROCESSING_TOKENS")
    tr = str(transformer or "")
    if tr.startswith("archive") and base in ("R3", "R4"):
        tags.append("ARCHIVE_TRANSFORMED")
    elif tr.startswith("submitter"):
        tags.append("SUBMITTER_TRANSFORMED")
    for t in extra:
        if t and t not in tags:
            tags.append(t)
    return list(dict.fromkeys(tags))


def eager_role(level: str, tags) -> str:
    tags = set(tags)
    if tags & BLOCKING_TAGS:
        return "blocked"
    if tags & EXPORT_TAGS:
        return "export"
    if level in ("R0", "R1", "R2"):
        return "raw"
    return "undetermined"


ROLE_SEVERITY = {"blocked": 3, "export": 2, "undetermined": 1, "raw": 0}


def worst_role(roles) -> str:
    roles = [r for r in roles if r]
    if not roles:
        return ""
    return max(roles, key=lambda r: ROLE_SEVERITY.get(r, 1))

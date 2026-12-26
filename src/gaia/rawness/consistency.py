"""Consistency Auditor: o que os metadados afirmam contra o que as leituras mostram.

Quatro verificações determinísticas por run (plano, item 3.4):

=================  ==============================  ===================================
verificação        afirmação (rótulo)              evidência
=================  ==============================  ===================================
``udg``            tratamento UDG                  C->T na 1ª e na 2ª base (5')
``enrichment``     captura ou shotgun              fração das leituras sobre os sítios 1240k
``layout``         PAIRED/PE ou SINGLE/SE          leituras fundidas, nº de FASTQ servidos
``fastq_content``  submetido como FASTQ            nível R3/R4 (só leituras mapeadas)
=================  ==============================  ===================================

Cada rótulo é julgado separadamente, com a sua fonte (``table``,
``archive``, ``eager_sheet``, ``audit_sheet``): é comum o ENA dizer
``WGS`` e a tabela do artigo dizer ``1240K``. O resultado é

``consistent``  a evidência apoia o rótulo
``conflict``    a evidência contradiz o rótulo, com margem estatística
``undecided``   há rótulo, mas a evidência não basta (``reason`` diz por quê)

Nenhum rótulo é corrigido: conflito vai para revisão humana. O próprio
rótulo pode estar certo e o run trocado.

UDG. Sem tratamento, o dano decai aos poucos a partir da ponta; com
UDG parcial sobra quase só na primeira base. A razão entre os excessos
da 2ª e da 1ª base, (p2 - interior)/(p1 - interior), separa os dois
casos sem depender de quanto dano a amostra tem. Pontas mascaradas com
N (há FASTQ públicos assim) dão C->T = 0 em toda parte
e por isso contam como "não avaliável", não como UDG completo.
"""

from __future__ import annotations

import csv
import json
import math
import re

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from functools import lru_cache
from pathlib import Path

from .scan import run_accession_from_name
from .tags import RawnessCall

DEFAULT_CONFIG = Path(__file__).with_name("config") / "consistency.json"
CHECKS = ("udg", "enrichment", "layout", "fastq_content")
VERDICTS = ("consistent", "conflict", "undecided")

UDG_COLUMNS = ("UDG", "udg", "UDG_Treatment", "udg_treatment", "Library_Type", "library_type",
               "AADR_Library_Type")
CAPTURE_COLUMNS = ("Capture_Type", "capture_type", "Data_Type", "data_type", "library_strategy")
LAYOUT_COLUMNS = ("library_layout", "Library_Layout", "SeqType")


@lru_cache(maxsize=None)
def _bundled() -> dict:
    return json.loads(DEFAULT_CONFIG.read_text(encoding="utf-8"))


def load_config(path: str | Path | None = None) -> dict:
    """Limiares do pacote, ou de um arquivo com as mesmas chaves e outra ``version``."""

    base = _bundled()
    if not path:
        return base
    cfg = json.loads(Path(path).read_text(encoding="utf-8"))
    keys = {k for k in base if not k.startswith("_")}
    got = {k for k in cfg if not k.startswith("_")}
    if got != keys:
        raise ValueError(f"{path}: chaves ausentes ou desconhecidas: {sorted(got ^ keys)}")
    values = keys - {"version"}
    bad = [k for k in values if isinstance(cfg[k], bool) or not isinstance(cfg[k], (int, float))]
    if bad:
        raise ValueError(f"{path}: thresholds that are not numbers: {sorted(bad)}")
    if any(cfg[k] != base[k] for k in values) and cfg["version"] == base["version"]:
        raise ValueError(f"{path}: limiares alterados exigem uma 'version' diferente de {base['version']}")
    return cfg


# ------------------------------------------------------------
# Vocabulário dos rótulos
# ------------------------------------------------------------

def _tokens(value) -> list[str]:
    text = "" if value is None or value != value else str(value)
    return [t.strip().lower() for t in re.split(r"[;,|]+", text) if t.strip()]


def _single(kinds) -> str:
    """Um só tipo entre todas as bibliotecas; senão ``mixed``. ``""`` = não reconhecido."""

    kinds = set(kinds)
    if not kinds or "" in kinds:
        return ""
    return kinds.pop() if len(kinds) == 1 else "mixed"


UDG_WORDS = {
    "minus": "none", "none": "none", "no": "none", "non-udg": "none", "untreated": "none",
    "half": "half", "partial": "half", "udg-half": "half",
    "plus": "full", "full": "full", "udg-full": "full",
}


def norm_udg(value) -> str:
    """none | half | full | mixed | "" (vazio ou não reconhecido, como ``ss.USER``)."""

    return _single(UDG_WORDS.get(re.sub(r"^(ds|ss)\.", "", t), "") for t in _tokens(value))


def norm_capture(value) -> str:
    """shotgun | 1240k | capture (outro painel ou não dito) | mixed | ""."""

    out = []
    for t in _tokens(value):
        if t in ("wgs", "wga", "shotgun", "shotgun.diploid"):
            out.append("shotgun")
        elif re.search(r"1240k|390k|twistancientdna|twist1\.4m|arborprimeplus|arborcomplete|arborancestralplus", t):
            out.append("1240k")
        elif "capture" in t or t == "wxs":
            out.append("capture")
        else:
            out.append("")                      # OTHER, ReferenceGenome...
    return _single(out)


def norm_layout(value) -> str:
    return _single({"paired": "paired", "pe": "paired", "single": "single", "se": "single"}.get(t, "")
                   for t in _tokens(value))


# ------------------------------------------------------------
# Rótulos e evidência
# ------------------------------------------------------------

@dataclass
class Claim:
    """Um rótulo sobre um run e de onde ele veio."""

    check: str
    value: str                  # como escrito na fonte
    source: str                 # table | archive | eager_sheet | audit_sheet
    individual: str = ""
    n_fastq: int | None = None  # arquivos dados na própria fonte (planilha do eager)


@dataclass
class Finding:
    run_accession: str
    individual: str
    check: str
    claim: str
    claim_source: str
    verdict: str
    observed: str
    reason: str
    numbers: str = ""
    config_version: str = ""

    def to_row(self) -> dict:
        return asdict(self)


FINDING_COLUMNS = list(Finding.__dataclass_fields__)


def _num(row: dict, key: str) -> float:
    try:
        return float(row.get(key, "nan"))
    except (TypeError, ValueError):
        return float("nan")


def damage_shape(row: dict, cfg: dict | None = None) -> tuple[str, str, str]:
    """Forma do dano em 5': (observado, motivo, números).

    observado: ``untreated`` (decaimento gradual), ``partial`` (só na
    ponta), ``not_untreated`` (entre os dois, mas abaixo do mínimo de uma
    biblioteca sem tratamento), ``low`` (sem dano terminal relevante) ou
    ``""`` (não dá para dizer). Todos exigem ``z`` desvios-padrão.
    """

    c = cfg or load_config()
    n = _num(row, "dmg_reads")
    p1, p2, p0 = _num(row, "ct_5p1"), _num(row, "ct_5p2"), _num(row, "ct_interior")
    if math.isnan(n) or n < c["min_damage_reads"] or any(math.isnan(p) for p in (p1, p2, p0)):
        have = 0 if math.isnan(n) else int(n)
        return "", "too_few_mapped_reads", f"mapped_reads={have}"
    nums = f"ct_5p1={p1:.4f};ct_5p2={p2:.4f};ct_interior={p0:.4f};mapped_reads={int(n)}"
    n_per_read = _num(row, "n_per_read")
    if n_per_read >= c["masked_n_per_read"] or (p1 == p2 == p0 == 0 and n >= c["masked_min_reads"]):
        return "", "read_ends_masked", nums
    if "PMD_selected" in str(row.get("modifiers") or ""):
        return "", "damage_selected_reads", nums
    # Sítios com C na referência: contados, ou estimados (~20% das leituras).
    n1 = _num(row, "ct_5p1_sites")
    n1 = n * c["c_site_share"] if math.isnan(n1) else n1
    n2 = _num(row, "ct_5p2_sites")
    n2 = n * c["c_site_share"] if math.isnan(n2) else n2
    if min(n1, n2) < 1:
        return "", "too_few_mapped_reads", nums

    def var(p, m):                              # suavizado: p = 0 não dá variância 0
        q = (p * m + 1) / (m + 2)
        return q * (1 - q) / m

    v1, v2, v0 = var(p1, n1), var(p2, n2), var(p0, 5 * n1)
    e1, e2, z = p1 - p0, p2 - p0, c["z"]
    ratio = e2 / e1 if e1 > 0 else float("nan")
    sd1 = math.sqrt(v1 + v0)
    nums += f";ratio={ratio:.2f}"
    if e1 + z * sd1 < c["min_terminal_excess"]:
        return "low", "little_terminal_damage", nums
    if e1 - z * sd1 <= 0 or e1 < c["min_terminal_excess"]:
        return "", "weak_damage_signal", nums

    def score(t):                               # e2 = t * e1 ?
        return (e2 - t * e1) / math.sqrt(v2 + t * t * v1 + (1 - t) ** 2 * v0)

    if score(c["untreated_min_ratio"]) >= z:
        return "untreated", "damage_decays_gradually", nums
    if score(c["partial_udg_max_ratio"]) <= -z:
        return "partial", "damage_only_at_first_base", nums
    if score(c["untreated_min_ratio"]) <= -z:
        return "not_untreated", "second_base_damage_too_low_for_untreated", nums
    return "", "damage_shape_unclear", nums


def check_udg(label: str, row: dict, cfg: dict) -> tuple[str, str, str, str]:
    seen, why, nums = damage_shape(row, cfg)
    if label == "mixed":
        return "undecided", seen, "libraries_with_different_treatment", nums
    if not seen:
        return "undecided", "", why, nums
    if label == "full":
        excess = _num(row, "ct_5p1") - _num(row, "ct_interior")
        if seen == "low":
            return "consistent", seen, why, nums
        n1 = _num(row, "ct_5p1_sites")
        n1 = _num(row, "dmg_reads") * cfg["c_site_share"] if math.isnan(n1) else n1
        p1 = _num(row, "ct_5p1")
        if excess - cfg["z"] * math.sqrt(p1 * (1 - p1) / n1) > cfg["full_udg_max_excess"]:
            return "conflict", seen, "damage_too_high_for_full_udg", nums
        return "undecided", seen, "residual_damage", nums
    if seen == "low":
        # UDG completo, pontas cortadas, DNA moderno ou pouco dano: não distingue.
        return "undecided", seen, why, nums
    if seen == "not_untreated":
        return ("consistent" if label == "half" else "undecided"), seen, why, nums
    want = {"none": "untreated", "half": "partial"}[label]
    return ("consistent" if seen == want else "conflict"), seen, why, nums


def check_enrichment(label: str, row: dict, cfg: dict) -> tuple[str, str, str, str]:
    n, share, mt = _num(row, "target_reads"), _num(row, "on_target_share"), _num(row, "mt_share")
    nums = f"on_target_share={share:.3f};target_reads={0 if math.isnan(n) else int(n)};mt_share={mt:.2f}"
    if label == "mixed":
        return "undecided", "", "libraries_of_different_types", nums
    if math.isnan(n):
        return "undecided", "", "on_target_share_not_measured", ""
    if mt >= cfg["mostly_mt_share"]:
        # Captura de mtDNA, ou só o começo de um arquivo ordenado com o MT na frente.
        return "undecided", "mostly_mitochondrial", "reads_seen_are_mostly_mitochondrial", nums
    if n < cfg["min_target_reads"]:
        return "undecided", "", "too_few_mapped_reads", nums
    sd = math.sqrt(max(share * (1 - share), 1 / n) / n)
    if share - cfg["z"] * sd > cfg["capture_min_on_target"]:
        seen = "1240k_enriched"
    elif share + cfg["z"] * sd < cfg["shotgun_max_on_target"]:
        seen = "not_1240k_enriched"
    else:
        return "undecided", "", "on_target_share_unclear", nums
    if seen == "1240k_enriched":
        verdict = "conflict" if label == "shotgun" else "consistent"
        return verdict, seen, "many_reads_on_1240k_sites", nums
    if label == "capture":
        # Pode ser outro painel (exoma, cromossomo Y): só dá para dizer que não é 1240k.
        return "undecided", seen, "other_panel_or_shotgun", nums
    return ("consistent" if label == "shotgun" else "conflict"), seen, "few_reads_on_1240k_sites", nums


def check_layout(label: str, merged: bool, n_fastq: int | None) -> tuple[str, str, str, str]:
    """``n_fastq``: arquivos por run (ENA serve 1, 2 ou 3), None se desconhecido."""

    nums = "" if n_fastq is None else f"fastq_files={n_fastq}"
    if label == "mixed":
        return "undecided", "", "libraries_with_different_layout", nums
    if label == "paired":
        if merged:
            return "conflict", "merged_reads", "read_names_mark_merged_pairs", nums
        if n_fastq == 1:
            return "conflict", "single_file", "paired_label_but_one_fastq", nums
        if n_fastq:
            return "consistent", "separate_mates", "two_mate_files", nums
        return "undecided", "", "number_of_files_unknown", nums
    if n_fastq and n_fastq >= 2:
        return "conflict", "separate_mates", "single_label_but_two_fastq", nums
    if merged:
        return "consistent", "merged_reads", "merged_pairs_behave_as_single", nums
    if n_fastq == 1:
        return "consistent", "single_file", "one_fastq", nums
    return "undecided", "", "number_of_files_unknown", nums


def check_fastq_content(call: RawnessCall | None) -> tuple[str, str, str, str]:
    if call is None or call.level not in ("R0", "R1", "R2", "R3", "R4"):
        return "undecided", call.level if call else "", "level_not_settled", ""
    if call.level in ("R3", "R4"):
        return "conflict", call.level, "fastq_holds_only_mapped_reads", f"evidence={call.evidence_source}"
    return "consistent", call.level, "reads_not_restricted_to_mapped", f"evidence={call.evidence_source}"


# ------------------------------------------------------------
# De tabelas a rótulos
# ------------------------------------------------------------

def _first(row: dict, columns):
    for c in columns:
        if _tokens(row.get(c)) and str(row[c]).strip().lower() not in ("n/a", "na", "nan", "..", "unknown"):
            return str(row[c]).strip()
    return ""


RUN_COLUMNS = ("Run_ID", "run_accession", "Run", "run_accessions", "Run_Accession", "Genetic_ID_runs")


def runs_of_row(row: dict, run_column: str | None = None) -> list[str]:
    """Runs ENA/SRA citados numa linha (coluna dada, ou as usuais)."""

    runs = []
    for c in [run_column] if run_column else [c for c in RUN_COLUMNS if c in row]:
        v = row.get(c)
        if v is not None and v == v:
            runs += [t for t in re.split(r"[;,\s]+", str(v)) if re.match(r"^[EDS]RR\d+", t)]
    return list(dict.fromkeys(runs))


def claims_by_run(rows, id_column: str = "", links: dict | None = None, run_column: str | None = None,
                  source: str = "table") -> dict:
    """Rótulos por run a partir das linhas de uma tabela; ``links`` vem do Linker (run -> indivíduo)."""

    linked = defaultdict(list)
    for run, ind in (links or {}).items():
        linked[ind].append(run)
    out = defaultdict(list)
    for row in rows:
        ind = str(row.get(id_column) or "").strip() if id_column else ""
        claims = claims_from_table_row(row, source, ind)
        for run in dict.fromkeys([*runs_of_row(row, run_column), *linked.get(ind, [])]):
            out[run] += claims
    return dict(out)


def claims_from_eager(rows) -> dict:
    """Rótulos da planilha do nf-core/eager (``UDG_Treatment``, ``SeqType``) por run."""

    out = defaultdict(list)
    for row in rows:
        run = next((r for r in (run_accession_from_name(row.get(c) or "") for c in ("R1", "R2", "BAM")) if r), "")
        if run:
            claims = claims_from_table_row(row, "eager_sheet", row.get("Sample_Name") or "")
            for c in claims:                     # SE usando só um mate é legítimo: vale o que a planilha dá
                c.n_fastq = sum(str(row.get(k) or "").strip() not in ("", "NA") for k in ("R1", "R2")) or None
            out[run] += claims
    return dict(out)


def claims_from_table_row(row: dict, source: str = "table", individual: str = "") -> list[Claim]:
    """Rótulos de uma linha .janno/.ssf/AADR ou da planilha do nf-core/eager."""

    found = (("udg", _first(row, UDG_COLUMNS)), ("enrichment", _first(row, CAPTURE_COLUMNS)),
             ("layout", _first(row, LAYOUT_COLUMNS)))
    return [Claim(k, v, source, individual) for k, v in found if v]


def submitted_as_fastq(rec: dict) -> bool:
    """O autor depositou só FASTQ? (ENA; se vazio, os nomes originais no SRA)."""

    fmt = set(_tokens(rec.get("submitted_format")))
    if fmt:
        return fmt <= {"fastq"}
    names = _tokens(rec.get("sra_original_files"))
    return bool(names) and all(re.search(r"\.(fastq|fq)(\.(gz|bz2))?$", n) for n in names)


def claims_from_record(rec: dict) -> list[Claim]:
    """Rótulos do registro do arquivo público (Archive Scout)."""

    out = []
    if rec.get("library_strategy"):
        out.append(Claim("enrichment", rec["library_strategy"], "archive"))
    layout = rec.get("library_layout") or rec.get("sra_layout")
    if layout:
        out.append(Claim("layout", layout, "archive"))
    if submitted_as_fastq(rec):
        out.append(Claim("fastq_content", "FASTQ", "archive"))
    return out


NORMALIZERS = {"udg": norm_udg, "enrichment": norm_capture, "layout": norm_layout}


def n_fastq_of(rec: dict) -> int | None:
    files = [f for f in str(rec.get("fastq_ftp") or "").split(";") if f.strip()]
    return min(len(files), 2) or None


class ConsistencyAuditor:
    """Compara rótulos e leituras. Determinístico; não altera rótulo algum."""

    def __init__(self, registry=None, details: dict | None = None, records: dict | None = None,
                 config: dict | None = None):
        self.registry = registry
        self.details = details or {}
        self.records = records or {}
        self.config = config or load_config()

    def audit_run(self, run: str, claims) -> list[Finding]:
        """Julga cada rótulo; os do arquivo público e da auditoria entram sozinhos."""

        rec, row = self.records.get(run, {}), self.details.get(run, {})
        call = self.registry.get(run) if self.registry is not None else None
        claims = [*claims, *claims_from_record(rec)]
        if norm_udg(row.get("udg_metadata")) and not any(c.check == "udg" for c in claims):
            claims.append(Claim("udg", row["udg_metadata"], "audit_sheet"))
        merged = "merged_reads" in str(row.get("modifiers") or "") or bool(call and "MERGED_READS" in call.tags)
        individual = next((c.individual for c in claims if c.individual), "")
        out, seen = [], set()
        for c in claims:
            if (c.check, c.value, c.source) in seen:
                continue
            seen.add((c.check, c.value, c.source))
            if c.check == "fastq_content":
                verdict = check_fastq_content(call)
            else:
                label = NORMALIZERS[c.check](c.value)
                if not label:
                    verdict = ("undecided", "", "label_not_recognised", "")
                elif c.check == "udg":
                    verdict = check_udg(label, row, self.config)
                elif c.check == "enrichment":
                    verdict = check_enrichment(label, row, self.config)
                else:
                    verdict = check_layout(label, merged, c.n_fastq or n_fastq_of(rec))
            v, observed, reason, nums = verdict
            out.append(Finding(run, c.individual or individual, c.check, c.value, c.source, v, observed,
                               reason, nums, self.config["version"]))
        return out

    def audit(self, claims_by_run: dict) -> list[Finding]:
        runs = dict.fromkeys([*claims_by_run, *self.records, *self.details])
        return [f for run in runs for f in self.audit_run(run, claims_by_run.get(run, []))]


# ------------------------------------------------------------
# Leitura e escrita
# ------------------------------------------------------------

def read_details(paths) -> dict:
    """Tabelas ``--details`` do comando tag, ou ``audit_summary.tsv`` do rawaudit, por run.

    Com vários arquivos por run (mates), fica o que tem mais leituras mapeadas.
    """

    out: dict = {}
    for path in paths:
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                run = row.get("run_accession") or run_accession_from_name(row.get("library") or "") \
                    or run_accession_from_name(row.get("tag") or "")
                if not run:
                    continue
                old = out.get(run)
                if old is None or (_num(row, "dmg_reads") > _num(old, "dmg_reads")
                                   or math.isnan(_num(old, "dmg_reads"))):
                    out[run] = row
    return out


def write_findings(findings, path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FINDING_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(f.to_row() for f in findings)


def summarize(findings) -> dict:
    per: dict = defaultdict(Counter)
    for f in findings:
        per[f.check][f.verdict] += 1
    return {
        "runs": len({f.run_accession for f in findings}),
        "runs_with_conflict": len({f.run_accession for f in findings if f.verdict == "conflict"}),
        "checks": {c: {v: per[c][v] for v in VERDICTS} for c in CHECKS if c in per},
        "undecided_reasons": dict(Counter(f.reason for f in findings if f.verdict == "undecided").most_common()),
    }

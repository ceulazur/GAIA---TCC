"""Planner: decide até que tier cada run precisa ir e registra quanto isso custou.

Ordem, parando assim que o nível fica resolvido:

``prior``    chamada prévia baseada em leituras (evidência >= 3): custo zero
``tier0``    registros do arquivo (``scout``), para todos os demais, em lote
``tier2``    início do arquivo (local ou por HTTP Range), com amostra mapeada
             se houver índice bwa

O Tier 0 só pode resolver *exportação*, nunca *bruto*: "submetido como
FASTQ" não prova que as leituras são brutas (4 de 26 runs do piloto
submetidos como FASTQ eram exportações). A regra é BAM/CRAM submetido e
todas as leituras alinhadas segundo o SRA (``rules.json``, ``archive``).

``tier1``    cabeçalho e índice do BAM submetido, só para runs sem FASTQ
``tier3``    arquivo local inteiro (``full_scan``): ``undecided`` lê os que o
             início não resolveu; ``always`` lê todos; ``never`` (padrão) nenhum

O que continuar em aberto sai com ``next_step`` indicando o que falta.
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

from .bamheader import bam_urls, call_from_bam, read_bam
from .registry import RawnessRegistry
from .rules import load_rules
from .scan import individual_from_name, mate_from_name, run_accession_from_name
from .tagger import tag_file
from .tags import EVIDENCE_RANK, ROLE_SEVERITY, RawnessCall, eager_role, tags_for

FULL_SCAN = ("never", "undecided", "always")
PLAN_COLUMNS = ["run_accession", "individual", "n_files", "tiers", "settled", "level", "eager_role",
                "reason", "next_step", "bytes_read", "archive_status", "error"]


@dataclass
class Target:
    """Um run a auditar; ``files`` vazio = só no arquivo público."""

    run: str
    files: list = field(default_factory=list)
    individual: str = ""
    udg: str = "unknown"

    @property
    def key(self) -> str:
        return self.run or (self.files[0] if self.files else "")


@dataclass
class PlanEntry:
    run_accession: str
    individual: str = ""
    n_files: int = 0
    tiers: list = field(default_factory=list)
    settled: bool = False
    level: str = "R?"
    eager_role: str = "undetermined"
    reason: str = ""
    next_step: str = ""
    bytes_read: int = 0
    archive_status: str = ""
    error: str = ""

    def to_row(self) -> dict:
        return {**self.__dict__, "tiers": ">".join(self.tiers), "settled": str(self.settled)}


def targets_from_files(files) -> list[Target]:
    """Agrupa mates pelo run; arquivos sem acesso no nome viram alvos próprios."""

    out: dict = {}
    for f in files:
        run = run_accession_from_name(f)
        t = out.setdefault(run or str(f), Target(run=run, individual=individual_from_name(f)))
        t.files.append(str(f))
    for t in out.values():
        t.files.sort(key=lambda f: (mate_from_name(f) or "0", f))
    return list(out.values())


def settle_from_archive(rec: dict, rules: dict | None = None) -> RawnessCall | None:
    """R3 quando o BAM submetido só tem leituras alinhadas; None = precisa de leituras."""

    A = (rules or load_rules())["archive"]
    if str(rec.get("meta_submitted_bam")) != "True":
        return None
    try:
        share = float(rec.get("sra_aligned_share") or "nan")
    except ValueError:
        return None
    if not A["all_aligned_min_share"] <= share <= A["all_aligned_max_share"]:
        return None
    flags = "A_submitted_BAM"
    if rec.get("meta_no_fastq") == "True":
        flags += ";A_no_fastq"
    if rec.get("meta_filename_tokens"):
        flags += ";name:" + rec["meta_filename_tokens"].replace(";", ",")
    tags = tags_for("R3", "", flags, "archive")
    return RawnessCall(
        run_accession=rec["run_accession"], level="R3", tags=tags, eager_role=eager_role("R3", tags),
        transformer="archive", study=rec.get("study_accession", ""),
        evidence_source="archive_records", evidence_rank=EVIDENCE_RANK["archive_records"],
        evidence=f"submitted_BAM;sra_aligned_share={share:.4f};R4_not_excluded",
        advice="NOT RAW: every read in the submitted BAM is aligned (unmapped reads were removed); "
               "request raw reads",
        rules_version=(rules or load_rules())["version"],
    )


def is_settled(call: RawnessCall) -> bool:
    return call.eager_role == "blocked" or call.level in ("R0", "R1", "R2", "R3", "R4")


class Planner:
    def __init__(self, registry: RawnessRegistry | None = None, scout=None, rules: dict | None = None,
                 bwa_index: str | None = None, threads: int = 2, max_reads: int = 20000,
                 max_tier: int = 2, rescan: bool = False, tag=tag_file, workers: int = 1,
                 full_scan: str = "never", scan_dir: str | None = None, read_bam=read_bam):
        if full_scan not in FULL_SCAN:
            raise ValueError(f"full_scan must be one of {FULL_SCAN}: {full_scan!r}")
        self.registry = registry or RawnessRegistry()
        self.scout, self.rules = scout, rules or load_rules()
        self.bwa_index, self.threads, self.max_reads = bwa_index, threads, max_reads
        self.max_tier, self.rescan, self.tag = max_tier, rescan, tag
        self.workers = workers               # runs lidos ao mesmo tempo (= conexões ao arquivo público)
        self.full_scan, self.scan_dir, self.read_bam = full_scan, scan_dir, read_bam
        self.records: dict = {}

    def run(self, targets):
        """Devolve (chamadas, uma por arquivo; entradas do plano, uma por run)."""

        priors = {}
        if not self.rescan:
            for t in targets:
                c = self.registry.get(t.run) if t.run else None
                if c and c.evidence_rank >= 3 and is_settled(c):
                    priors[t.key] = c
        ask = [t.run for t in targets if t.run and t.key not in priors]
        if self.scout and ask:
            before = self.scout.stats["bytes"]
            self.records = self.scout.lookup(ask)
            share = (self.scout.stats["bytes"] - before) // len(set(ask))
        else:
            share = 0
        calls, plan = [], []
        with ThreadPoolExecutor(self.workers) as pool:       # map mantém a ordem dos alvos
            for cs, e in pool.map(lambda t: self._one(t, priors.get(t.key), share), targets):
                calls += cs
                plan.append(e)
        return calls, plan

    def _finish(self, t, e, call, reason, next_step=""):
        e.settled, e.level, e.eager_role = is_settled(call), call.level, call.eager_role
        e.reason, e.next_step = reason, next_step
        e.individual = e.individual or call.individual
        out = []
        for f in t.files or [call.path]:
            c = RawnessCall(**{**call.__dict__, "tags": list(call.tags)})
            c.path, c.mate = f, mate_from_name(f)
            c.individual = t.individual or call.individual
            out.append(c)
        return out, e

    def _one(self, t: Target, prior, share):
        e = PlanEntry(run_accession=t.run, individual=t.individual, n_files=len(t.files))
        if prior:
            e.tiers.append("prior")
            return self._finish(t, e, prior, f"reused {prior.evidence_source}")
        rec = self.records.get(t.run, {})
        if rec:
            e.tiers.append("tier0")
            e.bytes_read += share
            e.archive_status = f"ena={rec.get('ena_status')};sra={rec.get('sra_status')}"
            call = settle_from_archive(rec, self.rules)
            if call and not (t.files and self.full_scan == "always"):
                return self._finish(t, e, call, "submitted BAM holds only aligned reads")
        sources = t.files or ([rec["head_url"]] if rec.get("head_url") else [])
        open_call = RawnessCall(run_accession=t.run, tags=["UNDETERMINED"], evidence="not_read",
                                study=rec.get("study_accession", ""))
        if not sources:
            return self._from_bam(t, e, rec, open_call)
        if self.max_tier < 2:
            return self._finish(t, e, open_call, "archive records do not settle the level", "read_head")
        whole = bool(t.files) and self.full_scan == "always"
        e.tiers.append("tier3" if whole else "tier2")
        call = self._read(t, e, rec, sources, whole)
        if t.files and self.full_scan == "undecided" and (call is None or not is_settled(call)):
            e.tiers.append("tier3")
            whole, call = True, self._read(t, e, rec, sources, True) or call
        if call is None:
            return self._finish(t, e, open_call, "reads could not be opened", "check_file")
        e.error = "" if is_settled(call) else e.error
        call.study = call.study or rec.get("study_accession", "")
        part = "whole file" if whole else "head of the file"
        if is_settled(call):
            return self._finish(t, e, call, f"settled from the {part}")
        todo = "map_sample" if not self.bwa_index else "request_raw_reads" if whole else "full_scan"
        return self._finish(t, e, call, f"{part} is not decisive", todo)

    def _from_bam(self, t, e, rec, open_call):
        """Tier 1: o run não tem FASTQ; lê só o cabeçalho e o índice do BAM submetido."""

        if rec.get("meta_no_fastq") != "True":
            return self._finish(t, e, open_call, "no reads available", "provide_fastq")
        bam, index = bam_urls(rec)
        if not bam or self.max_tier < 1:
            return self._finish(t, e, open_call, "no reads available", "read_submitted_bam")
        e.tiers.append("tier1")
        try:
            info = self.read_bam(bam, index)
        except (OSError, EOFError, RuntimeError, ValueError) as err:
            e.error = f"{type(err).__name__}: {err}"
            return self._finish(t, e, open_call, "submitted BAM could not be read", "read_submitted_bam")
        e.bytes_read += info.bytes_read
        call = call_from_bam(info, t.run, rec.get("study_accession", ""), self.rules, no_fastq=True)
        call.path = bam
        if is_settled(call):
            return self._finish(t, e, call, "settled from the submitted BAM header and index")
        return self._finish(t, e, call, "BAM header and index are not decisive", "convert_bam_and_scan")

    def _read(self, t, e, rec, sources, whole):
        """Melhor chamada entre os arquivos do run, ou None se nenhum pôde ser lido.

        Com ``full_scan="always"`` os dois mates são lidos até o fim, e um arquivo truncado
        deixa o run em aberto: a chamada do outro mate não o torna utilizável.
        """

        call, more = None, {"full": True, "scan_dir": self.scan_dir} if whole else {}
        every = whole and self.full_scan == "always"
        for src in sources:              # senão, o segundo mate só é lido se o primeiro não resolver
            try:
                c, row = self.tag(src, registry=self.registry, bwa_index=self.bwa_index,
                                  max_reads=self.max_reads, threads=self.threads, udg=t.udg,
                                  tier0=rec, individual=t.individual, rescan=True, rules=self.rules, **more)
            except (OSError, EOFError, RuntimeError, ValueError) as err:
                e.error = f"{type(err).__name__}: {err}"
                if whole:
                    return None
                continue
            e.bytes_read += int((row or {}).get("bytes_read") or 0)
            if call is None or (is_settled(c), ROLE_SEVERITY[c.eager_role]) > (
                    is_settled(call), ROLE_SEVERITY[call.eager_role]):
                call = c
            if is_settled(c) and not every:
                break
        return call


def summarize(plan) -> dict:
    return {
        "runs": len(plan),
        "settled": sum(e.settled for e in plan),
        "settled_by": dict(Counter(e.tiers[-1] for e in plan if e.settled and e.tiers)),
        "roles": dict(Counter(e.eager_role for e in plan)),
        "next_steps": dict(Counter(e.next_step for e in plan if e.next_step)),
        "bytes_read": sum(e.bytes_read for e in plan),
        "errors": sum(bool(e.error) for e in plan),
    }

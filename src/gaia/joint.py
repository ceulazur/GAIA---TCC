"""Pipeline único: tabela de indivíduos + lista de runs -> um só conjunto de saídas.

Ordem de execução (``gaia curate --table X.janno --runs Y.ssf``):

1. ``records``      registros do arquivo público (Archive Scout)
2. ``linking``      run -> indivíduo (lista de runs e Linker)
3. ``metadata``     normalização e ontologia (``pipeline``)
4. ``audit``        nível de processamento das leituras (Planner)
5. ``consistency``  rótulos contra leituras (Consistency Auditor)
6. ``report``       tabela conjunta, registro de mudanças, revisão, planilha do eager

A ligação vem antes dos metadados porque estudos ``aggregate_only`` (só
contagens por nível) precisam sair da tabela antes de qualquer etapa que
escreva algo por indivíduo.

Princípios mantidos: nada é inferido sem evidência, rótulos nunca são
corrigidos, e o que o GAIA não decide vai para ``review.tsv``.
"""

from __future__ import annotations

import csv
import json
import re

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from time import perf_counter

from .ingestion import read_table as read_metadata
from .pipeline import CONDITIONS, run_pipeline_detailed
from .rawness.fullscan import compare_sketches, write_duplicates
from .rawness.consistency import (
    LAYOUT_COLUMNS, UDG_COLUMNS, ConsistencyAuditor, claims_from_table_row, norm_udg, runs_of_row, write_findings,
)
from .rawness.guard import EAGER_COLUMNS, check_eager_input, write_report
from .rawness.linker import Linker, id_column_of, read_individuals, read_table
from .rawness.planner import Planner, Target, targets_from_files
from .rawness.registry import RawnessRegistry
from .rawness.scan import run_accession_from_name
from .rawness.scout import write_records
from .rawness.tagger import tag_file
from .rawness.tags import LEVEL_TAG
from .report import write_curation_result

RUN_FIELDS = ["run_accession", "sample_accession", "study_accession", "link_status", "level", "eager_role",
              "modifiers", "archive_flags", "evidence_tier", "aligned_share", "duplicates",
              "label_check", "label_conflicts", "eager_input", "review_items"]
LOG_FIELDS = ["lane", "component", "individual", "run_accession", "field", "old_value", "new_value",
              "evidence", "abstained"]
REVIEW_FIELDS = ["lane", "component", "individual", "run_accession", "field", "value", "reason"]
MODIFIER_TAGS = ("PMD_SELECTED", "TERMINAL_TRIM_SUSPECTED", "MERGED_READS", "DEDUPLICATED")
DUPLICATE_MIN_READS = 100_000          # abaixo disso, contagens iguais podem ser coincidência
STRAND = {"ds": "double", "double": "double", "ss": "single", "single": "single"}
TWO_COLOUR = re.compile(r"nextseq|novaseq|miniseq|iseq", re.I)
FOUR_COLOUR = re.compile(r"hiseq|miseq|genome analyzer|bgiseq|dnbseq|mgiseq", re.I)


@dataclass
class RunLink:
    """Indivíduos de um run e como se soube."""

    run: str
    individuals: list = field(default_factory=list)
    status: str = "unlinked"           # declared | linked | conflict | ambiguous | unlinked | not_in_table
    reason: str = ""
    review: bool = False
    candidates: list = field(default_factory=list)


@dataclass
class JointResult:
    rows: list
    columns: list
    log: list
    review: list
    eager: list
    excluded: list
    aggregate: list
    links: list
    findings: list
    metadata: object
    records: dict
    calls: list
    plan: list
    guard: object
    details: list
    summary: dict
    shared_reads: list = field(default_factory=list)       # pares de arquivos com as mesmas leituras


# ------------------------------------------------------------
# Entradas
# ------------------------------------------------------------

def read_run_list(path) -> dict:
    """{run: linha} de um ``.ssf``/TSV com ``run_accession``, ou de uma lista com um run por linha."""

    with open(path, encoding="utf-8-sig") as fh:
        first = fh.readline()
    if "run_accession" not in re.split(r"[\t,]", first.strip()):
        runs = [ln.split()[0] for ln in Path(path).read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
        return {r: {"run_accession": r} for r in runs}
    out: dict = {}
    for row in read_table(path):
        for run in runs_of_row(row, "run_accession"):
            if run in out and declared_ids(out[run]) != declared_ids(row):
                raise ValueError(f"{path}: {run} appears with different individuals")
            out[run] = row
    return out


def declared_ids(row: dict) -> list[str]:
    text = row.get("poseidon_IDs") or row.get("Poseidon_ID") or row.get("individual") or ""
    return [t.strip() for t in re.split(r"[;,]", text) if t.strip().lower() not in ("", "n/a", "na")]


# ------------------------------------------------------------
# Ligação
# ------------------------------------------------------------

def combine_link(run: str, declared, link, known, guess=()) -> RunLink:
    """Junta o que a lista de runs declara com o que os nomes no arquivo público dizem.

    ``guess``: indivíduos da tabela que o Linker reconhece nos IDs declarados,
    para listas que usam outra grafia (``BOL004`` na lista, ``BOL004.AG`` na tabela).
    """

    said, named = ";".join(declared), link.individual if link.status == "linked" else ""
    inside = [d for d in declared if d in known]
    if not declared:
        return RunLink(run, [named] if named else [], link.status, link.reason, link.needs_review,
                       list(link.candidates))
    if named and (inside or guess) and named not in (inside or guess):
        other = sorted(inside or guess)
        return RunLink(run, [], "conflict", f"run list says {said}, archive names say {named}", True,
                       [*other, named])
    if inside:
        disputed = link.status in ("conflict", "ambiguous")
        missing = [d for d in declared if d not in inside]
        reason = "stated in the run list" + ("; archive names agree" if named else "")
        reason += f"; archive names: {link.reason}" if disputed else ""
        reason += "; not in the table: " + ",".join(missing) if missing else ""
        return RunLink(run, inside, "declared", reason, disputed or bool(missing), list(link.candidates))
    if named:
        return RunLink(run, [named], "linked", f"run list says {said}, not an ID of the table; {link.reason}", True)
    if len(guess) == 1 and link.status == "unlinked":
        return RunLink(run, sorted(guess), "linked", f"run list says {said}, close to this ID of the table; "
                       "archive names do not help", True)
    if link.status != "unlinked":
        return RunLink(run, [], link.status, f"run list says {said}; {link.reason}", True, list(link.candidates))
    return RunLink(run, [], "not_in_table", f"run list says {said}, which the table does not have", True,
                   sorted(guess))


def find_duplicates(records: dict, shared_reads=()) -> dict:
    """{run: runs com as mesmas leituras}, pelos MD5, pelas contagens ou pelas próprias leituras.

    ``shared_reads``: pares de ``compare_sketches``, quando os arquivos foram lidos por inteiro.
    """

    groups = defaultdict(set)
    for run, r in records.items():
        md5 = ";".join(sorted(filter(None, (r.get("fastq_md5") or "").split(";"))))
        if md5:
            groups["md5", md5].add(run)
        n, b = str(r.get("read_count") or ""), str(r.get("base_count") or "")
        if n.isdigit() and b.isdigit() and int(n) >= DUPLICATE_MIN_READS:
            groups["count", n, b].add(run)
    for i, pair in enumerate(shared_reads):
        a, b = run_accession_from_name(pair["a"]), run_accession_from_name(pair["b"])
        if pair["D_v1"] and a in records and b in records:
            groups["reads", i] |= {a, b}
    out = defaultdict(set)
    for runs in groups.values():
        for run in runs:
            out[run] |= runs - {run}
    return {run: sorted(v) for run, v in out.items() if v}


# ------------------------------------------------------------
# Planilha do nf-core/eager
# ------------------------------------------------------------

def _strandedness(*rows) -> str:
    for row in rows:
        for col in ("library_built", "Library_Built"):
            v = STRAND.get(str(row.get(col) or "").strip().lower())
            if v:
                return v
        for col in UDG_COLUMNS:                    # ``ds.half`` traz os dois rótulos
            kinds = set(re.findall(r"\b(ds|ss)\.", str(row.get(col) or "").lower()))
            if len(kinds) == 1:
                return STRAND[kinds.pop()]
    return ""


def _udg(*rows) -> str:
    for row in rows:
        for col in UDG_COLUMNS:
            v = norm_udg(row.get(col))
            if v:
                return v
    return ""


def fastq_pair(files) -> tuple[str, str]:
    """(R1, R2) entre os arquivos de um run; R2 vazio = single-end."""

    mates = {m: next((f for f in files if re.search(rf"_(R)?{m}\.(fastq|fq)(\.gz)?$", str(f))), "") for m in "12"}
    if mates["1"] and mates["2"]:
        return mates["1"], mates["2"]
    return (str(files[0]), "") if len(files) == 1 else ("", "")


def eager_row(run, ind, call, record, run_row, table_row, files, conflicts, duplicate_of="", pooled=False):
    """(linha da planilha, "") ou (None, motivo). Não preenche nada que não esteja declarado."""

    if pooled:
        return None, "run of more than one individual"
    if call is None or call.eager_role != "raw":
        return None, f"reads are {call.eager_role if call else 'unaudited'} ({call.level if call else 'no call'})"
    if duplicate_of:
        return None, f"same reads as {duplicate_of}"
    if any(f.check == "udg" for f in conflicts):
        return None, "UDG label contradicted by the reads"
    udg = _udg(run_row, table_row)
    if udg not in ("none", "half", "full"):
        return None, "UDG treatment mixed" if udg else "UDG treatment not stated"
    strand = _strandedness(run_row, table_row)
    if not strand:
        return None, "library strandedness not stated"
    model = record.get("instrument_model") or run_row.get("instrument_model") or ""
    colour = "2" if TWO_COLOUR.search(model) else "4" if FOUR_COLOUR.search(model) else ""
    if not colour:
        return None, f"colour chemistry unknown for instrument {model!r}"
    urls = ["https://" + u for u in (record.get("fastq_ftp") or "").split(";") if u]
    r1, r2 = fastq_pair(files or urls)
    if not r1:
        return None, "FASTQ files missing or not recognised as one file or one pair"
    return {"Sample_Name": re.sub(r"[^A-Za-z0-9_.-]", "_", ind), "Library_ID": run, "Lane": "1",
            "Colour_Chemistry": colour, "SeqType": "PE" if r2 else "SE",
            "Organism": "Homo sapiens (modern human)", "Strandedness": strand, "UDG_Treatment": udg,
            "R1": r1, "R2": r2 or "NA", "BAM": "NA"}, ""


# ------------------------------------------------------------
# Execução
# ------------------------------------------------------------

class _Known:
    """Entrega ao Planner os registros já consultados, sem nova consulta à rede."""

    def __init__(self, records):
        self.records, self.stats = records, {"bytes": 0}

    def lookup(self, runs):
        return {r: self.records.get(r, {}) for r in runs}


def _text(v) -> str:
    return "" if v is None or v != v else str(v)


def _drop_aggregate(studies, runs, run_rows, records, links, people):
    """Runs e indivíduos dos estudos que só podem aparecer como contagem."""

    study_of = {r: records[r].get("study_accession") or run_rows[r].get("study_accession") or "" for r in runs}
    unknown = [r for r in runs if not study_of[r]]
    if unknown:
        raise ValueError(f"--aggregate-only: the study of {len(unknown)} run(s) is not known; "
                         "repeat when the public archive answers, or give study_accession in the run list")
    absent = sorted(set(studies) - set(study_of.values()))
    if absent:
        raise ValueError(f"--aggregate-only: no run belongs to {', '.join(absent)}")
    hidden_runs = {r for r in runs if study_of[r] in studies}
    hidden = {p.id for p in people if p.studies & set(studies)}
    for r in hidden_runs:                      # na dúvida, o candidato também sai
        hidden.update(links[r].individuals, links[r].candidates)
    unnamed = sum(not links[r].individuals and not links[r].candidates for r in hidden_runs)
    return study_of, hidden_runs, hidden, unnamed


def run_joint(table, runs, schema, scout, *, onto=None, llm=None, vocabulary=None, id_column="",
              files=(), prior=(), prior_dups=(), details=None, targets=None, bwa_index=None, threads=2,
              max_reads=20000, max_tier=2, workers=1, aggregate_only=(), cfg=None, tag=tag_file,
              full_scan="never", scan_dir=None,
              progress=lambda message: None) -> JointResult:
    """Executa as duas linhas. ``runs`` é ``{run: linha da lista}`` (ver ``read_run_list``)."""

    times, clock = {}, perf_counter()

    def lap(stage):
        nonlocal clock
        now = perf_counter()
        times[stage] = round(now - clock, 2)
        clock = now
        progress(f"{stage}: {times[stage]} s")

    df = read_metadata(table)
    id_column = id_column or id_column_of([dict.fromkeys(df.columns)])
    if id_column not in df.columns:
        raise ValueError(f"{table}: give the column of the individual (--id-column)")
    ids = [_text(v).strip() for v in df[id_column]]
    repeated = [i for i, n in Counter(ids).items() if n > 1 or not i]
    if repeated:
        raise ValueError(f"{table}: {id_column} is empty or repeated ({repeated[:3]}); the joint table "
                         "needs one individual per row")
    people = read_individuals(table, id_column)

    # 1-2. registros e ligação
    records = scout.lookup(runs) if runs else {}
    lap("records")
    linker, known = Linker(people), set(ids)
    by_name = {ln.run_accession: ln for ln in linker.link(records.values())}
    links = {r: combine_link(r, said, by_name[r], known,
                             set().union(*(linker.match_name(d, known)[1] for d in said)))
             for r in runs for said in [declared_ids(runs[r])]}
    hidden_runs, hidden, unnamed, study_of = set(), set(), 0, {}
    if aggregate_only:
        study_of, hidden_runs, hidden, unnamed = _drop_aggregate(
            set(aggregate_only), runs, runs, records, links, people)
        df = df[[i not in hidden for i in ids]].reset_index(drop=True)
        ids = [i for i in ids if i not in hidden]
        if not ids:
            raise ValueError("--aggregate-only: no individual is left in the table")
    lap("linking")

    # 3. metadados
    result = run_pipeline_detailed(df, schema, onto=onto, llm=llm, cfg=cfg or CONDITIONS["B2"],
                                   vocabulary=vocabulary, dynamic_schema=True)
    lap("metadata")

    # 4. leituras
    registry = RawnessRegistry()
    for p in prior:
        registry.load(p)
    for p in prior_dups:
        registry.load_pilot_duplicates(p)
    local = {t.run: t.files for t in targets_from_files(files) if t.run}
    foreign = sorted(set(local) - set(runs))
    if foreign:
        raise ValueError(f"FASTQ of runs that are not in the run list: {', '.join(foreign[:5])}")
    details = dict(details or {})

    def tag_and_keep(path, **kw):
        call, row = tag(path, targets=targets, **kw)
        if row and (call.run_accession not in details or not details[call.run_accession].get("dmg_reads")):
            details[call.run_accession] = row
        progress(f"reads {call.run_accession}: {call.level} {call.eager_role}")
        return call, row

    todo = [Target(run=r, files=local.get(r, []), udg=_udg(runs[r]) or "unknown",
                   individual=";".join(links[r].individuals)) for r in runs]
    planner = Planner(registry=registry, scout=_Known(records), bwa_index=bwa_index, threads=threads,
                      max_reads=max_reads, max_tier=max_tier, tag=tag_and_keep,
                      workers=workers, full_scan=full_scan, scan_dir=scan_dir)
    calls, plan = planner.run(todo)
    for c in calls:
        registry.add(c)
    lap("audit")

    aggregate = []
    if hidden_runs:
        count = Counter((study_of[r], registry.get(r).level, registry.get(r).eager_role) for r in hidden_runs)
        aggregate = [{"study_accession": s, "level": lv, "eager_role": role, "runs": n}
                     for (s, lv, role), n in sorted(count.items())]
    # Daqui em diante nada dos estudos agregados é visível, nem outros runs dos mesmos indivíduos.
    gone = hidden_runs | {r for r in runs if hidden & {*links[r].individuals, *links[r].candidates,
                                                       *declared_ids(runs[r])}}
    total_runs = len(runs)
    head_bytes = sum(e.bytes_read for e in plan)
    runs = {r: v for r, v in runs.items() if r not in gone}
    records = {r: v for r, v in records.items() if r not in gone}
    calls = [c for c in calls if c.run_accession not in gone]
    # Só os arquivos deste conjunto: a pasta pode guardar leituras de outros estudos.
    here = set(runs)
    shared_reads = compare_sketches(
        p for p in Path(scan_dir).glob("*.sketch.bin") if run_accession_from_name(p.name) in here
    ) if scan_dir and Path(scan_dir).is_dir() else []
    plan = [e for e in plan if e.run_accession not in gone]

    # 5. rótulos
    table_rows = dict(zip(ids, df.to_dict("records")))
    auditor = ConsistencyAuditor(registry, details, records)
    findings = {}
    for run, row in runs.items():
        who = links[run].individuals
        claims = claims_from_table_row(row, "run_list", ";".join(who))
        for ind in who:
            # O rótulo da tabela resume todas as bibliotecas do indivíduo; o layout é sempre do run.
            claims += claims_from_table_row(
                {k: v for k, v in table_rows[ind].items() if k not in LAYOUT_COLUMNS}, "table", ind)
        findings[run] = auditor.audit_run(run, claims)
    lap("consistency")

    # 6. saídas
    duplicates = find_duplicates(records, shared_reads)
    log, review = _metadata_events(result, ids)
    eager, excluded, chosen = [], [], {}
    names: dict = {}
    for run in runs:
        ln, call, dup = links[run], registry.get(run), duplicates.get(run, [])
        conflicts = [f for f in findings[run] if f.verdict == "conflict"]
        who = ";".join(ln.individuals)
        _run_events(log, review, run, who, ln, call, findings[run], dup, next(
            (e for e in plan if e.run_accession == run), None))
        if ln.individuals:
            row, why = eager_row(run, ln.individuals[0], call, records[run], runs[run],
                                 table_rows[ln.individuals[0]], local.get(run, []), conflicts,
                                 next((d for d in dup if chosen.get(d)), ""), len(ln.individuals) > 1)
        else:
            row, why = None, "no individual linked"
        if row and names.setdefault(row["Sample_Name"], who) != who:
            raise ValueError(f"{who} e {names[row['Sample_Name']]} dariam o mesmo Sample_Name no eager")
        chosen[run] = bool(row)
        if row:
            eager.append(row)
        else:
            excluded.append({"run_accession": run, "individual": who, "reason": why})
    guard = check_eager_input(eager, registry, individuals={
        r: links[r].individuals[0] for r in runs if links[r].individuals}) if eager else None
    if guard and not guard.passed:
        raise RuntimeError("the eager sheet did not pass its own guard: "
                           + "; ".join(i.message for i in guard.issues if i.severity == "ERROR"))
    rows, columns = _joint_rows(result, ids, runs, records, links, registry, findings, duplicates, chosen, review)
    lap("report")

    n_abst = sum(e["abstained"] == "True" for e in log)
    summary = {
        "individuals": len(ids), "runs": len(runs), "joint_rows": len(rows),
        "individuals_without_runs": sum(not r["run_accession"] for r in _view(rows, columns)),
        "links": dict(Counter(links[r].status for r in runs)),
        "levels": dict(Counter(registry.get(r).level for r in runs)),
        "roles": dict(Counter(registry.get(r).eager_role for r in runs)),
        "label_verdicts": dict(Counter(f.verdict for fs in findings.values() for f in fs)),
        "log_entries": len(log), "abstentions": n_abst, "review_items": len(review),
        "eager_runs": len(eager), "eager_excluded": dict(Counter(e["reason"] for e in excluded)),
        "archive_errors": sum("error" in v.get("ena_status", "") + v.get("sra_status", "") for v in records.values()),
        "read_errors": sum(bool(e.error) for e in plan),
        "aggregate_only": {"studies": len(set(aggregate_only)), "runs_counted": len(hidden_runs),
                           "individuals_removed": len(hidden), "other_runs_removed": len(gone - hidden_runs),
                           "runs_without_a_named_individual": unnamed} if aggregate_only else None,
        "cost": {"seconds": times, "total_seconds": round(sum(times.values()), 2), "runs_processed": total_runs,
                 "archive_bytes": scout.stats["bytes"], "archive_requests": scout.stats["requests"],
                 "archive_cache_hits": scout.stats["cache_hits"], "read_bytes": head_bytes,
                 "llm": {k: llm.stats[k] for k in ("calls", "cache_hits", "tokens", "seconds", "failed_calls")}
                 if llm else None},
    }
    return JointResult(rows, columns, log, review, eager, excluded, aggregate, [links[r] for r in runs],
                       [f for fs in findings.values() for f in fs], result, records, calls, plan, guard,
                       [{**row, "run_accession": r} for r, row in details.items() if r in runs], summary,
                       shared_reads)


# ------------------------------------------------------------
# Um só registro de mudanças e uma só lista de revisão
# ------------------------------------------------------------

def _entry(lane, component, ind, run, field_, old, new, evidence, abstained=False) -> dict:
    return dict(zip(LOG_FIELDS, (lane, component, ind, run, field_, _text(old), _text(new), evidence,
                                 str(bool(abstained)))))


def _metadata_events(result, ids):
    log, review, seen = [], [], set()

    def flag(component, pos, rid, field_, value, reason):
        ind = ids[pos - 1] if pos else rid
        if (ind, field_) not in seen:
            seen.add((ind, field_))
            review.append(dict(zip(REVIEW_FIELDS, ("metadata", component, ind, "", field_, _text(value), reason))))

    for s in result.suggestions:
        # Uma sugestão traz um valor proposto: vale mais do que a abstenção do mesmo campo.
        prop = s.get("proposed")
        flag(s.get("agent", ""), s.get("source_row"), s.get("record_id", ""), s["field"], s.get("original"),
             (f"proposed {prop}: " if prop else "") + _text(s.get("justification")))
    for c in result.changes:
        ind = ids[c.source_row - 1] if c.source_row else c.record_id
        gave_up = c.origin == "abstain"
        log.append(_entry("metadata", c.agent, ind, "", c.field, c.original, c.final,
                          f"{c.origin}:{c.rule_id}" + (f" {c.justification}" if c.justification else ""), gave_up))
        if gave_up:
            flag(c.agent, c.source_row, c.record_id, c.field, c.original, c.justification or c.rule_id)
        elif c.origin == "llm":                # nenhum valor vindo do modelo fica sem conferência
            flag(c.agent, c.source_row, c.record_id, c.field, c.original,
                 f"model chose {_text(c.final)}: {c.justification or c.rule_id}")
    return log, review


def _run_events(log, review, run, who, ln, call, found, dup, entry):
    def flag(component, lane, field_, value, reason):
        review.append(dict(zip(REVIEW_FIELDS, (lane, component, who, run, field_, value, reason))))

    log.append(_entry("runs", "linker", who, run, "individual", "", who, f"{ln.status}: {ln.reason}", not who))
    if ln.review:
        flag("linker", "runs", "individual", who or ";".join(ln.candidates), f"{ln.status}: {ln.reason}")
    evidence = f"{call.evidence_source or 'none'}: {call.evidence}"
    open_ = call.eager_role == "undetermined"
    log.append(_entry("runs", "rawness_auditor", who, run, "level", "", call.level, evidence, open_))
    log.append(_entry("runs", "rawness_auditor", who, run, "eager_role", "", call.eager_role,
                      ";".join(call.tags), open_))
    if open_:
        todo = f"; next step: {entry.next_step}" if entry and entry.next_step else ""
        flag("rawness_auditor", "runs", "level", call.level, (entry.reason if entry else "undetermined") + todo
             + (f"; {entry.error}" if entry and entry.error else ""))
    if dup:
        log.append(_entry("runs", "reporter", who, run, "duplicates", "", ";".join(dup),
                          "same MD5, same number of reads and bases, or the same reads"))
        flag("reporter", "runs", "duplicates", ";".join(dup), "these runs hold the same reads")
    for f in found:                            # o rótulo nunca muda: valor antigo = valor novo
        log.append(_entry("runs", "consistency_auditor", who, run, f.check, f.claim, f.claim,
                          f"{f.claim_source} label {f.verdict}: {f.reason} {f.numbers}".strip(),
                          f.verdict == "undecided"))
        if f.verdict == "conflict":
            flag("consistency_auditor", "runs", f.check, f.claim,
                 f"{f.claim_source} says {f.claim}, reads look {f.observed} ({f.numbers})")


def _joint_rows(result, ids, runs, records, links, registry, findings, duplicates, chosen, review):
    base = list(result.curated.columns)
    # Uma coluna da tabela com o nome de um campo do run fica intacta; a do run recebe o sufixo.
    name = {c: c + "_audited" if c in base else c for c in RUN_FIELDS}
    by_ind = defaultdict(list)
    for r in runs:
        for ind in links[r].individuals:
            by_ind[ind].append(r)
    items = Counter()
    for v in review:
        if v["run_accession"]:
            items["run", v["run_accession"]] += 1
        else:
            items["individual", v["individual"]] += 1
    rows = []
    for ind, person in zip(ids, result.curated.to_dict("records")):
        person = {k: _text(v) for k, v in person.items()}
        for run in by_ind.get(ind) or [""]:
            extra = dict.fromkeys(RUN_FIELDS, "")
            extra["review_items"] = str(items["individual", ind] + (items["run", run] if run else 0))
            if run:
                call, rec, found = registry.get(run), records[run], findings[run]
                verdicts = {f.verdict for f in found}
                extra.update(
                    run_accession=run, sample_accession=rec.get("sample_accession", ""),
                    study_accession=rec.get("study_accession", ""), link_status=links[run].status,
                    level=call.level, eager_role=call.eager_role,
                    modifiers=";".join(t for t in call.tags if t in MODIFIER_TAGS),
                    archive_flags=";".join(t for t in call.tags if t not in MODIFIER_TAGS
                                           and t not in LEVEL_TAG.values() and t != "UNDETERMINED"),
                    evidence_tier=call.evidence_source, aligned_share=rec.get("sra_aligned_share", ""),
                    duplicates=";".join(duplicates.get(run, [])),
                    label_check=next((v for v in ("conflict", "consistent", "undecided") if v in verdicts), ""),
                    label_conflicts=";".join(f"{f.check}:{f.claim_source}={f.claim}" for f in found
                                             if f.verdict == "conflict"),
                    eager_input=str(chosen[run]),
                )
            rows.append({**person, **{name[k]: v for k, v in extra.items()}})
    return rows, base + [name[c] for c in RUN_FIELDS]


def _view(rows, columns):
    """As linhas com os nomes padrão dos campos do run."""

    own = dict(zip(RUN_FIELDS, columns[-len(RUN_FIELDS):]))
    return [{k: r[c] for k, c in own.items()} for r in rows]


# ------------------------------------------------------------
# Escrita
# ------------------------------------------------------------

def write_tsv(path, columns, rows) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def write_joint(out, res: JointResult, schema, onto=None, license_declared="", meta=None) -> Path:
    """Escreve tudo em ``out`` (pasta nova). ``joint.tsv`` tem chave indivíduo + ``run_accession``."""

    from .rawness.cli import write_calls
    from .rawness.planner import PLAN_COLUMNS

    out = Path(out)
    (out / "runs").mkdir(parents=True, exist_ok=True)
    write_tsv(out / "joint.tsv", res.columns, res.rows)
    write_tsv(out / "change_log.tsv", LOG_FIELDS, res.log)
    write_tsv(out / "review.tsv", REVIEW_FIELDS, res.review)
    write_tsv(out / "eager_excluded.tsv", ["run_accession", "individual", "reason"], res.excluded)
    if res.eager:
        write_tsv(out / "eager_input.tsv", EAGER_COLUMNS, res.eager)
        write_report(res.guard, out / "runs", "eager_guard")
    if res.aggregate:
        write_tsv(out / "aggregate_counts.tsv", ["study_accession", "level", "eager_role", "runs"], res.aggregate)
    write_tsv(out / "runs" / "links.tsv", ["run_accession", "individual", "status", "reason", "candidates"],
              [{"run_accession": x.run, "individual": ";".join(x.individuals), "status": x.status,
                "reason": x.reason, "candidates": ";".join(x.candidates)} for x in res.links])
    write_calls(res.calls, out / "runs" / "rawness_calls.tsv")
    write_tsv(out / "runs" / "plan.tsv", PLAN_COLUMNS, [e.to_row() for e in res.plan])
    write_records(res.records.values(), out / "runs" / "archive_records.tsv")
    write_tsv(out / "runs" / "details.tsv", list(dict.fromkeys(["run_accession", *(k for d in res.details for k in d)])),
              res.details)
    write_findings(res.findings, out / "runs" / "consistency.tsv")
    if res.shared_reads:
        write_duplicates(res.shared_reads, out / "runs" / "shared_reads.tsv")
    write_curation_result(out / "metadata", res.metadata, schema, onto=onto, license_declared=license_declared,
                          meta=meta)
    (out / "summary.json").write_text(json.dumps({**res.summary, "run": meta or {}}, indent=2, ensure_ascii=False,
                                                 default=str), encoding="utf-8")
    (out / "report.md").write_text(render_report(res), encoding="utf-8")
    return out


def render_report(res: JointResult) -> str:
    s, c = res.summary, res.summary["cost"]
    show = lambda d: ", ".join(f"{k} {v}" for k, v in d.items()) or "none"   # noqa: E731
    lines = [
        "# GAIA joint report", "",
        f"{s['individuals']} individuals, {s['runs']} runs, {s['joint_rows']} rows in `joint.tsv`.", "",
        "| | |", "|---|---|",
        f"| Links | {show(s['links'])} |",
        f"| Processing level | {show(s['levels'])} |",
        f"| Role for nf-core/eager | {show(s['roles'])} |",
        f"| Labels against reads | {show(s['label_verdicts'])} |",
        f"| Change log | {s['log_entries']} entries, {s['abstentions']} abstentions |",
        f"| For human review | {s['review_items']} items in `review.tsv` |",
        f"| nf-core/eager sheet | {s['eager_runs']} runs; left out: {show(s['eager_excluded'])} |",
        f"| Failures | archive {s['archive_errors']} runs, reads {s['read_errors']} runs |", "",
        "## Cost", "",
        f"{c['total_seconds']} s ({show(c['seconds'])}).",
        f"Archive records: {c['archive_bytes']:,} bytes in {c['archive_requests']} requests, "
        f"{c['archive_cache_hits']} runs from cache. Reads: {c['read_bytes']:,} bytes.",
        "Language model: " + (f"{c['llm']['calls']} calls, {c['llm']['tokens']} tokens, "
                              f"{c['llm']['cache_hits']} from cache, {c['llm']['failed_calls']} failed."
                              if c["llm"] else "not used."),
    ]
    if s["aggregate_only"]:
        a = s["aggregate_only"]
        lines += ["", "## Studies reported only as counts", "",
                  f"{a['runs_counted']} runs of {a['studies']} study(ies) appear only in `aggregate_counts.tsv`; "
                  f"{a['individuals_removed']} individuals and {a['other_runs_removed']} other runs of theirs "
                  "were removed from every other file."]
        if a["runs_without_a_named_individual"]:
            lines += ["", f"**Check by hand:** {a['runs_without_a_named_individual']} of these runs could not be "
                      "tied to any individual, so a row of theirs may still be in the table."]
    return "\n".join(lines) + "\n"

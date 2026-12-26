# GAIA × rawness auditor: implementation map

Status as of 26 Dec 2026. This map covers:

- integrating the FASTQ rawness auditor (`~/adna_clinical/rawness_audit_pilot` and `rawaudit_nf`, RULES_v1) into GAIA;
- tagging the downloaded FASTQs;
- stopping nf-core/eager before a mapped-read export is merged with newly downloaded raw reads;
- one pipeline, `gaia curate`, that handles metadata and reads together.

Paths under `~/adna_clinical` and in `Claude outputs/` are on the author's computer and are not in this repository.

Literature and positioning: [LITERATURE_REVIEW.md](LITERATURE_REVIEW.md).

## 1. Why

- An ENA/SRA "FASTQ" is often not raw. In the pilot, 214 of 240 local files were mapped-read exports. In a sample of 83 Minotaur runs, 58 (70%) were; weighted by the file formats of all 4,890 Minotaur runs with an ENA FASTQ, the estimate is about 87%.
- nf-core/eager merges every library that shares a `Sample_Name`.
- If an old export (R3/R4: unmapped reads removed, often deduplicated or MAPQ-filtered) is merged with a new raw download (R0–R2), the merged sample's statistics are silently wrong: endogenous %, preseq complexity, duplication, damage and contamination.
- GAIA already curates the descriptive metadata. The auditor adds **read-level provenance** (FAIR R1.2) taken from the data itself.

## 2. Architecture

There are two ways in. **`gaia curate`** starts from a metadata table and a list of public runs:

```
 table (.janno/TSV) + runs (.ssf/list/study)
   │
   ├─► Archive Scout ─► Linker ─────────────────────────────────┐  ENA/SRA records; run → individual
   ├─► metadata: rules ─► normaliser ─► ontology ───────────────┤
   └─► Planner ─► head scan ─► RULES_v1 ─► Consistency Auditor ─┤  opens a FASTQ only if the records do not settle it
                                                                ▼
             joint.tsv · change_log.tsv · review.tsv · eager_input.tsv (suitable runs only)
```

**The Nextflow check** starts from FASTQ files or an nf-core/eager sheet:

```
            ┌──────────────── prior reviews (adna_clinical) ────────────────┐
            │ pilot v0 (240 files) · rawaudit v1 (Minotaur 83) ·            │
            │ AADR BAM audit (10,016 runs) · American metadata screen (757) │
            └───────────────────────────────┬───────────────────────────────┘
                                            ▼
 (ENA/SRA records are looked up first by GAIA_RAWNESS_PLAN; exports settled there are not opened)

 downloaded FASTQ ──► GAIA_RAWNESS_TAG ─► registry lookup (rank ≥ 3 → reuse)
 (raw/<study>/        (per file)          else: scan head (Tier 2)
  <ind>__<RUN>.fq.gz)                           → bwa aln sample (Tier 3, optional)
                                                → RULES_v1 → tags + eager_role
                          │
                          ▼
                   GAIA_RAWNESS_MERGE ─► rawness_tags.tsv + rawness_report.md
                          │
 eager_input.tsv ───────► GAIA_RAWNESS_GUARD ─► PASS → eager_input.guarded.tsv → nf-core/eager
 (or draft built          (G1…G8 rules)        STOP → exit 2 + rawness_guard.md (why)
  from file names)
                          │
                          ▼
 GAIA curation (scripts/curate.py --rawness-calls rawness_tags.tsv …)
   RawnessAuditorAgent → new columns Read_Processing_Level, Rawness_Tags,
   Eager_Role, Rawness_Evidence + Change log + RW01–RW05 diagnostics + review queue
```

## 3. Components

| # | Component | Path | Status |
|---|---|---|---|
| C1 | Tier-2 head scanner (Python port of `fqscan` head mode; local gz/plain/BAM and HTTP range) | `src/gaia/rawness/scan.py` | done |
| C2 | Tier-3 markers from SAM: order, mapping, terminal damage (no pysam) | `src/gaia/rawness/markers.py` | done |
| C3 | RULES_v1 classifier (faithful port, plus two GAIA guards that answer `R?` for trimmed reads: no mapped sample and no instrument order, or nearly every read aligns). Thresholds live in one file, `src/gaia/rawness/config/rules.json`; changing a value requires a new `version` | `src/gaia/rawness/rules.py` | done |
| C4 | Tag vocabulary (20 terms), `eager_role`, evidence ranks | `src/gaia/rawness/tags.py` | done |
| C5 | Registry of prior reviews (5 formats auto-detected; precedence by evidence rank) | `src/gaia/rawness/registry.py` | done |
| C6 | Tagger: registry, then scan, then map, then classify; disagreements recorded | `src/gaia/rawness/tagger.py` | done |
| C7 | Pre-eager guard G1–G8; exit code 2 = STOP | `src/gaia/rawness/guard.py` | done |
| C8 | GAIA agent `RawnessAuditorAgent` plus `curate.py --rawness-calls` | `src/gaia/rawness/agent.py`, `scripts/curate.py` | done |
| C9 | CLI `python -m gaia.rawness {scout,link,plan,scan,header,dups,markers,classify,tag,check,guard,registry}`; entry point `gaia-rawness` | `src/gaia/rawness/cli.py` | done |
| C10 | Nextflow modules PLAN / TAG / MERGE / GUARD, subworkflow `PRE_EAGER_RAWNESS`, `main.nf` | `nextflow/` | done (see `nextflow/README.md`) |
| C11 | Guarded launcher: guard, then nf-core/eager only on PASS (eager 2.x in Nextflow 22.10.6, since newer versions cannot run DSL1) | `scripts/run_eager_guarded.sh` | done |
| C12 | Tests | `tests/test_rawness_*.py`, `tests/test_joint.py`, `tests/test_eager_launcher.py` | done |
| C13 | FAIR score dimension "content-verified read provenance" | `src/gaia/fair.py` | **todo** |
| C14 | Full-mode scan for local files: rawaudit's `fqscan.c`, compiled on first use. Gives the dedup signature, a sample from the start, middle and end, an error on truncated or broken files, and sketches that find the same reads in two runs. Options `--full` / `--full-scan` / `--full_scan` | `src/gaia/rawness/fullscan.py`, `src/gaia/rawness/native/fqscan.c` | done |
| C15 | Archive Scout (Tier 0): ENA and SRA records per run, batched, retried, validated and cached; failures are reported and never cached | `src/gaia/rawness/scout.py` | done |
| C16 | RO-Crate / PROV-O export of the calls (`wasDerivedFrom` submitted object, `wasAttributedTo` submitter vs archive) | planned: `src/gaia/rawness/prov.py` | **todo** |
| C17 | Genotype-level identity for "same individual, different library" (READ/KIN/NGSCheckMate) | guard G8 upgrade | **todo** |
| C18 | Batch mapping: load the bwa index once per batch. Today each file reloads hs37d5, about 2–3 min per file | `tagger.py` / TAG module | **todo** |
| C19 | Planner: prior call, then archive records, then head scan, stopping once the level is settled; records bytes read and the recommended next step per run | `src/gaia/rawness/planner.py` | done |
| C20 | Tier-1 BAM reading for runs with no FASTQ: header commands, index counts, first records and the end of a sorted file, in a few small requests. CRAM is not read | `src/gaia/rawness/bamheader.py`, `gaia-rawness header`, Planner | done |
| C21 | Linker: ties public runs to the individuals of a metadata table through three archive names (sample alias, library, submitted files); abstains when they disagree. Optional model suggestions, never used as links | `src/gaia/rawness/linker.py`, `gaia-rawness link` | done |
| C22 | Consistency Auditor: UDG, capture/shotgun, layout and FASTQ labels compared with the reads; each label source judged on its own; conflicts go to review and no label is changed. Thresholds in `src/gaia/rawness/config/consistency.json` | `src/gaia/rawness/consistency.py`, `gaia-rawness check`, `curate.py --rawness-details` | done |
| C23 | One pipeline for both lanes: archive records, linking, metadata, read audit, label checks, then one joint table (individual + run), one change log, one review list and an eager sheet limited to suitable runs. `--aggregate-only` studies appear only as counts by level | `src/gaia/joint.py`, `gaia curate` | done (see `experiments/joint_2026-12`) |
| C24 | Curator agent removed; its cross-field checks (coordinate swap, date interval) are rules. Revised ontology mapper is the default, the original stays as condition `B2O`. All 66 stored benchmark runs replay with no cell changed | `src/gaia/rules.py` (`row_holds`), `src/gaia/agents.py`, `experiments/reeval_2026-12/code/replay.py` | done |

### Tag → eager role

| role | tags that trigger it | effect in the guard |
|---|---|---|
| `raw` | RAW_UNTRIMMED (R0), RAW_TRIMMED (R1), RAW_TRIMMED_LENGTH_FLOOR (R2) | allowed |
| `export` | MAPPED_EXPORT (R3), MAPPED_EXPORT_FILTERED (R4), DEDUPLICATED, any BAM input | G1 STOP if mixed with `raw`; G2 STOP if alone (warning with `--allow_exports`) |
| `blocked` | SRA_LITE_QUALITIES, PMD_SELECTED, DUPLICATE_UPLOAD | G3 STOP |
| `undetermined` | UNDETERMINED (R?, NA, metadata-only) | G5 STOP if the sample also has `raw` or `export`; otherwise warning (STOP with `--strict`) |
| `unaudited` | no call | G4 STOP if the sample also has `raw` or `export`; otherwise warning (STOP with `--strict`) |

The eight guard rules are listed in [`nextflow/README.md`](../../nextflow/README.md#guard-rules).

### Evidence precedence (the registry keeps the strongest call)

| rank | source |
|---|---|
| 4 | rawaudit full, pilot v0 full pass plus mapping, GAIA full scan plus mapped sample, AADR BAM-header audit |
| 3 | rawaudit head plus mapped sample, GAIA head plus mapped sample, archive records showing a submitted BAM with every read aligned, the index, end or records of a submitted BAM |
| 2 | GAIA head or full scan without mapping, commands in a BAM header |
| 1 | metadata screen (ENA/SRA file metadata only) |

## 4. How to run

After `pip install -e .`, `gaia-rawness` can replace `PYTHONPATH=src python3 -m gaia.rawness`, and `gaia` runs the full pipeline.

```bash
# (0) Everything in one command: metadata, links, reads, labels, eager sheet
gaia curate --table my.janno --runs my.ssf --out results/my --obo uberon-basic.obo --bwa-index hs37d5.fa --targets 1240k.snp

A=~/adna_clinical
PRIOR="$A/rawness_audit_pilot/results/rawness_calls_v0.tsv,$A/rawaudit_nf/validation/minotaur83_audit_summary.tsv,$A/rawaudit_nf/validation/aadr_PRJEB106907_rawness_audit_final.tsv,Claude outputs/american_cohort_rawness_screen.tsv"

# (a) Tag the downloaded FASTQ and check a draft eager sheet built from the file names
nextflow run nextflow/main.nf --fastq_glob "$A/raw/**/*.fastq.gz" --prior "$PRIOR" \
    --prior_dups $A/rawness_audit_pilot/results/duplicate_pairs_v0.tsv \
    --bwa_index $A/leviosam2_experiments/refs/hs37d5/hs37d5.fa --outdir results/rawness_nf

# (b) Check your own eager sheet, then launch eager only if the guard passes
scripts/run_eager_guarded.sh --input my_eager.tsv --prior "$PRIOR" --outdir results/guarded -- \
    -profile conda --fasta hs37d5.fa ...        # arguments after -- go to nf-core/eager

# (c) Without Nextflow
PYTHONPATH=src python3 -m gaia.rawness tag  --prior ... --bwa-index ... --out tags.tsv $A/raw/PRJEB37726/*.fastq.gz
PYTHONPATH=src python3 -m gaia.rawness guard --eager-tsv my_eager.tsv --calls tags.tsv --prior ... --outdir guard/

# (c1) Read whole local files, keep the scans, and look for the same reads in two runs
PYTHONPATH=src python3 -m gaia.rawness tag  --full --scan-dir scans/ --bwa-index hs37d5.fa --out tags.tsv raw/*.fastq.gz
PYTHONPATH=src python3 -m gaia.rawness dups scans/ --out dups.tsv        # then: guard/tag/plan --prior-dups dups.tsv

# (c2) Runs you have not downloaded: archive records first, then only the head of the file over HTTP
PYTHONPATH=src python3 -m gaia.rawness plan --runs runs.txt --out tags.tsv --plan-out plan.tsv --records-out archive.tsv

# (c3) Which individual is each run? Then use the links in the guard (G8) and in curate.py
PYTHONPATH=src python3 -m gaia.rawness link --table my.janno --study PRJEB29074 --out links.tsv
PYTHONPATH=src python3 -m gaia.rawness guard --eager-tsv my_eager.tsv --calls tags.tsv --individuals links.tsv --outdir guard/
python3 scripts/curate.py --input my.janno --rawness-calls tags.tsv --rawness-links links.tsv

# (d) Carry the tags into GAIA's curated metadata (+ FAIR report, change log, review queue)
python3 scripts/curate.py --input $A/metadata/american_adna_cohort_runs.tsv \
    --rawness-calls results/rawness_nf/rawness_tags.tsv --rawness-calls "Claude outputs/american_cohort_rawness_screen.tsv"
```

The exact parameter names for (a) and (b) are listed in `nextflow/README.md`.

## 5. Work packages

The packages are sized so that several people or agents can work at the same time.

| WP | Scope | Depends on | Owner type | Done when |
|---|---|---|---|---|
| WP1 Core library | C1–C7, C9 | none | core | CLI calls match pilot labels on 5 known files ✅ |
| WP2 Nextflow | C10, C11 | WP1 CLI contract | pipeline agent | synthetic mixed sample → STOP, raw only → PASS ✅ |
| WP3 Tests | C12 | WP1 | test agent | `pytest` green, existing 217 tests intact ✅ |
| WP4 GAIA agent | C8 | WP1 | core | `curate.py --rawness-calls` adds columns, Change log and RW diagnostics ✅ |
| WP5 Tag the new downloads | run C6 on 24 FASTQ (PRJEB37726, PRJEB6516) | WP1 | ops | calls written (local file, not in the repository) ✅ |
| WP6 Full mode | C14, C20 | WP2 | pipeline agent | same numbers as the pilot's scans, and complete files through the guard and eager ✅ |
| WP7 FAIR and PROV | C13, C16 | WP4 | GAIA agent | FAIR report gains a "read provenance (content-verified)" check; RO-Crate export |
| WP8 Validation (paper) | §6 below | WP1–WP6 | analysis agents (one per benchmark) | frozen gold set, synthetic benchmark, specificity CI, independent test |
| WP9 Community | nf-core module PR, Minotaur/Poseidon field, AncientMetagenomeDir column, MInAS terms | WP2, WP8 | maintainer | PRs opened |
| WP10 Archive records, planning, linking | C15, C19, C21 | WP1 | core | run-to-individual links checked against 5,018 curated ones ✅ |
| WP11 Labels against reads | C22 | WP1, WP10 | core | wrong labels injected into runs not used for tuning ✅ |
| WP12 One pipeline | C23, C24 | WP4, WP10, WP11 | core | two real packages end to end, 66 benchmark runs replayed ✅ |

Still open: WP7 to WP9 and C18.

## 6. Validation plan (aligned with what reviewers expect)

1. **Calibration (already done, RULES_v1):** 10 synthetic Enoque65 derivatives plus 9 labelled files.
2. **Gold standard:**
   - pilot v0, 240 files;
   - the AADR aligned release audit, 10,016 runs, from BAM headers.

   Add runs that have both a submitted BAM and a raw FASTQ (Bergström 2024 list). Freeze it with a Zenodo DOI.
3. **Synthetic benchmark:**
   - Extend the 10 derivatives to a grid of trim floors (25/30/35), MAPQ (20/25/30), dedup on/off, PMD threshold 1/3, SRA Lite, collapse and shuffle.
   - Run it on 3–5 raw libraries: shotgun and capture, ss and ds, UDG none/half/full.
   - Report per-label F1.
4. **Specificity on truly raw data.** This is the critical check. The pilot had only 26 non-exports from 2 studies. Add:
   - the 24 new raw downloads (Bongers 2020, Raghavan 2014);
   - the Anzick and Kennewick FASTQ submissions (28 runs);
   - modern short-insert libraries.

   Report specificity with a 95% CI, and the rate of abstention (`R?`).
5. **Independent test, split by study:** extend the Minotaur random sample (83 → ~300 runs, seed fixed) with no threshold changes.
6. **Downstream impact:** run nf-core/eager on one individual three ways (raw only; export only; raw + export merged). Show the shift in endogenous %, duplication, damage and contamination. Then show that the guard blocks the merged run. Eager runs on complete files (26 Dec), but this comparison has not been made. The first natural case is Lindo 2016 individual **300**, which already has a raw run and a coordinate-sorted export.
7. **Prevalence:** run Tier 0 plus head mode on every aDNA run in AADR/Poseidon/AncientMetagenomeDir. Report the verdict mix by year and by transformer (submitter vs archive). This is the headline number.

## 7. What has been verified

On 26 Dec 2026 all 750 tests pass: 494 for `gaia.rawness`, and 256 for the rest of GAIA, the joint pipeline and the eager launcher.

### 19 Dec 2026: first integration

- **Five files with known labels**, head scan plus bwa sample, all matching the pilot:
  - Enoque65: R0
  - Posth CP18: R3, export
  - Brazil-12: R1 with SRA Lite qualities, so blocked
  - two Lindo exomes: R2
- **Registry:** 10,924 runs loaded from the 4 earlier reviews.
- **New downloads:** all 24 FASTQ from PRJEB37726 and PRJEB6516 are **R0 (untrimmed raw, instrument order intact)**. 6 calls were reused from the Minotaur head audit and 18 were scanned fresh.
- **No name overlap:** none of the 10 new individuals (6 Bongers, 4 Raghavan) appears under the same name in the earlier export audits. AADR IDs differ, so this did not rule out a shared individual; the Linker (C21) was added later for names, and genotype identity is still open (C17).
- **Real STOP:** Lindo 2016 individual `300`. Raw run SRR5031485 (R2) and export SRR6973855 (R4) are under one `Sample_Name`, so G1 fires, the pipeline stops, and the report is written.
- **Real PASS:** Bongers UC12_12, paired-end ERR4017942. The guarded eager TSV is written.
- **GAIA integration:** `curate.py --rawness-calls` on `american_adna_cohort_runs.tsv` (757 runs) gives 470 export, 265 undetermined and 22 raw, with 3,028 provenance entries in `changes.jsonl`.

### 22 Dec 2026: rules file, Archive Scout, Planner

- **Port check on the original audits:** all 19 calibration files and 83 Minotaur runs give the same level, transformer, modifiers, flags, damage profile and `eager_ready` as rawaudit. Now a permanent test (`tests/test_rawness_audited_runs.py`). Markers recomputed from the 102 stored sample BAMs were also identical (one-off check).
- **Archive rule** (BAM/CRAM submitted and 100% of reads aligned according to SRA → R3 export), against levels already known from the reads:

  | set | exports settled from records alone | R0–R2 wrongly settled as export |
  |---|---|---|
  | pilot (222 runs) | 184 of 197 | 0 of 25 |
  | Minotaur (83 runs; one more is `R1?`) | 42 of 58 | 0 of 24 |
  | calibration (9 real runs) | 3 of 7 | 0 of 2 |

  The threshold was chosen on pilot runs, so the Minotaur row is the fairer test. The rule says R3 even when the reads say R4; both are exports.
- **Records never settle a run as raw:** 4 of 26 pilot runs submitted as FASTQ were exports.
- **24 new downloads through the Planner:** same calls as before, 27.7 MB read.
- **Nextflow, real files:** export settled from the archive without opening it (STOP, G2); same verdict with `--archive_scout false`; Lindo `300` stopped by G1 with `--prior` and, separately, with `--bwa_index` only; UC12_12 passes.

### 22 Dec 2026: Linker

Truth: the run-to-individual links that Poseidon curators made by hand in 29 Minotaur packages (5,018 runs). Script, per-package table and the model test: `experiments/linker_2026-12/`.

| method | right | wrong | left for review |
|---|---|---|---|
| sample alias equals the ID | 3,422 | 9 | 1,587 |
| Linker rules | 4,893 | 1 | 124 |

- With the true individual removed from the table, so that any link is false, the rules still linked 1 of 5,018 runs.
- That one case is also the only wrong link: Kennett 2022 `I3422`, whose alias, library and file all say `I3442`. It may be a typo in the package; not confirmed.
- **Identical names can be wrong.** In PRJEB47891 the aliases are shifted (`I13890` holds `I13891.bam`). The Linker reports 16 such runs as conflicts.
- **The rules were written after seeing the naming styles of these packages**, so 97.5% is optimistic for new data. On AADR American IDs, first run without changes: 97 of 113 IDs linked; 105 after adding leading-zero matching (`B-03`/`B_3`), which was prompted by that table. Those links have no independent truth; the non-exact ones were only read through.
- **Is a model needed?** Not for linking. For the 108 runs no name matches, a local 4B model suggested 81 right and 3 wrong, and abstained on all 33 test runs whose individual was missing from the table. On the 16 conflicts it was always wrong, so it is not asked about them. Nearly all these cases come from two packages.
- **The 385 AADR-matched runs of PRJEB106907 are not usable as a benchmark:** the archive alias is the AADR ID itself.

### 24 Dec 2026: Consistency Auditor

Labels are compared with the reads; a contradiction goes to review and no label is changed. Data, scripts and every number: `experiments/consistency_2026-12/`.

| check | label | evidence |
|---|---|---|
| `udg` | UDG none / half / full | C→T excess at the 2nd base relative to the 1st, with a 3-sigma margin |
| `enrichment` | shotgun / 1240k / capture | share of autosomal reads on 1240k sites (needs `tag --bwa-index --targets SITES.snp`) |
| `layout` | paired / single | merged-read names, number of FASTQ served or listed in the eager sheet |
| `fastq_content` | submitted as FASTQ | level R3/R4 |

    gaia-rawness tag --bwa-index hs37d5.fa --targets 1240k.snp --details details.tsv --out calls.tsv *.fastq.gz
    gaia-rawness check --details details.tsv --calls calls.tsv --records archive_records.tsv --table my.janno --links links.tsv --out consistency.tsv
    python scripts/curate.py ... --rawness-calls calls.tsv --rawness-details details.tsv --rawness-records archive_records.tsv

- **Fair test (61 runs not used to set the thresholds):** 1 UDG conflict with the curator labels, and it looks like a real upload error (Carlhoff ERR5490526 holds the same reads as ERR5490529). Wrong labels injected into the same runs: 24 of 30 detected for untreated libraries and none accepted; for half-UDG 28 of 88 detected and 2 accepted, the rest undecided.
- **Runs with an earlier call are not reopened by `tag`,** so they have no damage or on-target numbers; add `--rescan`, or pass an `audit_summary.tsv` as `--details`.
- **Part of `gaia curate`, but not of the Nextflow check.** There, `check --eager-tsv` can be run on the sheet by hand.

### 24 Dec 2026: one pipeline, and nf-core/eager

Details, cost and limits: [`experiments/joint_2026-12/`](../../experiments/joint_2026-12/README.md).

- **Two real packages end to end.** Campeche: 20 runs, all mapped exports, so no eager sheet. Volga-Oka: 31 runs, all raw (R1). ENA refused 4 of them at first; a second pass settled those.
- **Count-only studies:** none of 67 identifiers of the hidden study occurs in any output file.
- **Benchmark replay:** the 66 stored runs give the same 211,468 cells and the same change logs after the Curator was removed and the ontology mapper replaced.
- **nf-core/eager 2.5.3** completed behind the guard on 17 libraries from an earlier audit and on 3 from a sheet written by `gaia curate`, with only the first 20,000 reads of each. Complete files followed on 26 Dec.

### 26 Dec 2026: whole files, BAM headers, files of known origin

Details and limits: [`experiments/crosscheck_2026-12/`](../../experiments/crosscheck_2026-12/README.md).

- **Shuffled exports could pass as raw.** In 48 files made from 12 unseen libraries, 4 of 12 shuffled exports were called raw from their first reads and 5 of 12 from whole files. A new guard (`nearly_all_reads_align`) makes them `R?`. The other 36 files were right before and after it. The guard still needs a test on new data.
- **Whole-file scans:** 42 raw files (411 GB) read to the end, none damaged. The duplicate finder reproduces all 354 pairs of the pilot with the same numbers, and flags no pair of runs in the 42 files (two runs of one individual share about 9% of their sequences, below the threshold).
- **First reads against whole files:** 30 of 30 public runs get the same level either way. 18 of them had been scanned before; 12 are new.
- **BAM reader:** agrees with `samtools` on 80 of 80 local BAMs. No BAM was read from the archive.
- **Guard on complete files:** Lindo `300` (raw run beside its export) is stopped by G1, and eager does not start. Three raw single-end runs pass, and nf-core/eager 2.5.3 finishes on the complete files (34 of 34 steps).

## 8. Known limits

- ENA refuses some connections. GAIA tries each file up to six times and then leaves the run undecided (`R?`); repeat with `--prior` and `--details`.
- The Consistency Auditor abstains on about half of UDG labels when only the first 20,000 reads are seen. It has one fully UDG-treated run in its fair test. Capture is recognised for 1240k-like panels only.
- The Linker compares names only. It cannot tell that two correct-looking names are swapped in every field, and it finds nothing when the study uses other names (`IRN01` deposited as `IRNS01`: 107 of the 124 runs left for review).
- Links other than `exact` carry `needs_review = True` but are used by the guard and `curate.py`. For the guard they only add a warning (G8).
- **Unclassified files.** Beside raw reads or a known export they stop the sample, even with `--allow_exports` (since 22 Dec 2026; Lindo `300` without `--prior` or `--bwa_index` used to pass with a warning). A sample in which every file is unclassified still passes with a warning; use `--strict` to stop it.
- **Shuffled exports.** When the reads of an export are in random order and too few have a high mapping quality, no rule proves the export. GAIA answers `R?` if at least 95% of the sampled reads align, so a raw library with that much human DNA would also be left undecided.
- Head mode without `--bwa_index` cannot rule out an unsorted export of trimmed reads when the read names are not Illumina names. Such runs are called `R?` on purpose.
- Terminal-trim detection depends on the UDG label. Quality-rescaling detection is not validated.
- G8 (same individual, different `Sample_Name`) uses names and metadata only. Genotype identity is C17.
- The Nextflow processes use `PYTHONPATH=<repo>/src`. For cloud or container executors, install GAIA in the container instead (`pip install .`, which provides the `gaia-rawness` entry point).

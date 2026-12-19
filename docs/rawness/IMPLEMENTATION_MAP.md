# GAIA × rawness auditor: implementation map

Status as of 19 Dec 2026. This map covers:

- integrating the FASTQ rawness auditor (`~/adna_clinical/rawness_audit_pilot` and `rawaudit_nf`, RULES_v1) into GAIA;
- tagging the downloaded FASTQs;
- stopping nf-core/eager before a mapped-read export is merged with newly downloaded raw reads.

Literature and positioning: [LITERATURE_REVIEW.md](LITERATURE_REVIEW.md).

## 1. Why

- An ENA/SRA "FASTQ" is often not raw. In the pilot, 214 of 240 local files were mapped-read exports, and about 87% of a random Minotaur sample were too.
- nf-core/eager merges every library that shares a `Sample_Name`.
- If an old export (R3/R4: unmapped reads removed, often deduplicated or MAPQ-filtered) is merged with a new raw download (R0–R2), the merged sample's statistics are silently wrong: endogenous %, preseq complexity, duplication, damage and contamination.
- GAIA already curates the descriptive metadata. The auditor adds **read-level provenance** (FAIR R1.2) taken from the data itself.

## 2. Architecture

```
            ┌──────────────── prior reviews (adna_clinical) ────────────────┐
            │ pilot v0 (240 files) · rawaudit v1 (Minotaur 83) ·            │
            │ AADR BAM audit (10,016 runs) · American metadata screen (757) │
            └───────────────────────────────┬───────────────────────────────┘
                                            ▼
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
| C3 | RULES_v1 classifier (faithful port, plus one GAIA guard: `R?` when trimmed, unmapped and no instrument order) | `src/gaia/rawness/rules.py` | done |
| C4 | Tag vocabulary (20 terms), `eager_role`, evidence ranks | `src/gaia/rawness/tags.py` | done |
| C5 | Registry of prior reviews (5 formats auto-detected; precedence by evidence rank) | `src/gaia/rawness/registry.py` | done |
| C6 | Tagger: registry, then scan, then map, then classify; disagreements recorded | `src/gaia/rawness/tagger.py` | done |
| C7 | Pre-eager guard G1–G8; exit code 2 = STOP | `src/gaia/rawness/guard.py` | done |
| C8 | GAIA agent `RawnessAuditorAgent` plus `curate.py --rawness-calls` | `src/gaia/rawness/agent.py`, `scripts/curate.py` | done |
| C9 | CLI `python -m gaia.rawness {scan,markers,classify,tag,guard,registry}`; entry point `gaia-rawness` | `src/gaia/rawness/cli.py` | done |
| C10 | Nextflow modules TAG / MERGE / GUARD, subworkflow `PRE_EAGER_RAWNESS`, `main.nf` | `nextflow/` | done (see `nextflow/README.md`) |
| C11 | Guarded launcher: guard, then nf-core/eager only on PASS | `scripts/run_eager_guarded.sh` | done |
| C12 | Tests | `tests/test_rawness_*.py` | done |
| C13 | FAIR score dimension "content-verified read provenance" | `src/gaia/fair.py` | **todo** |
| C14 | Full-mode scan for local files (dedup signature, FracMinHash duplicates) via `fqscan.c` | reuse `rawaudit/bin/fqscan.c` | **todo** |
| C15 | Tier-0 archive metadata (ENA filereport plus SRA original file) per run in the TAG module | reuse `rawaudit/bin/tier0_metadata.py` | **todo** |
| C16 | RO-Crate / PROV-O export of the calls (`wasDerivedFrom` submitted object, `wasAttributedTo` submitter vs archive) | `src/gaia/rawness/prov.py` | **todo** |
| C18 | Batch mapping: load the bwa index once per batch. Today each file reloads hs37d5, about 2–3 min per file | `tagger.py` / TAG module | **todo** |
| C17 | Genotype-level identity for "same individual, different library" (READ/KIN/NGSCheckMate) | guard G8 upgrade | **todo** |

### Tag → eager role

| role | tags that trigger it | effect in the guard |
|---|---|---|
| `raw` | RAW_UNTRIMMED (R0), RAW_TRIMMED (R1), RAW_TRIMMED_LENGTH_FLOOR (R2) | allowed |
| `export` | MAPPED_EXPORT (R3), MAPPED_EXPORT_FILTERED (R4), DEDUPLICATED, any BAM input | G1 STOP if mixed with `raw`; G2 STOP if alone (warning with `--allow_exports`) |
| `blocked` | SRA_LITE_QUALITIES, PMD_SELECTED, DUPLICATE_UPLOAD | G3 STOP |
| `undetermined` | UNDETERMINED (R?, NA, metadata-only) | G5 warning (STOP with `--strict`) |
| `unaudited` | no call | G4 warning (STOP with `--strict`) |

### Evidence precedence (the registry keeps the strongest call)

| rank | source |
|---|---|
| 4 | rawaudit full, pilot v0 full pass plus mapping, AADR BAM-header audit |
| 3 | rawaudit head plus mapped sample, GAIA head plus mapped sample |
| 2 | GAIA head scan without mapping |
| 1 | metadata screen (ENA/SRA file metadata only) |

## 4. How to run

```bash
cd ~/Downloads/GAIA---TCC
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

# (d) Carry the tags into GAIA's curated metadata (+ FAIR report, change log, review queue)
python3 scripts/curate.py --input $A/metadata/american_adna_cohort_runs.tsv \
    --rawness-calls results/rawness_nf/rawness_tags.tsv --rawness-calls "Claude outputs/american_cohort_rawness_screen.tsv"
```

The exact parameter names for (a) and (b) are listed in `nextflow/README.md`.

## 5. Work packages for a parallel ("swarm") build

The packages are sized so independent agents (or people) can work at the same time. Arrows show dependencies.

| WP | Scope | Depends on | Owner type | Done when |
|---|---|---|---|---|
| WP1 Core library | C1–C7, C9 | none | core | CLI calls match pilot labels on 5 known files ✅ |
| WP2 Nextflow | C10, C11 | WP1 CLI contract | pipeline agent | synthetic mixed sample → STOP, raw only → PASS ✅ |
| WP3 Tests | C12 | WP1 | test agent | `pytest` green, existing 217 tests intact ✅ |
| WP4 GAIA agent | C8 | WP1 | core | `curate.py --rawness-calls` adds columns, Change log and RW diagnostics ✅ |
| WP5 Tag the new downloads | run C6 on 24 FASTQ (PRJEB37726, PRJEB6516) | WP1 | ops | `results/rawness/new_downloads_rawness_tags.tsv` ✅ |
| WP6 Tier-0 and full mode | C14, C15 inside the TAG module (reuse rawaudit `fqscan.c` + `tier0_metadata.py`) | WP2 | pipeline agent | dedup signature and FracMinHash duplicates available in local mode |
| WP7 FAIR and PROV | C13, C16 | WP4 | GAIA agent | FAIR report gains a "read provenance (content-verified)" check; RO-Crate export |
| WP8 Validation (paper) | §6 below | WP1–WP6 | analysis agents (one per benchmark) | frozen gold set, synthetic benchmark, specificity CI, independent test |
| WP9 Community | nf-core module PR, Minotaur/Poseidon field, AncientMetagenomeDir column, MInAS terms | WP2, WP8 | maintainer | PRs opened |

How each package was run in this session: WP1, WP4 and WP5 were done in the main thread; WP2, WP3 and the literature review were done by three parallel agents. WP6 to WP9 are proposed next.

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
6. **Downstream impact:** run nf-core/eager on one individual three ways (raw only; export only; raw + export merged). Show the shift in endogenous %, duplication, damage and contamination. Then show that the guard blocks the merged run. The first natural case is Lindo 2016 individual **300**, which already has a raw run and a coordinate-sorted export.
7. **Prevalence:** run Tier 0 plus head mode on every aDNA run in AADR/Poseidon/AncientMetagenomeDir. Report the verdict mix by year and by transformer (submitter vs archive). This is the headline number.

## 7. Verified in this session (19 Dec 2026)

- **Tests:** `pytest` passes: 381 tests, 164 of them new for `gaia.rawness`, plus the 217 GAIA tests that already existed.
- **Five files with known labels**, head scan plus bwa sample, all matching the pilot:
  - Enoque65: R0
  - Posth CP18: R3, export
  - Brazil-12: R1 with SRA Lite qualities, so blocked
  - two Lindo exomes: R2
- **Registry:** 10,924 runs loaded from the 4 earlier reviews.
- **New downloads:** all 24 FASTQ from PRJEB37726 and PRJEB6516 are **R0 (untrimmed raw, instrument order intact)**. Calls are in `results/rawness/new_downloads_rawness_tags.tsv`. 6 were reused from the Minotaur head audit and 18 were scanned fresh.
- **No name overlap:** none of the 12 new individuals appears under the same name in the earlier export audits. AADR IDs differ, so a crosswalk is still needed (see C17).
- **Real STOP:** Lindo 2016 individual `300`. Raw run SRR5031485 (R2) and export SRR6973855 (R4) are under one `Sample_Name`, so G1 fires, the pipeline stops, and the report is written.
- **Real PASS:** Bongers UC12_12, paired-end ERR4017942. The guarded eager TSV is written.
- **GAIA integration:** `curate.py --rawness-calls` on `american_adna_cohort_runs.tsv` (757 runs) gives 470 export, 265 undetermined and 22 raw, with 3,028 provenance entries in `changes.jsonl`.

## 8. Known limits

- Head mode without `--bwa_index` cannot rule out an unsorted export of trimmed reads when the read names are not Illumina names. Such runs are called `R?` on purpose.
- Terminal-trim detection depends on the UDG label. Quality-rescaling detection is not validated.
- G8 (same individual, different `Sample_Name`) uses names and metadata only. Genotype identity is C17.
- The Nextflow processes use `PYTHONPATH=<repo>/src`. For cloud or container executors, install GAIA in the container instead (`pip install .`, which provides the `gaia-rawness` entry point).

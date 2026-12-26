# GAIA rawness guard for nf-core/eager (Nextflow DSL2)

To curate metadata and reads together and get an eager sheet from public run accessions, use `gaia curate` (see the [main README](../README.md)). Its sheet can be passed to the launcher below. This pipeline checks a sheet or FASTQ files you already have.

Pre-eager check that stops nf-core/eager 2.x from merging **mapped/processed exports** (R3/R4
FASTQ dumped from a BAM, deduplicated or MAPQ-filtered reads, BAM inputs) with **raw reads**
(R0-R2) under one `Sample_Name`. Mixing them silently invalidates endogenous %, complexity
(preseq), duplication, damage and contamination estimates.

Each input file is tagged by the stdlib-only `gaia.rawness` package (`../src/gaia/rawness`), the
calls are merged, and the eager TSV is checked by `gaia.rawness guard`. A STOP verdict fails the
run (non-zero exit), so nf-core/eager never starts.

```
 --input eager.tsv ───────────────┐                 (or)  --fastq_glob 'raw/**/*.fastq.gz'
   (rows -> [meta, R1/R2 | BAM])  │                          │ <ind>__<RUN>[_1|_2].fastq.gz
                                  │                          ├──> eager_input.draft.tsv
                                  ▼                          ▼
 --prior calls.tsv,...  ──>  GAIA_RAWNESS_PLAN (all runs at once: ENA/SRA records settle exports)
                                  │
                                  ▼
                             GAIA_RAWNESS_TAG  (one task per row/run; head of file, or all of it with --full_scan;
 --bwa_index (string)  ──>        │             prior/archive calls with evidence_rank >= 3 reused)
                                  ▼
                          GAIA_RAWNESS_MERGE  ──> rawness_tags.tsv, rawness_report.md
                                  │
                                  ▼
 eager TSV (input or draft) ─> GAIA_RAWNESS_GUARD ─┬─ PASS (exit 0) ─> eager_input.guarded.tsv
                                                   │                    (input TSV, unchanged)
                                                   └─ STOP (exit 2) ─> task fails, run terminates,
                                                                       rawness_guard.md on stderr
                                  ▼
          scripts/run_eager_guarded.sh: nextflow run nf-core/eager --input eager_input.guarded.tsv
```

## Usage

```bash
# Guard an existing nf-core/eager TSV
nextflow run nextflow/main.nf -profile standard \
    --input eager_input.tsv --prior prior_calls.tsv --outdir guard_results

# Start from FASTQ files named <individual>__<RUN>[_1|_2].fastq.gz (draft eager TSV is generated)
nextflow run nextflow/main.nf -profile conda \
    --fastq_glob 'raw/**/*.fastq.gz' --bwa_index /ref/hs37d5.fa --outdir guard_results

# Guard, then run nf-core/eager only on PASS (arguments after `--` go to eager)
scripts/run_eager_guarded.sh --input eager_input.tsv --outdir guard_results -profile standard \
    -- -profile docker --fasta /ref/hs37d5.fa --outdir eager_results
```

`run_eager_guarded.sh` exits 2 (and prints the report path) on STOP. Environment:
`EAGER_REVISION` (default `2.5.3`), `NEXTFLOW_CMD` (nextflow executable; `NXF_BIN` is reserved by
Nextflow), `EAGER_DRY_RUN=1` (run the guard, only print the eager command).

nf-core/eager 2.x is written in DSL1 and does not run on current Nextflow versions, so the launcher
starts it with `EAGER_NXF_VER` (default `22.10.6`; Nextflow fetches it on first use). That version
needs Java 11 to 18: if the system Java is newer, set `EAGER_JAVA_HOME`, for example
`/usr/lib/jvm/java-17-openjdk-amd64`.

The `--input` value is treated as an eager TSV when its header has a `Sample_Name` column;
otherwise it is a FASTQ glob or a directory (searched recursively). In FASTQ mode the draft TSV
uses `Sample_Name` = individual (text before `__`), `Library_ID` = run accession, `Lane` = 1,
and pairs `_1`/`_2` mates. Check `UDG_Treatment`, `Colour_Chemistry` and `Organism` before
running eager.

## Guard rules

| rule | when | result |
|---|---|---|
| G1 `MIXED_RAW_AND_EXPORT` | a sample has both raw reads and an export | STOP |
| G2 `EXPORT_ONLY` | a sample has only exports | STOP (warning with `--allow_exports`) |
| G3 `BLOCKED_INPUT` | SRA Lite qualities, PMD-selected reads or a duplicate upload | STOP |
| G4 `UNAUDITED_INPUT` | a file has no call | warning; STOP beside raw reads or an export, or with `--strict` |
| G5 `UNDETERMINED_INPUT` | a file could not be classified (`R?`, `R1?`, NA) | as G4 |
| G6 `DUPLICATE_RUN` | the same run or file is in two rows | STOP |
| G7 `MIXED_RAW_LEVELS` | untrimmed (R0) and trimmed (R1/R2) reads in one sample | warning |
| G8 `SPLIT_INDIVIDUAL` | one individual under several `Sample_Name`s, one of them an export | warning |

## Outputs (`--outdir`)

| file | content |
|---|---|
| `rawness_tags.tsv` | one rawness call per file (gaia registry format; reusable as `--prior`) |
| `rawness_report.md` | counts by level, eager role, tag and evidence source; non-raw files |
| `rawness_guard/rawness_guard.{md,json}` | verdict, errors (G1-G8 rules) and warnings |
| `rawness_guard/rawness_guard_{inputs,issues}.tsv` | per-row role and per-issue tables |
| `eager_input.guarded.tsv` | **only on PASS**: the input TSV unchanged, ready for eager |
| `eager_input.raw_only.tsv` | rows whose role is `raw` (help for fixing a STOP; not used automatically) |
| `eager_input.draft.tsv` | FASTQ mode: the generated eager TSV |
| `pipeline_info/rawness_plan.tsv` | per run: settled by the archive or not, reason, bytes read |
| `pipeline_info/archive_records.tsv` | ENA/SRA record of each run |
| `pipeline_info/gaia_rawness_versions.yml` | tool versions |

On STOP the guard task fails, so `publishDir` does not run; the module copies its reports to
`<outdir>/rawness_guard/` itself (local `--outdir` only) and removes any stale
`eager_input.guarded.tsv` from an earlier PASS.

## Parameters

| parameter | default | description |
|---|---|---|
| `--input` | – | nf-core/eager 2.x TSV, FASTQ glob, or FASTQ directory |
| `--fastq_glob` | – | FASTQ glob (overrides `--input`), e.g. `'raw/**/*.fastq.gz'` |
| `--prior` | – | comma-separated prior-call tables (gaia, rawaudit, pilot_v0, AADR BAM audit, metadata screen) |
| `--prior_dups` | – | table from `gaia-rawness dups`, or `duplicate_pairs_v0.tsv`; marks `DUPLICATE_UPLOAD` (blocked) |
| `--archive_scout` | true | look runs up in ENA/SRA first (sends run accessions only); `false` = no network use |
| `--archive_cache` | `$GAIA_CACHE_DIR` or `~/.cache/gaia` | cache of archive records |
| `--archive_offline` | false | use only cached records |
| `--bwa_index` | – | bwa index **prefix**, passed as a string (never staged); enables mapped-sample markers (sorting, mapped-only) |
| `--max_reads` | 20000 | reads scanned from the head of each file |
| `--full_scan` | false | read whole files instead (gzip and scan use about 2 CPUs per file; needs a C compiler, and `pigz` if present). A truncated or broken file fails the task |
| `--scan_dir` | – | folder that keeps the full scans, so that they are not repeated |
| `--udg` | `unknown` | `none`/`half`/`full`/`unknown` for damage interpretation (draft TSV writes `none` when unknown) |
| `--rescan` | false | read files even when a prior call with evidence_rank >= 3 exists |
| `--allow_exports` | false | export-only samples (G2) become warnings |
| `--strict` | false | unaudited (G4) / undetermined (G5) inputs are errors in every sample; by default only in samples that also have raw reads or a known export |
| `--colour_chemistry`, `--organism`, `--strandedness` | 4, `hs`, `double` | draft TSV columns (FASTQ mode) |
| `--outdir` | `gaia_rawness_results` | output directory |
| `--publish_dir_mode` | `copy` | `publishDir` mode |
| `--gaia_src` | `${projectDir}/../src` | directory added to `PYTHONPATH` in every task |
| `--python` | `python3` | Python (>= 3.10) used by the tasks |

Profiles: `standard` (local executor, tools from `PATH`), `conda` (`environment.yml`:
python>=3.10, bwa, samtools, pigz, C compiler), `test` (`--max_reads 2000`). All processes have `stub:` blocks
(`-stub` gives a fake PASS without reading files).

Notes

- Reads are symlinked into task directories (never `stageInMode 'copy'`). By default only the head of
  each file is read, so 20+ GB FASTQs cost seconds. BAM inputs need `samtools`.
- **Whole files.** `--full_scan` also finds truncated files and signs of deduplication, and samples reads from the start,
  middle and end of the file for mapping. To look for the same reads in two runs, keep the scans with `--scan_dir`, run
  `gaia-rawness dups` on that folder, and pass its table as `--prior_dups`.
- Without `--bwa_index`, trimmed reads without adapters or instrument tile order are called `R?`
  (undetermined, G5). Mapped exports in arbitrary order are only detectable with `--bwa_index` or from prior calls.
- **A file that cannot be classified stops any sample that also has raw reads or a known export** (G4/G5, even with
  `--allow_exports`), since the merge may mix the two (seen with Lindo 2016
  individual 300). To resolve it, give `--bwa_index` or `--prior`, or move the file to its own `Sample_Name`.
- An ENA/SRA outage does not fail the run; affected files are simply read.
- A BAM column in the eager TSV is always treated as an export (eager skips mapping for it), so a
  BAM and raw FASTQ under one `Sample_Name` STOP with G1 even with `--allow_exports`.
- `GAIA_RAWNESS_GUARD` has `errorStrategy 'terminate'` and `maxRetries 0` both in the module and
  in `nextflow.config` (`withName`), so global retry settings do not re-run a STOP.
- The labels in the sheet (UDG, layout) are not compared with the reads here; run
  `gaia-rawness check --eager-tsv` for that.
- The PASS/STOP banner is printed from the entry workflow's `onComplete:` section (the strict
  syntax form of `workflow.onComplete`).

## Tested with

Nextflow 26.04.7 for the guard, and nf-core/eager 2.5.3 with the `docker` profile in Nextflow 22.10.6. Eager was run on
three complete single-end files ([details](../experiments/crosscheck_2026-12/README.md#4-complete-files)) and on the first
20,000 reads of 20 other libraries ([details](../experiments/joint_2026-12/README.md)). The `conda` profile has not been tested.

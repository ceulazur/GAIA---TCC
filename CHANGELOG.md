# Changelog

## 0.2.0 (unreleased)

Version of the thesis: tags `v0.1.0-tcc` and `v0.1.1-tcc`.

### Added

- **`gaia curate`**: metadata and reads in one run, from a table of individuals and a list of public runs to one joint table, one change log, one review list and an nf-core/eager sheet.
- **Rawness auditor** (`gaia.rawness`, command `gaia-rawness`): says whether FASTQ files hold raw reads or exports of mapped reads, with Archive Scout, Planner, Linker and Consistency Auditor.
- **Whole-file scan** (`--full`, `--full-scan`, Nextflow `--full_scan`): finds truncated files, removed duplicates and the same reads under two runs (`gaia-rawness dups`).
- **BAM reading** (`gaia-rawness header`, and automatically for runs without FASTQ): decides from the header, the index and the end of the file.
- **Nextflow check** before nf-core/eager, and `scripts/run_eager_guarded.sh`.
- **`llamacpp`** as a language-model backend.
- Benchmarks and their data in `experiments/`.

### Fixed

- Exports of mapped reads in random order could be called raw. Trimmed reads that nearly all align are now left undecided (`R?`).

### Changed

- The revised ontology mapper is the default. The original one is condition `B2O`.
- Command-line help, terminal messages and agent class names are in English: `NormalizerAgent`, `OntologyAgent`, `OriginalOntologyAgent`. The old class names still work.
- In the change log, the agents are now called `normalizer` and `ontology_mapper` (before: `normalizador`, `ontologico`).

### Removed

- The Curator agent and condition `A1`. Its checks are now rules (`gaia.rules.row_holds`).

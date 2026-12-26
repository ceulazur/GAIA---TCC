# GAIA: Intelligent Curation of Ancient DNA Metadata

> A hybrid multi-agent system that curates and standardises ancient DNA metadata, guided by the FAIR principles.

[Read audit](docs/rawness/IMPLEMENTATION_MAP.md) · [nf-core/eager check](nextflow/README.md) · [Experiments](#experimental-evaluation) · [Changelog](CHANGELOG.md) · [Citation](CITATION.cff)

Thesis documents, in Portuguese: [architecture](docs/arquitetura.md) · [methodology](docs/metodologia.md) · [reproduction guide](docs/reprodutibilidade.md) · [data](data/README.md)

## About

GAIA helps researchers curate ancient DNA (aDNA) metadata. It combines deterministic rules, large language models (LLMs) and domain ontologies.

Metadata in palaeogenomics are heterogeneous, inconsistent and rarely standardised, which makes data hard to integrate, interpret and reuse. GAIA aims to improve their quality and interoperability, with the FAIR principles (*Findable, Accessible, Interoperable and Reusable*) as reference.

GAIA also checks the sequencing reads behind the metadata. Many public "FASTQ" files are not raw reads but exports of already mapped reads, and mixing the two gives wrong statistics. GAIA identifies them before [nf-core/eager](https://nf-co.re/eager) runs.

## Goal

Develop and evaluate a hybrid multi-agent system for the automated curation and ontology-based standardisation of descriptive aDNA metadata, considering data quality, traceability of every change and the FAIR principles.

## Features

- Recognises metadata schemas and maps their fields.
- Diagnoses structural and semantic inconsistencies, missing values and conflicts between fields.
- Normalises values with deterministic rules, with optional LLM support.
- Maps tissue names to the Uberon anatomy ontology.
- Links public sequencing runs to the individuals of a table.
- Classifies FASTQ files as raw reads or processed exports, and stops nf-core/eager when they would be mixed.
- Compares labels (UDG treatment, capture, layout) with what the reads show.
- Logs every change and sends uncertain cases to human review.
- Reports data quality and FAIR indicators.

## Architecture

| Component | Responsibility |
| --- | --- |
| Schema recognition | Finds the fields of a table and their equivalents in other metadata schemas. |
| Rules | Hold incoherent values for review (possibly swapped coordinates, dates out of order). |
| Normaliser agent | Standardises values with deterministic rules and, optionally, an LLM. |
| Ontology agent | Links descriptive terms to ontology concepts. |
| Archive Scout and Planner | Fetch ENA/SRA records and read only as much of each run as is needed to classify it. |
| Linker | Ties each public run to an individual of the table, or abstains. |
| Rawness Auditor | Says whether FASTQ files hold raw reads or exports of mapped reads (levels R0–R4, or `R?` when undecided). |
| Consistency Auditor | Compares the labels with the reads. It never changes a label. |
| Evaluation module | Measures the quality of the results and compares experimental conditions. |

Deterministic steps come first. A language model is used only where a value needs interpretation, is always optional, and never decides what the reads show.

The earlier Curator agent only ran deterministic checks. They are now rules (`gaia.rules.row_holds`).

## Curation principles

- Preserve the source data.
- Keep every change traceable.
- Do not infer missing scientific information without evidence.
- Treat ambiguity and uncertainty explicitly: abstain rather than guess.
- Respect the particularities of archaeological and palaeogenomic metadata.
- Keep experiments reproducible.

## Repository layout

| Path | Contents |
| --- | --- |
| `src/gaia/` | Agents and modules; the read auditor is in `src/gaia/rawness/`. |
| `app.py` | Web interface (Streamlit). |
| `config/` | Target fields and vocabularies. |
| `schemas/` | Reference schemas: AADR, Poseidon, ENA, SRA and BioSample. |
| `scripts/` | Command-line scripts for curation, diagnosis and experiments. |
| `nextflow/` | Check that runs before nf-core/eager. |
| `experiments/` | Benchmarks and their results. |
| `docs/` | Technical documentation; the documents and diagrams of the thesis are in Portuguese. |
| `tests/` | Automated tests and reference data. |
| `data/` | Demo data; `raw/` and `processed/` are for your own files. |
| `results/`, `cache/` | Created locally: outputs and cached LLM answers. |

Raw datasets, generated results, virtual environments and credentials are not versioned.

## Technologies

| Technology | Use |
| --- | --- |
| Python 3.10 or later | Implementation. |
| pandas, PyYAML | Metadata handling and configuration. |
| Streamlit | Web interface. |
| Gemini | Hosted LLM (optional). |
| Ollama, llama.cpp | Local LLMs (optional). |
| Uberon | Anatomical concepts. |
| bwa | Maps a sample of the reads (optional). |
| Nextflow, nf-core/eager | Read check before eager, and aDNA processing (optional). |
| Matplotlib, Seaborn | Plots. |
| pytest | Automated tests. |

## Installation

**1. Clone the repository**

```bash
git clone https://github.com/ceulazur/GAIA---TCC.git
cd GAIA---TCC
```

**2. Create and activate a virtual environment**

```bash
python -m venv .venv
source .venv/bin/activate          # Linux or macOS
```

On Windows (PowerShell), activate it with `.\.venv\Scripts\Activate.ps1`.

**3. Install**

```bash
python -m pip install -r requirements.txt
python -m pip install -e .
```

This also installs the `gaia` and `gaia-rawness` commands.

**4. Configure a language model (optional)**

Copy `.env.example` to `.env` and fill in the provider you want. Everything deterministic works without a model or an API key. With `gemini`, metadata values are sent to an external service; `ollama` and `llamacpp` run on the server you configure, by default your own computer.

## Usage

The commands and their help are in English. The web interface and the text of the metadata reports are in Portuguese.

### Web interface

```bash
streamlit run app.py
```

It covers loading a table, mapping its fields, diagnosis, curation, human review, FAIR indicators and export.

### Full pipeline: metadata and reads

```bash
gaia curate --table package.janno --runs package.ssf --out results/package \
    --obo uberon-basic.obo --bwa-index hs37d5.fa --targets 1240k.snp
```

One command fetches the archive records, links runs to individuals, curates the metadata, audits the reads (by default only the start of each FASTQ) and checks the labels. Only `--table`, `--runs` (or `--study`) and `--out` are required. Whatever is missing leads to an abstention, not a guess.

| Output | Contents |
| --- | --- |
| `joint.tsv` | One row per individual and run (key: individual ID + `run_accession`). |
| `change_log.tsv` | One log for metadata and reads: component, field, old value, new value, evidence, abstention. |
| `review.tsv` | What needs a human decision, including every value chosen by a model. |
| `eager_input.tsv` | nf-core/eager sheet with suitable runs only; the others, with the reason, are in `eager_excluded.tsv`. |
| `report.md`, `summary.json` | Summary and cost (time, bytes, tokens). |
| `runs/`, `metadata/` | Details of each step. |

Main options (`gaia curate --help` lists all):

- `--aggregate-only PRJEB...`: the study appears only as counts per level (`aggregate_counts.tsv`), with no row per individual. If one of its runs cannot be linked to an individual, the report asks for a manual check.
- `--llm llamacpp|ollama|gemini`: optional model for normalisation and ontology mapping.
- `--ontology-mapper original`: the ontology mapper of the original thesis, for comparison.
- `--prior` and `--details`: resume a run in which the archive refused some files, using `runs/rawness_calls.tsv` and `runs/details.tsv` from the previous output. Runs already settled are not read again.
- `--max-tier 0`: use archive records only and read no FASTQ.
- `--full-scan undecided|always`: read local FASTQ files to the end, either those that their first reads leave open or all of them. It also finds truncated files and the same reads under two runs. `--scan-dir` keeps the results for the next run.

[`experiments/joint_2026-12/`](experiments/joint_2026-12/README.md) shows two real packages. To run nf-core/eager behind the check, see [`nextflow/README.md`](nextflow/README.md).

### Metadata only

```bash
python scripts/curate.py --input data.tsv --out results/data
```

It writes the curated table, change log, diagnostics, FAIR report and review suggestions. Read audits made earlier can be added with `--rawness-calls`.

### Reads only

```bash
gaia-rawness tag --bwa-index hs37d5.fa --out rawness_tags.tsv raw/*.fastq.gz
gaia-rawness guard --eager-tsv eager_input.tsv --calls rawness_tags.tsv --outdir guard/
```

Add `--full` to `tag` to read whole files. `gaia-rawness header` classifies a BAM from its header, index and last records, and `gaia-rawness dups` compares whole-file scans to find shared reads.

`guard` exits with code 2 when the sheet must not be run. The full list of commands is in the [implementation map](docs/rawness/IMPLEMENTATION_MAP.md).

### Try it without a model or external data

```bash
python scripts/make_demo_data.py
python scripts/make_lama.py --gold data/demo/gold.tsv --out-dir data/demo --seed 42
python scripts/run_experiment.py --condition B0 --input data/demo/lama_medio.tsv --gold data/demo/gold.tsv \
    --errors data/demo/lama_medio_erros.tsv --obo data/demo/demo.obo --split test --license=
```

The demo records and ontology identifiers are fictitious; do not use the results as evidence.

### Schema recognition and diagnosis

```bash
python scripts/inspect_schema.py --input data.tsv                 # add --llm gemini or --llm ollama for LLM support
python scripts/diagnose.py --input data.tsv
```

### Tests

```bash
python -m pytest -q
```

## Experimental evaluation

GAIA is evaluated on real metadata and on controlled experiments with errors introduced on purpose. Quality is measured by completeness, validity, precision of the corrections, coverage, preservation of information and traceability, along with operational FAIR indicators.

| Condition (`scripts/run_experiment.py`) | What it tests |
| --- | --- |
| `B0` | Deterministic rules only |
| `B1` | A single LLM does everything |
| `B2` | Hybrid GAIA |
| `B2O` | `B2` with the original ontology mapper |
| `A2` | `B2` without the LLM in the normaliser |
| `A3` | `B2` without the LLM in the ontology agent |

Condition `A1` (no Curator) was dropped together with the Curator agent.

| Experiment | Question |
| --- | --- |
| [`reeval_2026-12`](experiments/reeval_2026-12/README.md) | How do the conditions compare on synthetic and real errors? |
| [`linker_2026-12`](experiments/linker_2026-12/README.md) | Are runs linked to the right individual? |
| [`consistency_2026-12`](experiments/consistency_2026-12/README.md) | Are wrong labels noticed? |
| [`joint_2026-12`](experiments/joint_2026-12/README.md) | Does the whole pipeline work, up to nf-core/eager? |
| [`crosscheck_2026-12`](experiments/crosscheck_2026-12/README.md) | Do the results hold with another model, external baselines, files of known origin and complete files? |

### Thesis version

The thesis evaluated tag `v0.1.1-tcc` (commit `6952991`), with 50 reference records (34 for testing) and Gemini. The [architecture](docs/arquitetura.md), [methodology](docs/metodologia.md) and [reproduction guide](docs/reprodutibilidade.md) describe that version, which still had the Curator agent and condition `A1`. To follow them, check it out first:

```bash
git checkout v0.1.1-tcc
```

[`requirements-lock.txt`](requirements-lock.txt) lists the exact package versions used, on Windows with Python 3.12. The real reference tables are not in this repository; [`data/README.md`](data/README.md) says where each source comes from.

### Data sources

- [Allen Ancient DNA Resource (AADR)](https://doi.org/10.7910/DVN/FFIDCW)
- [Poseidon Framework](https://www.poseidon-adna.org/)
- [European Nucleotide Archive (ENA)](https://www.ebi.ac.uk/ena/browser/home) and [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra): run records and reads
- Synthetic datasets for controlled experiments

### Semantic resources

- [Uberon, the Uber-anatomy ontology](https://obophenotype.github.io/uberon/)
- Domain vocabularies configured in GAIA

## Scope and limitations

- GAIA curates metadata. It reads the sequences only to identify how they were processed. It does not do genomic processing (full alignment, genotyping), radiocarbon calibration or laboratory validation.
- It does not replace experts. Ambiguous mappings and inconsistencies that depend on scientific context need human review.
- The FAIR indicators are for assessment and do not certify FAIR compliance.
- The thesis evaluation is preliminary. Its reference table was not fully validated by independent experts, and the test records were inspected while the system was being refined.
- A valid Uberon identifier does not guarantee that the term means the same as the original text.
- The web interface is a prototype and has not been tested with users.
- nf-core/eager has been run behind GAIA on complete files for only three single-end runs of one study. The other 20 libraries were cut to their first 20,000 reads.

## Citation and licence

To cite GAIA, use [`CITATION.cff`](CITATION.cff) (GitHub shows it under "Cite this repository"). Changes between versions are in [`CHANGELOG.md`](CHANGELOG.md).

**No licence is in force yet.** MIT is proposed in [`LICENSE.proposed`](LICENSE.proposed) and needs the agreement of every copyright holder. Until then, ask the authors before reusing the code.

## Academic context

Developed as an undergraduate thesis (*Trabalho de Conclusão de Curso*) in Software Engineering at the Federal University of Ceará (UFC), Quixadá campus, Brazil.

**Title:** GAIA: A Multi-Agent System Using FAIR Principles for the Curation of Ancient DNA Metadata (original title: *GAIA: Um Sistema Multiagente Utilizando Princípios FAIR para a Curadoria de Metadados de DNA Antigo*).

**Author:** Jhordanna Gonçalves de Oliveira.

**Advisor:** Paulo Armando.

**Co-advisor:** Allysson Allan.

---

Federal University of Ceará · Software Engineering · 2026

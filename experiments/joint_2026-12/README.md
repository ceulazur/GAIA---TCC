# One pipeline, end to end (December 2026)

`gaia curate` on two real packages, then the real nf-core/eager. Run on 24 Dec 2026 with Qwen3.5-4B (Q8_0) on llama.cpp, hs37d5, and the 1240k sites. Run lists (`.ssf`) and the Campeche table come from the Poseidon minotaur-recipes repository (GPL-3, not copied here); the Volga-Oka table is the 31 AADR v66 rows citing Peltola et al. 2023.

## Results

| | Campeche (2022 Tiesler) | Volga-Oka (2023 Peltola) |
|---|---|---|
| Individuals / runs | 10 / 20 | 31 / 31 |
| Runs tied to an individual | 20 | 31 (the list writes `BOL004`, the table `BOL004.AG`: all sent to review) |
| Level | 20 R3: mapped exports | 31 R1: raw, adapters already trimmed |
| Labels against reads | 32 consistent, 68 undecided, 0 conflicts | 185 consistent, 32 undecided, 0 conflicts |
| For human review | 10 | 46 |
| eager sheet | none (nothing is raw) | 31 runs |
| Read from the archive | 0.19 MB (records only) | 0.38 MB of records, 248 MB of reads |
| Language model | 2 calls, 586 tokens | 2 calls, 691 tokens |
| Time | 28 s | 668 s, then 252 s for a second pass |

- **Second pass.** ENA refused about one connection in three that day. After six tries each, 4 of the 31 Volga-Oka runs were still unread; they went to review as undecided. Repeating the command with `--prior` and `--details` read only those 4.
- **Campeche.** The submitted BAMs hold only aligned reads according to SRA, so no FASTQ was opened. No conflict is reported because most labels cannot be tested without reads.
- **Ontology.** `bone_petrous` stayed unmapped: the model returned a mistyped identifier and the check against the candidate list refused it. `petrous (cochlea)` became *cochlea* in 15 rows, which is debatable; like every value from the model, it is in `review.tsv`.
- **Reports in this folder.** In `volgaoka_first_pass_report.md` the review count (35) does not include the 15 values chosen by the model: sending those to review was added before the second pass (46 = 31 links + 15 values). Campeche gives the same counts with the final code.
- **Count-only mode.** With both packages in one table and `--aggregate-only PRJEB50901`, none of 67 Campeche identifiers occurs in any output file.

## nf-core/eager 2.5.3

Launched with `scripts/run_eager_guarded.sh`: the guard ran first, then eager with Docker.

| Sheet | Libraries | Outcome |
|---|---|---|
| Earlier audit, R0 and R1 rows of `minotaur83_eager_input.tsv` | 17 of 18 | guard PASS, eager completed in 9 min (`eager17_results.tsv`) |
| Written by `gaia curate` (Volga-Oka) | 3 of 31 | guard PASS, eager completed in 5 min |

**These are not full runs** (three complete files were run later: [`crosscheck_2026-12`](../crosscheck_2026-12/README.md#4-complete-files)). Each library was cut to its first 20,000 reads, because the complete files are hundreds of GB. This shows that the sheets are accepted and every default step finishes; the endogenous, duplication and damage figures are rough and must not be reported as results. `preseq` was skipped, since it cannot fit so few reads.

The 18th library, SRR12854174 (NE5), could not be read: its ENA path is now a folder instead of a file.

## Problems found and fixed on the way

- The guarded launcher started eager with the current Nextflow, which cannot run eager 2.x (DSL1). It now uses 22.10.6 for eager only.
- ENA can answer with an HTML page or drop the connection midway. GAIA took both for the start of a FASTQ. Such replies are now refused and tried again.

## Files

`run.sh` (one package, all steps), `fetch_heads.py` (read heads for eager), `*_report.md` (GAIA's own reports), `eager17_results.tsv`.

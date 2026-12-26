# Cross-checks, December 2026

Earlier experiments left four questions open. This folder answers them with data already on the authors' computer, one second language model and one external baseline.

| Question | Answer |
|---|---|
| [Does the read audit work on unseen libraries of known origin?](#1-files-of-known-origin) | Yes, after a guard was added: shuffled exports could pass as raw reads. |
| [Do the metadata results depend on the language model?](#2-a-second-language-model) | Little. Gemma 4 12B and Qwen3.5 4B repair about equally well. |
| [Is GAIA's tissue mapping better than ready-made methods?](#3-tissue-mapping-against-external-baselines) | It makes fewer wrong matches. On real data it does not find more right ones than simple text matching. |
| [Do whole files change the answer?](#4-complete-files) | No, for 30 of 30 public runs. The check also stops a real mixture on complete files. |

## 1. Files of known origin

`code/derived_fastq.sh` made four files from each of 12 libraries that were never used to build or test the rules. The starting point was a BAM that keeps its unaligned reads, so the origin of every file is certain.

| File | What it holds | Right answer |
|---|---|---|
| kept | all reads, random order | raw (not an export) |
| sorted | aligned reads, by position | export |
| dedup | aligned, mapping quality ≥ 25, no duplicates, by position | export |
| shuffled | aligned reads, random order | export |

**Result.** The kept, sorted and dedup files were all classified correctly (36 of 36), from the first reads and from whole files. The shuffled ones were not:

| Shuffled exports | n | Mode | Called raw, RULES_v1 | Called raw, with the guard | Undecided, with the guard |
|---|---|---|---|---|---|
| The 12 libraries | 12 | first reads | 4 | 0 | 4 |
| The 12 libraries | 12 | whole file | 5 | 0 | 5 |
| 26 other individuals | 26 | first reads | 8 | 0 | 8 |

All others were called exports.

**Cause.** Without an order by position, an export shows only in the mapping: nearly every read aligns. Two things hid it:

- RULES_v1 also asks that 80% of the sampled reads have mapping quality ≥ 25. In most of the missed files 68–79% did.
- RULES_v1 looks only at the part of the sample taken after the first 5,000 reads. Four of the 26 files were shorter than that, so the rule never applied to them.

**The guard** (`nearly_all_reads_align` in `src/gaia/rawness/rules.py`). Trimmed reads of which at least 95% align are now `R?`, not raw, whatever the size of the file. The 95% is RULES_v1's own limit, so no threshold changed, and the 102 earlier audits keep their results. The highest share seen in a raw library was 94%.

**Limits**

- The guard was written after seeing the 12 libraries. The 26 individuals (`code/fresh_exports.sh`) were meant as its independent test, but they revealed the second cause, and the guard was extended to cover it. So 4 of its 8 catches there are not independent. **The zeros still need a test on new data.**
- With 12 libraries, 0 errors is compatible with a true rate of up to 26%; with 26 individuals, up to 13%.
- A raw, trimmed library with 95% or more human DNA would also be left undecided.
- The files were cut from BAMs, not deposited by anyone. Real exports can differ in other ways.

Every call is in `tables/cascade_runs.tsv` (`_v1` columns: without the guard).

## 2. A second language model

All results in [`reeval_2026-12`](../reeval_2026-12/README.md) came from one small model, Qwen3.5 4B. `code/second_model.py` ran the current code on 19 of the same inputs with Gemma 4 12B (instruction-tuned, Q4_K_M, sha256 `0a270ec9…4c42`), same prompts, on a processor without a graphics card.

Repair F1, mean over seeds:

| Data | Rules only | GAIA, Qwen 4B | GAIA, Gemma 12B |
|---|---|---|---|
| Synthetic errors, light (E2) | 0.804 | 0.889 | 0.891 |
| Synthetic errors, medium (E2) | 0.798 | 0.880 | 0.896 |
| Synthetic errors, severe (E2) | 0.806 | 0.890 | 0.899 |
| Real errors (E3) | 0.663 | 0.682 | 0.677 |

- **The gain over rules alone holds with both models.** Differences between the models are at most 0.023 in any run.
- **No run damaged a correct value,** with either model.
- **A single model doing everything (B1) stays poor with the larger model:** F1 of 0.25–0.49, against 0.81–0.92 for GAIA on the same 34 records. It never gave the right Uberon ID. Most of the IDs it gave belong to unrelated terms.
- When unsure of a tissue, Qwen tends to answer with a related part and Gemma tends to abstain.

**Limits.** Two open models of modest size; no hosted model was tested. B1 was run on one seed of 34 records. The inputs were already used to develop the current ontology mapper.

Tables: `second_model_runs.csv` (scores, tokens, time) and `second_model_differences.csv` (paired differences, 95% bootstrap interval over records).

## 3. Tissue mapping against external baselines

`code/tissue_baselines.py` maps the same strings to Uberon (39,695 labels and exact synonyms) with three methods from outside GAIA:

- **exact**: label or synonym after normalising the text;
- **TF-IDF**: nearest name by character n-grams, as text2term does by default (rebuilt here, not the package itself);
- **SapBERT**: nearest name by a published biomedical embedding.

Share of records, all tissues:

| Method | Real data: right | Real data: unrelated | Synthetic: right | Synthetic: unrelated |
|---|---|---|---|---|
| exact | 36.9% | 0.9% | 24.4% | 0% |
| TF-IDF | 91.7% | 2.1% | 31.5% | 7.5% |
| SapBERT | 91.0% | 2.9% | 77.8% | 7.7% |
| GAIA, Qwen 4B | 90.8% | 1.3% | 36.4% | 0% |
| GAIA, Gemma 12B | 91.0% | 1.3% | 36.2% | 0% |

**One string decides the synthetic column.** `petrous (cochlea)` and its variants are more than half of those records. The reference says "petrous part of temporal bone". SapBERT agrees; GAIA answers "cochlea" or abstains. Both readings can be defended, and the reference is one person's judgement. Without the petrous bone:

| Method | Real data: right | Real data: unrelated | Synthetic: right | Synthetic: unrelated |
|---|---|---|---|---|
| exact | 80.7% | 0.6% | 58.5% | 0% |
| TF-IDF | 86.8% | 3.2% | 75.6% | 17.5% |
| SapBERT | 85.4% | 4.9% | 78.0% | 17.8% |
| GAIA, Qwen 4B | 85.1% | 1.4% | 86.4% | 0.1% |
| GAIA, Gemma 12B | 85.5% | 1.4% | 86.4% | 0% |

**What this supports**

- GAIA's advantage is that it abstains instead of guessing: fewer unrelated terms in both sets.
- On real data, the language model does not find more right terms than nearest-name matching, which costs almost nothing.
- Nearest-name matching followed by an abstention step could give the best of both. Not tested.

**Limits.** The baselines never abstain (except exact), and no score cut-off was tried for them. Real data hold only 38 different strings, so a few common ones dominate; counting each string once, TF-IDF is right for 71%, SapBERT for 55% and GAIA for 50–53%. All tissue scores rest on a reference made by one annotator. `annotation/` holds a blind sheet and a scoring script for a second one; **that annotation has not been done.**

Tables: `tissue_baselines.csv` (scores per run) and `tissue_baseline_predictions.tsv` (each string).

## 4. Complete files

Earlier runs read only the start of each file. Here 42 raw FASTQ files (411 GB, 30 public runs) were read to the end.

- **Same answer.** Every run gets the same level from its first reads and from the whole file: 29 are R0 and one is R2. In 18 of these runs the first reads had been audited before; 12 are new. The whole-file level is GAIA's own answer, not an independent truth, and none of the runs is an export.
- **No file is damaged,** and no two runs are flagged as holding the same reads. Two runs of one individual share about 9% of their sequences, below the threshold.
- **`gaia curate` on complete files** (19 individuals, 30 runs, no language model): 19 runs linked to an individual and 11 left open. The step took 4 minutes with the scans already made. The scans add up to 6.7 hours of reading and ran four at a time.
- **It found label conflicts in one run,** SRR2534132 (Mota). The table says half-UDG, but the damage looks untreated. The archive says single-end, but serves two files. Both went to review; neither was checked against the paper.
- **The check on complete files.** A sheet with the raw run and the export of Lindo 2016 individual `300` was stopped (rule G1, exit code 2) and eager did not start. A sheet with three raw runs (SRR5031475, SRR5031484, SRR5031478) passed.
- **nf-core/eager 2.5.3 finished on those three complete files** (34 of 34 steps, 2 h 54 min including the check, up to 80 CPUs on a busy machine). All default steps ran, `preseq` included. They are not among the 30 runs above; GAIA calls them R2, because reads under 25 bp were removed before deposit.

| Run | Reads | Mapped, % of trimmed reads | Duplicates, % | Reads left | Damage at the ends, 5' C>T / 3' G>A, % |
|---|---|---|---|---|---|
| SRR5031475 | 10,629,986 | 13.2 | 47.7 | 715,813 | 0.6 / 2.8 |
| SRR5031484 | 11,603,789 | 82.14 | 70.2 | 2,807,175 | 0.9 / 4.6 |
| SRR5031478 | 11,914,722 | 10.81 | 70.6 | 371,765 | 1.1 / 3.4 |

Full numbers: `tables/eager_complete_files.tsv`.

**Limits.** These figures show that complete files go through; they were not compared with the published ones. The UDG label in the sheet (`none`) was not checked against the paper. Three single-end runs of one study do not cover paired files, or runs merged under one individual.

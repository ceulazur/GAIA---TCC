# Linker benchmark (22 Dec 2026, plan task 5.1)

Truth: 5,018 runs in 29 packages linked to individuals by Poseidon curators (`poseidon_IDs` in the `.ssf` files of
[minotaur-recipes](https://github.com/poseidon-framework/minotaur-recipes), commit `0efacef`). That repository is
GPL-3, so its files are read from a clone and not copied here.

## Rules (`benchmark.py` -> `results.tsv`)

| method | right | wrong | left for review |
|---|---|---|---|
| sample alias equals the ID | 3,422 | 9 | 1,587 |
| Linker rules | 4,893 | 1 | 124 |

With the true individual removed from the table, 1 of 5,018 runs was still linked (Kennett 2022 `I3422`, which every
archive name calls `I3442`; also the one wrong link above).

## Model on the 124 open runs (`model_test.py` -> `model_results.tsv`)

Qwen3.5-4B (Q8, local llama.cpp), temperature 0.

| open runs | individual in the table | model right / wrong / abstained | closest name right / wrong |
|---|---|---|---|
| no name matches | yes (108) | 81 / 3 / 24 | 107 / 1 |
| no name matches | no (33) | 0 / 0 / 33 | 0 / 33 |
| names conflict | yes (16) | 0 / 16 / 0 | 2 / 14 |
| names conflict | no (6) | 0 / 6 / 0 | 0 / 6 |

- The model's value is knowing when to abstain; the closest name always answers.
- It fails on conflicts, so `Linker` no longer asks about them. **This restriction was chosen after seeing these results.**
- Its answers are suggestions for a person to confirm. They never become links.

## Limits

- The rules were written after looking at these packages' naming styles; expect less on new data.
- 107 of the 108 "no name matches" runs come from one package (2025_Amjadi_NorthernIran, `IRN01` deposited as
  `IRNS01`) and all 16 conflicts from another (2021_PattersonNature). The model result is close to two case studies.
- One small model was tested.

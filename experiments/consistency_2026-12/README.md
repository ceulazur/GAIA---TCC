# Consistency Auditor benchmark (24 Dec 2026, plan tasks 3.4 and 5.2)

Does the auditor notice a wrong label, and does it stay quiet when the label is right? Thresholds
(`src/gaia/rawness/config/consistency.json`, version c1) were set on the 83 Minotaur and 19 calibration runs and frozen
before the other two sets were scored. Full output: `results.txt`.

| set | runs | use |
|---|---|---|
| `new61` | 61 Minotaur runs from 26 packages that no earlier audit used, first 20,000 reads each | fair test |
| `aadr` | 329 PRJEB106907 runs whose AADR entry gives one library type; UDG only | fair test, little data per run |
| `minotaur83` | the runs the thresholds were set on | not a fair test |

`fetch_new.py` drew 79 runs (three per package, fixed seed); ENA refused the connection for 18, so 61 were measured.

## Curator labels as given

| check | new61: agree / conflict / undecided | minotaur83 |
|---|---|---|
| UDG | 32 / 1 / 28 | 44 / 1 / 38 |
| capture or shotgun | 35 / 0 / 26 | 51 / 1 / 31 |
| layout | 58 / 3 / 0 | 79 / 4 / 0 |
| FASTQ holds only mapped reads | 15 / 0 / 0 | 20 / 1 / 0 |

AADR: 27 agree, 0 conflicts, 302 undecided (that audit kept only a few hundred mapped reads per run).

## Wrong labels injected, new61

| wrong label given | detected | undecided | accepted as right |
|---|---|---|---|
| untreated called half | 13 | 2 | 0 |
| untreated called full | 11 | 4 | 0 |
| half called untreated | 12 | 32 | 0 |
| half called full | 16 | 26 | 2 |
| shotgun called 1240k | 27 | 4 | 0 |
| capture called shotgun | 8 | 4 | 2 |

The test assumes the curator label is right. Runs already in conflict are left out.

## Real conflicts worth checking

- **Carlhoff 2021 GUP001:** ERR5490526 (library A0101, half) and ERR5490529 (library A0102, untreated) both hold
  23,288,459 reads, and every measurement on the first 20,000 is identical. The reads look untreated, so the A0101 file
  is probably a second copy of A0102. File checksums differ and the whole files were not compared.
- **Kennett 2022 I3442:** ERR7735779 (`I3442_all.1240k`) is labelled half, but damage decays gradually. "all" may mean
  several libraries were pooled; not confirmed.
- **Amjadi 2025 IRNGC02:** ERR15001261 is `WGS` in ENA, but 24% of reads fall on 1240k sites (shotgun runs: at most 8%).
- **Layout:** 174 of 5,018 runs are `PAIRED` in ENA but have one FASTQ (Papac 124, Sasso 48, Ferraz 2).
- **Salazar 2023:** some FASTQ files have the end bases replaced by N. Damage then reads as zero, which RULES_v1 reports
  as "flat (full-UDG, modern, or damage removed)". The auditor answers "not assessable" instead.

## Limits

- It abstains often: 28 of 61 UDG labels. UDG-half is harder to confirm than untreated.
- Only one fully UDG-treated run is in new61, so that label is barely tested.
- Capture is recognised only for 1240k-like panels. Mostly mitochondrial samples are left undecided, because the start
  of a sorted file can look like a mitochondrial capture.
- `ss.USER`, `OTHER` and similar labels are not interpreted.
- The plan named reference and duplicate handling as the evidence for capture or shotgun. In the AADR audit duplicate
  handling follows the lab's habit (removed in 94% of capture runs, but also in 16% of shotgun runs), so the share of
  reads on target sites is used instead.

## Rerun

    python fetch_new.py RECORDS USED_SUMMARY HS37D5_PREFIX SITES.snp OUT.tsv
    python benchmark.py --name new61 --details measurements_new61.tsv --records RECORDS

`RECORDS` is `minotaur_runs_tier0.tsv` from the rawaudit work (it carries the curators' `udg` label, so it is not copied
here). `remeasure_stored.py` adds the on-target numbers to an older audit from its stored BAMs.

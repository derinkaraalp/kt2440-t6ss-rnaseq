# T9: the other two K3 patterns under strand-aware counting

Do the 'both units up' and 'unit B only' patterns of João's package survive when the strand is respected? The third pattern, 'tssM3 only', did not (T2, T3): in four of its six contrasts it was antisense read-through from PP_2628, and in the other two (GSE287362) a single stack of sense reads at 3,005,146. Script: `pipeline/remaining_patterns.py`; contrasts and João's values: `config/remaining_patterns_contrasts.tsv`.

log2FC here is DESeq2 (PyDESeq2 0.5.2, design ~group, no shrinkage) on our own counts. João's is log2((mean TPM + 1) ratio) minus the genome-median shift, which compresses fold changes at low expression, so compare direction and rough size, not exact values.

## Verdict per contrast

A unit counts as 'up' when more than half of the genes DESeq2 could test are significantly up on sense reads (padj < 0.05). K3 unit A is PP_2625-2627 (+ strand), unit B PP_2610-2624 (- strand).

| pair_id   | study       | pattern    | unitA_up/tested   | unitB_up/tested   | verdict on sense reads                            |
|:----------|:------------|:-----------|:------------------|:------------------|:--------------------------------------------------|
| P011      | GSE85475    | unitB_only | 3/3               | 15/15             | both units up in sense                            |
| P012      | GSE85475    | unitB_only | 0/3               | 2/11              | no unit-level rise in sense (2 single gene(s) up) |
| P031      | GSE322955   | unitB_only | 1/3               | 2/13              | no unit-level rise in sense (3 single gene(s) up) |
| ALE1      | ALE         | both_units | 3/3               | 15/15             | both units up in sense                            |
| HNS1      | HNS_protein | both_units | 0/0               | 0/0               | untestable (unstranded)                           |

## Strandedness and QC

| study       | call   |   samples | frac_s2 range   | aligned_%   | excluded   |
|:------------|:-------|----------:|:----------------|:------------|:-----------|
| ALE         | -s 2   |         2 | 0.951-0.952     | 98.93-99.03 | nan        |
| GSE322955   | -s 2   |         4 | 0.964-0.984     | 95.32-98.98 | nan        |
| GSE85475    | -s 2   |         9 | 0.476-0.984     | 48.07-98.94 | SRX2012748 |
| HNS_protein | -s 0   |         4 | 0.500-0.501     | 93.30-96.76 | nan        |
| GSE149827   | -s 2   |         8 | 0.950-0.966     | 99.36-99.84 | nan        |

## Per gene, at -s 0 and at the called strandedness

The six genes João names, plus the convergent PP_2628; `per_gene.tsv` carries all 18 K3 genes, all 15 K2 genes and PP_2628. `antisense_%` is the share of that gene's reads on the opposite strand, and `sense_reads` the depth the sense log2FC rests on. A pattern that is real sense transcription keeps its log2FC when only sense reads are counted and has a low antisense share; one that was antisense collapses.

| pair_id   | pattern    | gene    |   joao_log2fc |   log2fc_s0 |   padj_s0 |   log2fc_sense |   padj_sense |   sense_reads |   antisense_% |
|:----------|:-----------|:--------|--------------:|------------:|----------:|---------------:|-------------:|--------------:|--------------:|
| P011      | unitB_only | vasI3   |          0.92 |        2.82 |      0    |           3.13 |         0    |            97 |           4.9 |
| P011      | unitB_only | tssA3   |          0.9  |        2.21 |      0    |           2.79 |         0    |           264 |           9   |
| P011      | unitB_only | tssM3   |          0.2  |        0.19 |      0.36 |           0.88 |         0    |          1760 |          59.3 |
| P011      | unitB_only | tke5    |          1.33 |        3.12 |      0    |           3.89 |         0    |           633 |          22   |
| P011      | unitB_only | hcp3    |          1.26 |        1.51 |      0    |           3.39 |         0    |           478 |          24.7 |
| P011      | unitB_only | tssB3   |          2.79 |        5.16 |      0    |           5.99 |         0    |           465 |           4.3 |
| P011      | unitB_only | PP_2628 |        nan    |       -0.85 |      0    |          -0.65 |         0    |          9596 |           2.2 |
| P012      | unitB_only | vasI3   |          0.88 |        0.65 |    nan    |           0.51 |       nan    |            25 |          10.7 |
| P012      | unitB_only | tssA3   |          0.75 |       -0.05 |      0.96 |           0.06 |         0.96 |            70 |          22.2 |
| P012      | unitB_only | tssM3   |         -0.14 |       -0.47 |      0.04 |          -0.19 |         0.57 |          1143 |          63.6 |
| P012      | unitB_only | tke5    |          0.42 |        1.05 |      0.01 |           1.07 |         0.06 |           127 |          42   |
| P012      | unitB_only | hcp3    |          0.29 |        0.18 |      0.72 |           0.54 |         0.44 |           107 |          65.8 |
| P012      | unitB_only | tssB3   |          2.19 |        4.26 |      0    |           4.86 |         0    |           194 |           4.4 |
| P012      | unitB_only | PP_2628 |        nan    |       -1.04 |      0    |          -1    |         0    |          8594 |           1.5 |
| P031      | unitB_only | vasI3   |          0.28 |        0.32 |      0.78 |           0.48 |         0.68 |            53 |           1.9 |
| P031      | unitB_only | tssA3   |          0.62 |        0.79 |      0.33 |           1.12 |         0.22 |            72 |          22.6 |
| P031      | unitB_only | tssM3   |          1.08 |        1.17 |      0    |           1.32 |         0    |           873 |          28.6 |
| P031      | unitB_only | tke5    |          0.5  |        0.12 |      0.88 |          -0.03 |         0.98 |           104 |          39.2 |
| P031      | unitB_only | hcp3    |          0.42 |        0.45 |      0.36 |           0.66 |         0.36 |           142 |          64.8 |
| P031      | unitB_only | tssB3   |          2.18 |        3.5  |      0    |           6.29 |         0    |            65 |          12.2 |
| P031      | unitB_only | PP_2628 |        nan    |        0.16 |      0.74 |           0.33 |         0.47 |           792 |          11.4 |
| ALE1      | both_units | vasI3   |          4.87 |        5.25 |      0    |           5.24 |         0    |          3690 |           0.5 |
| ALE1      | both_units | tssA3   |          4.36 |        5.19 |      0    |           5.59 |         0    |          3230 |           1.4 |
| ALE1      | both_units | tssM3   |          2.88 |        3.1  |      0    |           3.5  |         0    |         11887 |           7.4 |
| ALE1      | both_units | tke5    |          1.43 |        3.02 |      0    |           2.7  |         0    |          1315 |          37.4 |
| ALE1      | both_units | hcp3    |          1.88 |        1.95 |      0    |           3.38 |         0    |          2545 |          23.7 |
| ALE1      | both_units | tssB3   |          3.94 |        4.78 |      0    |           4.92 |         0    |           779 |           3   |
| ALE1      | both_units | PP_2628 |        nan    |        0.96 |      0    |           0.02 |         0.93 |          3012 |          36.9 |
| HNS1      | both_units | vasI3   |          2.61 |        2.96 |      0    |         nan    |       nan    |           nan |         nan   |
| HNS1      | both_units | tssA3   |          3.19 |        3.45 |      0    |         nan    |       nan    |           nan |         nan   |
| HNS1      | both_units | tssM3   |          0.8  |        0.74 |      0    |         nan    |       nan    |           nan |         nan   |
| HNS1      | both_units | tke5    |          0.29 |        1.86 |      0    |         nan    |       nan    |           nan |         nan   |
| HNS1      | both_units | hcp3    |         -0.16 |       -0.27 |      0.45 |         nan    |       nan    |           nan |         nan   |
| HNS1      | both_units | tssB3   |          1.68 |        1.79 |      0    |         nan    |       nan    |           nan |         nan   |
| HNS1      | both_units | PP_2628 |        nan    |       -0.58 |      0    |         nan    |       nan    |           nan |         nan   |

## tssB3 (PP_2624), where the NaCl contrasts peak

| pair_id   | variant   |   joao_log2fc |   log2fc_s0 |   log2fc_sense |   padj_sense |   sense_reads |   antisense_% |
|:----------|:----------|--------------:|------------:|---------------:|-------------:|--------------:|--------------:|
| P011      | all       |          2.79 |        5.16 |           5.99 |            0 |           465 |           4.3 |
| P011      | noBad     |          2.79 |        5.07 |           5.96 |            0 |           464 |           4.3 |
| P012      | all       |          2.19 |        4.26 |           4.86 |            0 |           194 |           4.4 |
| P012      | noBad     |          2.19 |        4.19 |           4.87 |            0 |           193 |           4.5 |
| P031      | all       |          2.18 |        3.5  |           6.29 |            0 |            65 |          12.2 |
| ALE1      | all       |          3.94 |        4.78 |           4.92 |            0 |           779 |           3   |
| HNS1      | all       |          1.68 |        1.79 |         nan    |          nan |           nan |         nan   |

## Per K3 unit (median log2FC over the unit's genes)

| pair_id   | study       | pattern    | unit   |   joao_median_log2fc |   median_log2fc_s0 |   median_log2fc_sense |   n_tested_sense |   n_up_sense |   sense_reads |   antisense_% |
|:----------|:------------|:-----------|:-------|---------------------:|-------------------:|----------------------:|-----------------:|-------------:|--------------:|--------------:|
| P011      | GSE85475    | unitB_only | A      |                 0.9  |               2.21 |                  2.79 |                3 |            3 |          2121 |          55   |
| P011      | GSE85475    | unitB_only | B      |                 1.48 |               3.13 |                  5.18 |               15 |           15 |          5473 |          25.4 |
| P012      | GSE85475    | unitB_only | A      |                 0.75 |              -0.05 |                  0.06 |                3 |            0 |          1238 |          62   |
| P012      | GSE85475    | unitB_only | B      |                 0.72 |              -0.08 |                  0.38 |               11 |            2 |           758 |          63.2 |
| P031      | GSE322955   | unitB_only | A      |                 0.62 |               0.79 |                  1.12 |                3 |            1 |           998 |          27.1 |
| P031      | GSE322955   | unitB_only | B      |                 0.63 |               0.78 |                  0.66 |               13 |            2 |           771 |          64.4 |
| ALE1      | ALE         | both_units | A      |                 4.36 |               5.19 |                  5.24 |                3 |            3 |         18807 |           5.1 |
| ALE1      | ALE         | both_units | B      |                 2.12 |               2.44 |                  4.14 |               15 |           15 |         12093 |          26.5 |
| HNS1      | HNS_protein | both_units | A      |                 2.61 |               2.96 |                nan    |                0 |            0 |             0 |         nan   |
| HNS1      | HNS_protein | both_units | B      |                 1.32 |               1.51 |                nan    |                0 |            0 |             0 |         nan   |

## Unit ratio, unstranded vs sense only

log2(unit A per kb / unit B per kb), condition minus control, from `results/unit_ratio/per_contrast.tsv` (T8). A positive delta means unit A rose relative to unit B. HNS_protein has no row: it is unstranded.

| pair_id   | cluster   |   delta_unstranded |   delta_sense |   change | cross_study   |
|:----------|:----------|-------------------:|--------------:|---------:|:--------------|
| P011      | K2        |              -0.28 |         -0.88 |    -0.6  | False         |
| P011      | K3        |              -2.35 |         -3.59 |    -1.25 | False         |
| P012      | K2        |              -0.66 |         -0.88 |    -0.23 | False         |
| P012      | K3        |              -0.97 |         -1.68 |    -0.71 | False         |
| P031      | K2        |              -0.22 |         -0.36 |    -0.14 | False         |
| P031      | K3        |               0.36 |          0.26 |    -0.1  | False         |
| ALE1      | K2        |               0.78 |          0.13 |    -0.65 | True          |
| ALE1      | K3        |               1.07 |          0.23 |    -0.84 | True          |

## hcp2 / hcp3 at MAPQ >= 10

hcp2 (PP_4082) and hcp3 (PP_2615) are 99.4 % identical at protein level and reads multi-map between them, so the brief asks for a MAPQ >= 10 count next to the all-reads count. `senseQ10` repeats the whole DESeq2 contrast on MAPQ >= 10 sense counts.

| pair_id   | gene   | old_locus_tag   |   sense_reads |   sense_reads_q10 |   retained_% |   log2fc_sense |   log2fc_sense_q10 |   padj_sense_q10 |
|:----------|:-------|:----------------|--------------:|------------------:|-------------:|---------------:|-------------------:|-----------------:|
| P011      | hcp3   | PP_2615         |           478 |               175 |         36.6 |           3.39 |               3.74 |             0    |
| P011      | hcp2   | PP_4082         |           299 |                61 |         20.4 |           2.64 |               0.91 |             0.17 |
| P012      | hcp3   | PP_2615         |           107 |                33 |         30.8 |           0.54 |               0.74 |           nan    |
| P012      | hcp2   | PP_4082         |            88 |                36 |         40.9 |           0.01 |              -0.63 |           nan    |
| P031      | hcp3   | PP_2615         |           142 |                68 |         47.9 |           0.66 |               0.75 |             0.46 |
| P031      | hcp2   | PP_4082         |           187 |               105 |         56.1 |           0.17 |               0.33 |             0.72 |
| ALE1      | hcp3   | PP_2615         |          2545 |               855 |         33.6 |           3.38 |               3.12 |             0    |
| ALE1      | hcp2   | PP_4082         |          2691 |              1003 |         37.3 |           3.25 |               3.09 |             0    |
| HNS1      | hcp3   | PP_2615         |           nan |               nan |        nan   |         nan    |             nan    |           nan    |
| HNS1      | hcp2   | PP_4082         |           nan |               nan |        nan   |         nan    |             nan    |           nan    |

## GSE85475 with and without the bad control SRX2012748

Our alignment rate for SRX2012748 is in the QC table above; it is also the one sample of the nine with no strand preference *on all assigned reads*, so it was left out of the strandedness consensus (`STRAND_EXCLUDE`). Each GSE85475 contrast is run both ways; 'noBad' is 3 v 2, as João had it.

*(Corrected 2027-01-01: that apparent lack of strand preference is an rRNA artefact. On protein-coding genes the library reads 0.963, reverse-stranded like the other twenty — see `docs/T13_prereg.md` §307-314 and the corrected paragraph in `NOTES.md`. Its only real defect is the ~48 % alignment rate, and excluding it changes tssB3's sense log2FC by at most 0.03.)*

| pair_id   | variant   | unit   |   median_log2fc_s0 |   median_log2fc_sense |   n_up_sense |
|:----------|:----------|:-------|-------------------:|----------------------:|-------------:|
| P011      | all       | A      |               2.21 |                  2.79 |            3 |
| P011      | all       | B      |               3.13 |                  5.18 |           15 |
| P011      | noBad     | A      |               2.35 |                  3.07 |            3 |
| P011      | noBad     | B      |               3.08 |                  5.13 |           15 |
| P012      | all       | A      |              -0.05 |                  0.06 |            0 |
| P012      | all       | B      |              -0.08 |                  0.38 |            2 |
| P012      | noBad     | A      |               0.14 |                  0.44 |            0 |
| P012      | noBad     | B      |               0.04 |                  0.26 |            2 |

The cross-checks in `results/unit_ratio/` and `results/t7_signals/` still include SRX2012748 in the GSE85475 control group; only the DESeq2 contrasts here are run both ways.

## Notes

- ALE1: cross-study contrast — condition from ALE, control from GSE149827. They differ in carbon source and strain as well as in study, so the comparison is confounded.
- HNS1: HNS_protein is unstranded (-s 0); sense and antisense cannot be separated, so this pattern can be neither confirmed nor refuted here.

Tables: `per_gene.tsv`, `per_unit.tsv`, `qc.tsv`; DESeq2 per contrast: `de/`. Unit ratio: `results/unit_ratio/`. Read-through and the T7 signals: `results/<study>/checks/` and `results/t7_signals/`. Interpretation: `NOTES.md`.

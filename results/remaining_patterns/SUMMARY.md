# T9: the other two K3 patterns under strand-aware counting

Do the 'both units up' and 'unit B only' patterns of João's package survive when the strand is respected? The third pattern, 'tssM3 only', did not (T2, T3): it was antisense read-through from PP_2628. Script: `pipeline/remaining_patterns.py`; contrasts and João's values: `config/remaining_patterns_contrasts.tsv`.

log2FC here is DESeq2 (PyDESeq2 0.5.2, design ~group, no shrinkage) on our own counts. João's is log2((mean TPM + 1) ratio) minus the genome-median shift, which compresses fold changes at low expression, so compare direction and rough size, not exact values.

## Strandedness and QC

| study       | call   |   samples | frac_s2 range   | aligned_%   | excluded   |
|:------------|:-------|----------:|:----------------|:------------|:-----------|
| ALE         | -s 2   |         2 | 0.951-0.952     | 98.93-99.03 | nan        |
| GSE322955   | -s 2   |         4 | 0.964-0.984     | 95.32-98.98 | nan        |
| GSE85475    | -s 2   |         9 | 0.476-0.984     | 48.07-98.94 | SRX2012748 |
| HNS_protein | -s 0   |         4 | 0.500-0.501     | 93.30-96.76 | nan        |
| GSE149827   | -s 2   |         8 | 0.950-0.966     | 99.36-99.84 | nan        |

## Per gene, at -s 0 and at the called strandedness

`antisense_%` is the share of that gene's reads on the opposite strand. A pattern that is real sense transcription keeps its log2FC when only sense reads are counted and has a low antisense share; one that was antisense collapses.

| pair_id   | pattern    | gene    |   joao_log2fc |   log2fc_s0 |   padj_s0 |   log2fc_sense |   padj_sense |   antisense_% |
|:----------|:-----------|:--------|--------------:|------------:|----------:|---------------:|-------------:|--------------:|
| P011      | unitB_only | tssM3   |          0.2  |        0.19 |      0.36 |           0.88 |         0    |          59.3 |
| P011      | unitB_only | tssA3   |          0.9  |        2.21 |      0    |           2.79 |         0    |           9   |
| P011      | unitB_only | vasI3   |          0.92 |        2.82 |      0    |           3.13 |         0    |           4.9 |
| P011      | unitB_only | tssB3   |          2.79 |        5.16 |      0    |           5.99 |         0    |           4.3 |
| P011      | unitB_only | hcp3    |          1.26 |        1.51 |      0    |           3.39 |         0    |          24.7 |
| P011      | unitB_only | tke5    |          1.33 |        3.12 |      0    |           3.89 |         0    |          22   |
| P011      | unitB_only | PP_2628 |        nan    |       -0.85 |      0    |          -0.65 |         0    |           2.2 |
| P012      | unitB_only | tssM3   |         -0.14 |       -0.47 |      0.04 |          -0.19 |         0.57 |          63.6 |
| P012      | unitB_only | tssA3   |          0.75 |       -0.05 |      0.96 |           0.06 |         0.96 |          22.2 |
| P012      | unitB_only | vasI3   |          0.88 |        0.65 |    nan    |           0.51 |       nan    |          10.7 |
| P012      | unitB_only | tssB3   |          2.19 |        4.26 |      0    |           4.86 |         0    |           4.4 |
| P012      | unitB_only | hcp3    |          0.29 |        0.18 |      0.72 |           0.54 |         0.44 |          65.8 |
| P012      | unitB_only | tke5    |          0.42 |        1.05 |      0.01 |           1.07 |         0.06 |          42   |
| P012      | unitB_only | PP_2628 |        nan    |       -1.04 |      0    |          -1    |         0    |           1.5 |
| P031      | unitB_only | tssM3   |          1.08 |        1.17 |      0    |           1.32 |         0    |          28.6 |
| P031      | unitB_only | tssA3   |          0.62 |        0.79 |      0.33 |           1.12 |         0.22 |          22.6 |
| P031      | unitB_only | vasI3   |          0.28 |        0.32 |      0.78 |           0.48 |         0.68 |           1.9 |
| P031      | unitB_only | tssB3   |          2.18 |        3.5  |      0    |           6.29 |         0    |          12.2 |
| P031      | unitB_only | hcp3    |          0.42 |        0.45 |      0.36 |           0.66 |         0.36 |          64.8 |
| P031      | unitB_only | tke5    |          0.5  |        0.12 |      0.88 |          -0.03 |         0.98 |          39.2 |
| P031      | unitB_only | PP_2628 |        nan    |        0.16 |      0.74 |           0.33 |         0.47 |          11.4 |
| ALE1      | both_units | tssM3   |          2.88 |        3.1  |      0    |           3.5  |         0    |           7.4 |
| ALE1      | both_units | tssA3   |          4.36 |        5.19 |      0    |           5.59 |         0    |           1.4 |
| ALE1      | both_units | vasI3   |          4.87 |        5.25 |      0    |           5.24 |         0    |           0.5 |
| ALE1      | both_units | tssB3   |          3.94 |        4.78 |      0    |           4.92 |         0    |           3   |
| ALE1      | both_units | hcp3    |          1.88 |        1.95 |      0    |           3.38 |         0    |          23.7 |
| ALE1      | both_units | tke5    |          1.43 |        3.02 |      0    |           2.7  |         0    |          37.4 |
| ALE1      | both_units | PP_2628 |        nan    |        0.96 |      0    |           0.02 |         0.93 |          36.9 |
| HNS1      | both_units | tssM3   |          0.8  |        0.74 |      0    |         nan    |       nan    |         nan   |
| HNS1      | both_units | tssA3   |          3.19 |        3.45 |      0    |         nan    |       nan    |         nan   |
| HNS1      | both_units | vasI3   |          2.61 |        2.96 |      0    |         nan    |       nan    |         nan   |
| HNS1      | both_units | tssB3   |          1.68 |        1.79 |      0    |         nan    |       nan    |         nan   |
| HNS1      | both_units | hcp3    |         -0.16 |       -0.27 |      0.45 |         nan    |       nan    |         nan   |
| HNS1      | both_units | tke5    |          0.29 |        1.86 |      0    |         nan    |       nan    |         nan   |
| HNS1      | both_units | PP_2628 |        nan    |       -0.58 |      0    |         nan    |       nan    |         nan   |

## Per K3 unit (median log2FC over the unit's genes)

| pair_id   | study       | pattern    | unit   |   joao_median_log2fc |   median_log2fc_s0 |   median_log2fc_sense |   n_tested_sense |   antisense_% |
|:----------|:------------|:-----------|:-------|---------------------:|-------------------:|----------------------:|-----------------:|--------------:|
| P011      | GSE85475    | unitB_only | A      |                 0.9  |               2.21 |                  2.79 |                3 |          55   |
| P011      | GSE85475    | unitB_only | B      |                 1.48 |               3.13 |                  5.18 |               15 |          25.4 |
| P012      | GSE85475    | unitB_only | A      |                 0.75 |              -0.05 |                  0.06 |                3 |          62   |
| P012      | GSE85475    | unitB_only | B      |                 0.72 |              -0.08 |                  0.38 |               11 |          63.2 |
| P031      | GSE322955   | unitB_only | A      |                 0.62 |               0.79 |                  1.12 |                3 |          27.1 |
| P031      | GSE322955   | unitB_only | B      |                 0.63 |               0.78 |                  0.66 |               13 |          64.4 |
| ALE1      | ALE         | both_units | A      |                 4.36 |               5.19 |                  5.24 |                3 |           5.1 |
| ALE1      | ALE         | both_units | B      |                 2.12 |               2.44 |                  4.14 |               15 |          26.5 |
| HNS1      | HNS_protein | both_units | A      |                 2.61 |               2.96 |                nan    |                0 |         nan   |
| HNS1      | HNS_protein | both_units | B      |                 1.32 |               1.51 |                nan    |                0 |         nan   |

## GSE85475 with and without the bad control SRX2012748

Our alignment rate for SRX2012748 is in the QC table above; it is also the one sample of the nine with no strand preference, so it was left out of the strandedness consensus (`STRAND_EXCLUDE`). Each GSE85475 contrast is run both ways; 'noBad' is 3 v 2, as João had it.

| pair_id   | variant   | unit   |   median_log2fc_s0 |   median_log2fc_sense |
|:----------|:----------|:-------|-------------------:|----------------------:|
| P011      | all       | A      |               2.21 |                  2.79 |
| P011      | all       | B      |               3.13 |                  5.18 |
| P011      | noBad     | A      |               2.35 |                  3.07 |
| P011      | noBad     | B      |               3.08 |                  5.13 |
| P012      | all       | A      |              -0.05 |                  0.06 |
| P012      | all       | B      |              -0.08 |                  0.38 |
| P012      | noBad     | A      |               0.14 |                  0.44 |
| P012      | noBad     | B      |               0.04 |                  0.26 |

## Notes

- ALE1: cross-study contrast — condition from ALE, control from GSE149827. They differ in carbon source and strain as well as in study, so the comparison is confounded.
- HNS1: HNS_protein is unstranded (-s 0); sense and antisense cannot be separated, so this pattern can be neither confirmed nor refuted here.

Tables: `per_gene.tsv`, `per_unit.tsv`, `qc.tsv`; DESeq2 per contrast: `de/`. Unit ratio: `results/unit_ratio/`. Read-through and the T7 signals: `results/<study>/checks/` and `results/t7_signals/`. Interpretation: `NOTES.md`.

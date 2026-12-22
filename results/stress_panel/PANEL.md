# T13 - is the K3 unit B promoter osmotic-specific?

`pipeline/stress_panel.py`, applying `docs/T13_prereg.md` with no threshold changed. 3 of 16 arms scored.

## Verdict per arm

| pair_id   | study     | contrast                      |   tssB3 (PP_2624) cond |   tssB3 (PP_2624) ctrl |   tssB3 raw cond |   tssB3 raw ctrl |   tssB3 lfc_lower95 |   tssB3 lfc_percentile | verdict   |
|:----------|:----------|:------------------------------|-----------------------:|-----------------------:|-----------------:|-----------------:|--------------------:|-----------------------:|:----------|
| S01       | GSE85475  | NaCl_7min vs WT_control_0min  |                 1.044  |                 0.0375 |             61.7 |              3   |               3.761 |                  99.98 | INDUCED   |
| S02       | GSE85475  | NaCl_60min vs WT_control_0min |                 1.9588 |                 0.0375 |            152   |              3   |               4.9   |                  99.1  | INDUCED   |
| S11       | GSE322955 | M9_glucose_NaCl vs M9_glucose |                 0.4766 |                 0.0091 |             32   |              0.5 |               3.278 |                  99.91 | INDUCED   |

## The pre-registered reading

- Osmotic arms meeting the rule: 3 of 3.
- Non-osmotic stress arms meeting the rule: 0.

## Everything the pre-registration asks to be reported beside the verdict

| pair_id   | study     | contrast                      | question        | cond_group      | ctrl_group      |   n_cond |   n_ctrl | call   |   tssB3 (PP_2624) cond |   tssB3 (PP_2624) ctrl |   K3 unitB proximal (PP_2623-24) cond |   K3 unitB proximal (PP_2623-24) ctrl |   K3 unitB distal (PP_2610-22) cond |   K3 unitB distal (PP_2610-22) ctrl |   K3 unitB all (PP_2610-24) cond |   K3 unitB all (PP_2610-24) ctrl |   K3 unitA (PP_2625-26) cond |   K3 unitA (PP_2625-26) ctrl |   tssM3 (PP_2627) cond |   tssM3 (PP_2627) ctrl |   tssB2 (PP_4074) cond |   tssB2 (PP_4074) ctrl |   K2 unitB (PP_4074-85) cond |   K2 unitB (PP_4074-85) ctrl |   K2 unitA (PP_4071-73) cond |   K2 unitA (PP_4071-73) ctrl |   K1 (PP_3088-3110) cond |   K1 (PP_3088-3110) ctrl |   tssB3 raw cond |   tssB3 raw ctrl |   polarity_cond |   polarity_ctrl |   tssB3 log2FC |   tssB3 lfcSE |   tssB3 lfc_lower95 |   tssB3 padj |   tssB3 lfc_percentile |   genes_padj<0.05_% |   genes_|lfc|>1_% |   unitA lfc_lower95_min |   gap_minus_left |   gap_n_frag_minus | verdict   | unitA_moves   |
|:----------|:----------|:------------------------------|:----------------|:----------------|:----------------|---------:|---------:|:-------|-----------------------:|-----------------------:|--------------------------------------:|--------------------------------------:|------------------------------------:|------------------------------------:|---------------------------------:|---------------------------------:|-----------------------------:|-----------------------------:|-----------------------:|-----------------------:|-----------------------:|-----------------------:|-----------------------------:|-----------------------------:|-----------------------------:|-----------------------------:|-------------------------:|-------------------------:|-----------------:|-----------------:|----------------:|----------------:|---------------:|--------------:|--------------------:|-------------:|-----------------------:|--------------------:|------------------:|------------------------:|-----------------:|-------------------:|:----------|:--------------|
| S01       | GSE85475  | NaCl_7min vs WT_control_0min  | osmotic, 7 min  | NaCl_7min       | WT_control_0min |        3 |        3 | -s 2   |                 1.044  |                 0.0375 |                                0.2764 |                                0.0219 |                              0.0598 |                              0.0314 |                           0.0859 |                           0.0303 |                       0.059  |                       0.0617 |                 0.3498 |                 0.4104 |                 0.344  |                 0.0237 |                       0.1024 |                       0.0447 |                       0.2136 |                       0.1729 |                   2.8213 |                   2.8731 |             61.7 |              3   |            4.62 |            0.7  |          4.865 |         0.563 |               3.761 |  6.00089e-16 |                  99.98 |                18.7 |               8.7 |                  -1.229 |          10.1916 |              145.3 | INDUCED   | False         |
| S02       | GSE85475  | NaCl_60min vs WT_control_0min | osmotic, 60 min | NaCl_60min      | WT_control_0min |        3 |        3 | -s 2   |                 1.9588 |                 0.0375 |                                1.1981 |                                0.0219 |                              0.6193 |                              0.0314 |                           0.6892 |                           0.0303 |                       0.3176 |                       0.0617 |                 0.6337 |                 0.4104 |                 0.3725 |                 0.0237 |                       0.2951 |                       0.0447 |                       0.6131 |                       0.1729 |                  19.0231 |                   2.8731 |            152   |              3   |            1.93 |            0.7  |          5.992 |         0.557 |               4.9   |  6.58405e-26 |                  99.1  |                62.8 |              48.4 |                   2.007 |           3.57   |              223.3 | INDUCED   | True          |
| S11       | GSE322955 | M9_glucose_NaCl vs M9_glucose | osmotic         | M9_glucose_NaCl | M9_glucose      |        2 |        2 | -s 2   |                 0.4766 |                 0.0091 |                                0.2802 |                                0.034  |                              0.0783 |                              0.0599 |                           0.1027 |                           0.0568 |                       0.1232 |                       0.0768 |                 0.5722 |                 0.2527 |                 0.575  |                 0.1189 |                       0.1872 |                       0.1036 |                       0.2954 |                       0.2141 |                   2.4307 |                   2.443  |             32   |              0.5 |            3.58 |            0.57 |          6.29  |         1.537 |               3.278 |  0.000405395 |                  99.91 |                26.1 |              25.3 |                  -0.942 |           0.7501 |               49   | INDUCED   | False         |

## The same levels at MAPQ >= 10

| pair_id   | contrast                      |
|:----------|:------------------------------|
| S01       | NaCl_7min vs WT_control_0min  |
| S02       | NaCl_60min vs WT_control_0min |
| S11       | M9_glucose_NaCl vs M9_glucose |

Tables: `per_arm.tsv` (one row per arm), `per_sample.tsv` (one row per library), `de/` (DESeq2 per arm). Figure: `levels.png`.

## Not scored

- S03: not counted yet (SRX2012757, SRX2012759, SRX2012761); skipped.
- S04: not counted yet (SRX2012758, SRX2012760, SRX2012762); skipped.
- S05: not counted yet (SRX2012763, SRX2012765, SRX2012767); skipped.
- S06: not counted yet (SRX2012764, SRX2012766, SRX2012768); skipped.
- S12: not counted yet (SRX32368488, SRX32368489); skipped.
- S13: not counted yet (SRX32368490, SRX32368491); skipped.
- S14: not counted yet (SRX32368492, SRX32368493); skipped.
- S15: not counted yet (SRX32368494, SRX32368495); skipped.
- S16: not counted yet (SRX32368496, SRX32368497); skipped.
- S17: not counted yet (SRX32368498, SRX32368499); skipped.
- S18: not counted yet (SRX32368480, SRX32368481); skipped.
- S19: not counted yet (SRX32368482, SRX32368483); skipped.
- S20: not counted yet (SRX32368484, SRX32368485, SRX32368482, SRX32368483); skipped.

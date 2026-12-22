# Ratio between the two divergent units of K2 and K3: unstranded vs sense only

Prompted by João's reply of 2026-12-17: the two units of a cluster are on opposite strands, so a ratio between them has to be built from sense reads only. His own counts were made with featureCounts `-s 0`.

Units are named by their genes, because which one lies at the lower coordinate flips between the clusters (João's 'downstream' group is K3 unit A):

| cluster | unit A | strand | unit B | strand |
|---|---|---|---|---|
| K3 | PP_2625-PP_2627 (vasI3-tssA3-tssM3) | + | PP_2610-PP_2624 (tssB3...hcp3, vgrG3, Tke5) | - |
| K2 | PP_4071-PP_4073 (tssM2-tssA2-vasI2) | - | PP_4074-PP_4085 (tssB2...hcp2, vgrG2, Tke4) | + |

Value: log2 of (unit A reads per kb / unit B reads per kb), within one sample, so library size cancels. 1 read is added to each unit sum before dividing. `near_floor` marks a group where a unit has fewer than 20 sense reads in some sample: there the ratio is noise. Figure: `unit_ratio.png`; per sample: `per_sample.tsv`.

## Per group

| cluster   | study     | protocol         | group                              |   log2_ratio_unstranded |   log2_ratio_sense |   shift |   A_antisense_% |   B_antisense_% |   A_sense_reads |   B_sense_reads | near_floor   |
|:----------|:----------|:-----------------|:-----------------------------------|------------------------:|-------------------:|--------:|----------------:|----------------:|----------------:|----------------:|:-------------|
| K2        | GSE281821 | paired-end, -s 2 | WT_KT2440tel                       |                    1.12 |               1.39 |    0.27 |           35.07 |           45.5  |             234 |             247 | False        |
| K2        | GSE281821 | paired-end, -s 2 | ppGpp0_mutant                      |                    1.47 |               2.29 |    0.82 |           41.4  |           66.3  |             226 |             127 | False        |
| K3        | GSE281821 | paired-end, -s 2 | WT_KT2440tel                       |                    0.95 |               1.31 |    0.36 |           39.77 |           48.13 |             143 |             165 | False        |
| K3        | GSE281821 | paired-end, -s 2 | ppGpp0_mutant                      |                    2.5  |               2.17 |   -0.33 |           78.63 |           66.1  |             144 |              92 | False        |
| K2        | GSE333645 | paired-end, -s 2 | Gluconate                          |                    1.21 |               4    |    2.79 |           24.8  |           88.85 |             916 |             158 | False        |
| K2        | GSE333645 | paired-end, -s 2 | RBDO                               |                    0.67 |               3.35 |    2.68 |           27.55 |           88.4  |             819 |             219 | False        |
| K2        | GSE333645 | paired-end, -s 2 | R3HB                               |                    1.44 |               4.13 |    2.69 |           23.35 |           87.8  |            1272 |             200 | False        |
| K3        | GSE333645 | paired-end, -s 2 | Gluconate                          |                    2.26 |               5.15 |    2.89 |           28.6  |           90.35 |             917 |              72 | False        |
| K3        | GSE333645 | paired-end, -s 2 | RBDO                               |                    1.87 |               4.77 |    2.89 |           38.35 |           91.1  |            1157 |             122 | False        |
| K3        | GSE333645 | paired-end, -s 2 | R3HB                               |                    2.1  |               5.9  |    3.8  |           26.9  |           93.95 |            1082 |              58 | False        |
| K2        | GSE149827 | paired-end, -s 2 | Evolved_glucose_M9                 |                    1.12 |               2.02 |    0.91 |           18.95 |           55.3  |             710 |             478 | False        |
| K2        | GSE149827 | paired-end, -s 2 | WT_glucose_M9_TEA_hydrogen_sulfate |                    1.14 |               2.04 |    0.91 |           24.05 |           58.2  |             401 |             267 | False        |
| K2        | GSE149827 | paired-end, -s 2 | WT_glucose_M9_external_reference   |                    0.86 |               1.82 |    0.96 |           26    |           60.78 |             492 |             386 | False        |
| K3        | GSE149827 | paired-end, -s 2 | Evolved_glucose_M9                 |                    2.37 |               1.53 |   -0.84 |           84.55 |           57.3  |             299 |             298 | False        |
| K3        | GSE149827 | paired-end, -s 2 | WT_glucose_M9_TEA_hydrogen_sulfate |                    1.45 |               2.06 |    0.61 |           53.9  |           62.7  |             302 |             207 | False        |
| K3        | GSE149827 | paired-end, -s 2 | WT_glucose_M9_external_reference   |                    0.81 |               1.95 |    1.14 |           30.05 |           66    |             313 |             232 | False        |
| K2        | GSE214391 | single-end, -s 2 | LB_control                         |                    2.15 |               2.9  |    0.74 |           20.25 |           52.35 |            3028 |            1118 | False        |
| K2        | GSE214391 | single-end, -s 2 | Selenite_1mM_1h                    |                    1.08 |               2.1  |    1.02 |           41.15 |           71    |            1030 |             661 | False        |
| K3        | GSE214391 | single-end, -s 2 | LB_control                         |                    1.72 |               1.53 |   -0.19 |           56.9  |           50.9  |             718 |             714 | False        |
| K3        | GSE214391 | single-end, -s 2 | Selenite_1mM_1h                    |                    3.57 |               2.68 |   -0.89 |           85.1  |           72.4  |            1028 |             461 | False        |
| K2        | GSE118554 | single-end, -s 2 | Citrate_sole_carbon                |                    0.66 |               1.58 |    0.93 |           39.83 |           68.37 |             181 |             170 | False        |
| K2        | GSE118554 | single-end, -s 2 | Glucose_sole_carbon_control        |                    0.08 |               0.81 |    0.73 |           42.7  |           65.33 |              62 |             116 | False        |
| K3        | GSE118554 | single-end, -s 2 | Citrate_sole_carbon                |                    2.22 |               2.72 |    0.51 |           64.33 |           74.9  |             214 |              93 | False        |
| K3        | GSE118554 | single-end, -s 2 | Glucose_sole_carbon_control        |                    1.94 |               2.87 |    0.93 |           48.07 |           73.17 |              81 |              34 | True         |
| K2        | GSE287362 | single-end, -s 1 | Liquid_M9_citrate_12h_control      |                    0.52 |               0.31 |   -0.21 |           58.5  |           51.7  |             120 |             266 | False        |
| K2        | GSE287362 | single-end, -s 1 | Liquid_M9_citrate_24h_control      |                    0.34 |              -0.05 |   -0.39 |           57.35 |           43.5  |              95 |             265 | False        |
| K2        | GSE287362 | single-end, -s 1 | Solid_surface_M9_citrate_12h       |                    0.34 |               0.21 |   -0.13 |           52.15 |           47.45 |             141 |             322 | False        |
| K2        | GSE287362 | single-end, -s 1 | Solid_surface_M9_citrate_24h       |                    0.51 |               0.69 |    0.17 |           49.05 |           55    |             192 |             314 | False        |
| K3        | GSE287362 | single-end, -s 1 | Liquid_M9_citrate_12h_control      |                    0.73 |               2.67 |    1.94 |           21.35 |           79.8  |             142 |              64 | False        |
| K3        | GSE287362 | single-end, -s 1 | Liquid_M9_citrate_24h_control      |                    1.23 |               3.09 |    1.85 |           15.75 |           76.9  |             156 |              52 | False        |
| K3        | GSE287362 | single-end, -s 1 | Solid_surface_M9_citrate_12h       |                    1.99 |               3.33 |    1.33 |           13.7  |           63.7  |             558 |             163 | False        |
| K3        | GSE287362 | single-end, -s 1 | Solid_surface_M9_citrate_24h       |                    3.1  |               4.93 |    1.83 |            7.5  |           73.95 |            1009 |             100 | False        |
| K2        | ALE       | paired-end, -s 2 | galETKM_A5                         |                    0.79 |               2.68 |    1.88 |           27.05 |           79.8  |             832 |             361 | False        |
| K2        | ALE       | paired-end, -s 2 | galETKM_A6                         |                    1.64 |               1.95 |    0.31 |            1.9  |           18.8  |           11373 |            8116 | False        |
| K2        | ALE       | paired-end, -s 2 | galETKM_A8                         |                    0.95 |               2.53 |    1.58 |           27.65 |           74.9  |             718 |             343 | False        |
| K2        | ALE       | paired-end, -s 2 | xylD_A1                            |                    0.91 |               2.3  |    1.39 |           34.65 |           72.6  |             700 |             388 | False        |
| K2        | ALE       | paired-end, -s 2 | xylD_A2                            |                    0.83 |               2.45 |    1.62 |           26.95 |           75.3  |             890 |             454 | False        |
| K2        | ALE       | paired-end, -s 2 | xylD_A3                            |                    0.79 |               2.5  |    1.71 |           28.55 |           77.55 |             619 |             300 | False        |
| K2        | ALE       | paired-end, -s 2 | xylD_A4                            |                    0.87 |               2.17 |    1.3  |           38.8  |           72.9  |             712 |             436 | False        |
| K3        | ALE       | paired-end, -s 2 | galETKM_A5                         |                    1.29 |               3.42 |    2.13 |           40.3  |           84.95 |             696 |             187 | False        |
| K3        | ALE       | paired-end, -s 2 | galETKM_A6                         |                    1.88 |               2.18 |    0.3  |            2.6  |           18.6  |            8778 |            5582 | False        |
| K3        | ALE       | paired-end, -s 2 | galETKM_A8                         |                    1.39 |               3.21 |    1.82 |           33.4  |           79.7  |             568 |             176 | False        |
| K3        | ALE       | paired-end, -s 2 | xylD_A1                            |                    0.95 |               2.54 |    1.58 |           35.95 |           77.35 |             518 |             250 | False        |
| K3        | ALE       | paired-end, -s 2 | xylD_A2                            |                    0.99 |               2.88 |    1.89 |           30.95 |           80.35 |             756 |             298 | False        |
| K3        | ALE       | paired-end, -s 2 | xylD_A3                            |                    1.12 |               3.21 |    2.09 |           33.55 |           83.2  |             652 |             204 | False        |
| K3        | ALE       | paired-end, -s 2 | xylD_A4                            |                    0.98 |               2.61 |    1.64 |           36.8  |           78.2  |             660 |             308 | False        |
| K2        | GSE322955 | paired-end, -s 2 | M9_glucose                         |                    0.61 |               1.05 |    0.44 |           52.9  |           61.9  |             193 |             250 | False        |
| K2        | GSE322955 | paired-end, -s 2 | M9_glucose_NaCl                    |                    0.39 |               0.69 |    0.3  |           52.85 |           59    |             240 |             378 | False        |
| K3        | GSE322955 | paired-end, -s 2 | M9_glucose                         |                    0.62 |               1.72 |    1.1  |           29.2  |           66.3  |             169 |             144 | False        |
| K3        | GSE322955 | paired-end, -s 2 | M9_glucose_NaCl                    |                    0.99 |               1.98 |    1    |           27    |           63.05 |             330 |             242 | False        |
| K2        | GSE85475  | single-end, -s 2 | NaCl_60min                         |                    0.41 |               1.07 |    0.66 |           20.77 |           49.73 |             542 |             710 | False        |
| K2        | GSE85475  | single-end, -s 2 | NaCl_7min                          |                    0.03 |               1.06 |    1.03 |           40.03 |           70.77 |             144 |             188 | False        |
| K2        | GSE85475  | single-end, -s 2 | WT_control_0min                    |                    0.69 |               1.95 |    1.26 |           47.57 |           78.13 |             160 |             112 | False        |
| K3        | GSE85475  | single-end, -s 2 | NaCl_60min                         |                    0.23 |              -0.4  |   -0.62 |           46.9  |           17.87 |             457 |            1740 | False        |
| K3        | GSE85475  | single-end, -s 2 | NaCl_7min                          |                    1.6  |               1.52 |   -0.08 |           56.9  |           53.27 |             162 |             169 | False        |
| K3        | GSE85475  | single-end, -s 2 | WT_control_0min                    |                    2.57 |               3.19 |    0.62 |           63.17 |           75.87 |             250 |              84 | False        |

## Condition minus control

The ratio above is an absolute level; what a contrast reports is the change in it. `delta` = condition group minus control group, so a positive value means unit A rises against unit B in that condition. `change` = sense delta minus unstranded delta: how much the reported effect moves when the strand is respected.

| cluster   | study     | contrast                                                               |   delta_unstranded |   delta_sense |   change | sign_flip   | near_floor   | cross_study   |
|:----------|:----------|:-----------------------------------------------------------------------|-------------------:|--------------:|---------:|:------------|:-------------|:--------------|
| K2        | GSE281821 | ppGpp0_mutant vs WT_KT2440tel                                          |               0.35 |          0.91 |     0.56 | False       | False        | False         |
| K2        | GSE333645 | RBDO vs Gluconate                                                      |              -0.54 |         -0.64 |    -0.1  | False       | False        | False         |
| K2        | GSE333645 | R3HB vs Gluconate                                                      |               0.23 |          0.13 |    -0.1  | False       | False        | False         |
| K2        | GSE149827 | Evolved_glucose_M9 vs WT_glucose_M9_external_reference                 |               0.26 |          0.21 |    -0.06 | False       | False        | False         |
| K2        | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate vs WT_glucose_M9_external_reference |               0.28 |          0.23 |    -0.06 | False       | False        | False         |
| K2        | GSE214391 | Selenite_1mM_1h vs LB_control                                          |              -1.08 |         -0.8  |     0.28 | False       | False        | False         |
| K2        | GSE118554 | Citrate_sole_carbon vs Glucose_sole_carbon_control                     |               0.57 |          0.77 |     0.2  | False       | False        | False         |
| K2        | GSE287362 | Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control          |              -0.17 |         -0.09 |     0.08 | False       | False        | False         |
| K2        | GSE287362 | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control          |               0.17 |          0.73 |     0.56 | False       | False        | False         |
| K2        | GSE85475  | NaCl_7min vs WT_control_0min                                           |              -0.66 |         -0.88 |    -0.23 | False       | False        | False         |
| K2        | GSE85475  | NaCl_60min vs WT_control_0min                                          |              -0.28 |         -0.88 |    -0.6  | False       | False        | False         |
| K2        | GSE322955 | M9_glucose_NaCl vs M9_glucose                                          |              -0.22 |         -0.36 |    -0.14 | False       | False        | False         |
| K2        | ALE       | galETKM_A6 vs WT_glucose_M9_external_reference [GSE149827]             |               0.78 |          0.13 |    -0.65 | False       | False        | True          |
| K2        | ALE       | galETKM_A6 vs galETKM_A5+galETKM_A8                                    |               0.77 |         -0.65 |    -1.42 | True        | False        | False         |
| K2        | ALE       | galETKM_A5+galETKM_A6+galETKM_A8 vs xylD_A1+xylD_A2+xylD_A3+xylD_A4    |               0.27 |          0.03 |    -0.25 | False       | False        | False         |
| K2        | ALE       | galETKM_A6 vs xylD_A1+xylD_A2+xylD_A3+xylD_A4                          |               0.79 |         -0.41 |    -1.19 | True        | False        | False         |
| K3        | GSE281821 | ppGpp0_mutant vs WT_KT2440tel                                          |               1.55 |          0.86 |    -0.69 | False       | False        | False         |
| K3        | GSE333645 | RBDO vs Gluconate                                                      |              -0.39 |         -0.38 |     0.01 | False       | False        | False         |
| K3        | GSE333645 | R3HB vs Gluconate                                                      |              -0.16 |          0.75 |     0.91 | True        | False        | False         |
| K3        | GSE149827 | Evolved_glucose_M9 vs WT_glucose_M9_external_reference                 |               1.56 |         -0.42 |    -1.98 | True        | False        | False         |
| K3        | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate vs WT_glucose_M9_external_reference |               0.64 |          0.11 |    -0.53 | False       | False        | False         |
| K3        | GSE214391 | Selenite_1mM_1h vs LB_control                                          |               1.85 |          1.15 |    -0.7  | False       | False        | False         |
| K3        | GSE118554 | Citrate_sole_carbon vs Glucose_sole_carbon_control                     |               0.27 |         -0.15 |    -0.42 | True        | True         | False         |
| K3        | GSE287362 | Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control          |               1.26 |          0.65 |    -0.61 | False       | False        | False         |
| K3        | GSE287362 | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control          |               1.86 |          1.84 |    -0.02 | False       | False        | False         |
| K3        | GSE85475  | NaCl_7min vs WT_control_0min                                           |              -0.97 |         -1.68 |    -0.71 | False       | False        | False         |
| K3        | GSE85475  | NaCl_60min vs WT_control_0min                                          |              -2.35 |         -3.59 |    -1.25 | False       | False        | False         |
| K3        | GSE322955 | M9_glucose_NaCl vs M9_glucose                                          |               0.36 |          0.26 |    -0.1  | False       | False        | False         |
| K3        | ALE       | galETKM_A6 vs WT_glucose_M9_external_reference [GSE149827]             |               1.07 |          0.23 |    -0.84 | False       | False        | True          |
| K3        | ALE       | galETKM_A6 vs galETKM_A5+galETKM_A8                                    |               0.55 |         -1.13 |    -1.68 | True        | False        | False         |
| K3        | ALE       | galETKM_A5+galETKM_A6+galETKM_A8 vs xylD_A1+xylD_A2+xylD_A3+xylD_A4    |               0.51 |          0.13 |    -0.38 | False       | False        | False         |
| K3        | ALE       | galETKM_A6 vs xylD_A1+xylD_A2+xylD_A3+xylD_A4                          |               0.87 |         -0.63 |    -1.5  | True        | False        | False         |

Sign flips (the effect points the other way once sense reads are used): 7 of 32 contrasts, 5 of them in K3. Median |change|: 0.54; largest: 1.98.

## Notes

- HNS_protein: no stranded call (-s 0); skipped.
- HNS_protein: group turA_pCAR1 or HNS_protein/WT_noplasmid not counted; contrast skipped.

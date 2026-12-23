# T7: two signals inside tssM3, in all six stranded datasets

Signal 1: plus-strand (tssM3-sense) read stack starting at 3,005,146 (GSE287362, solid surface). Signal 2: minus-strand (tssM3-antisense) peak at ~3,005.2-3,005.5 kb (GSE333645). Script: `pipeline/t7_signals.py` (definitions in its header). Depths are divided by each study's size factors: compare within a study, not between studies.

## Group means

`stack_ratio` = plus-strand depth over the 51-nt stack / just upstream; `stack_5p` = plus fragments with a 5′ end at 3,005,143-3,005,148. `as_ratio` = minus-strand depth inside the antisense RNA / its flanks; `as_5p`, `as_3p` = minus fragments with a 5′ end at 3,005,436-3,005,458 / a 3′ end at 3,005,226-236 or 3,005,266-276. NaN = that end is not observable with this protocol (single-end RF reads show 3′ ends only, single-end FR reads 5′ ends only).

| study     | protocol         | group                              |   stack_depth |   stack_up |   stack_ratio |   stack_5p |   as_body |   as_ratio |   as_5p |   as_3p |   PP_2628 |
|:----------|:-----------------|:-----------------------------------|--------------:|-----------:|--------------:|-----------:|----------:|-----------:|--------:|--------:|----------:|
| GSE281821 | paired-end, -s 2 | WT_KT2440tel                       |          9.43 |       8.31 |          1.17 |        0   |      5.08 |       2.61 |    4.33 |    3.33 |    513.87 |
| GSE281821 | paired-end, -s 2 | ppGpp0_mutant                      |          7.49 |       8.21 |          0.92 |        0   |      5.82 |       2.25 |    3    |    3.33 |   3076.98 |
| GSE333645 | paired-end, -s 2 | Gluconate                          |         56.25 |      49.29 |          1.22 |        3.5 |     72.49 |       4.13 |   52.5  |   24.5  |    576.9  |
| GSE333645 | paired-end, -s 2 | RBDO                               |         34.43 |      32.03 |          1.08 |        0   |     42.62 |       3.34 |   35.5  |   15    |   2066.15 |
| GSE333645 | paired-end, -s 2 | R3HB                               |         31.3  |      29.1  |          1.11 |        0   |     53.57 |       3.31 |   40.5  |   21    |    632.38 |
| GSE149827 | paired-end, -s 2 | Evolved_glucose_M9                 |         10.38 |      11.44 |          0.92 |        0   |      6.6  |       1.21 |    4    |    0.5  |   5987.92 |
| GSE149827 | paired-end, -s 2 | WT_glucose_M9_TEA_hydrogen_sulfate |         20.84 |      18.02 |          1.14 |        0   |     13.7  |       1.9  |    7.5  |    4    |   1471.01 |
| GSE149827 | paired-end, -s 2 | WT_glucose_M9_external_reference   |         17    |      15.85 |          1.07 |        0.5 |      9.31 |       1.77 |    7.25 |    2    |    394.17 |
| GSE214391 | single-end, -s 2 | LB_control                         |          5.54 |       8.19 |          0.76 |      nan   |      2.83 |       1.15 |  nan    |    7    |   3991.86 |
| GSE214391 | single-end, -s 2 | Selenite_1mM_1h                    |          5.47 |       9.58 |          0.63 |      nan   |      6.11 |       1.44 |  nan    |   24    |  19122.8  |
| GSE118554 | single-end, -s 2 | Citrate_sole_carbon                |          3.97 |       1.91 |          1.76 |      nan   |      3.65 |       1.83 |  nan    |    6    |   1125.44 |
| GSE118554 | single-end, -s 2 | Glucose_sole_carbon_control        |          4.36 |       3.06 |          1.53 |      nan   |      5.01 |       2.76 |  nan    |    3    |    387    |
| GSE287362 | single-end, -s 1 | Liquid_M9_citrate_12h_control      |          3.3  |       3.66 |          0.96 |        2   |      1.21 |       1.77 |    4.5  |  nan    |     99.89 |
| GSE287362 | single-end, -s 1 | Liquid_M9_citrate_24h_control      |         32.41 |       1.59 |         11.91 |       23.5 |      1.13 |       1.32 |    2    |  nan    |     85.5  |
| GSE287362 | single-end, -s 1 | Solid_surface_M9_citrate_12h       |        336.19 |       2.74 |         91.72 |      331.5 |      2.9  |       1.44 |    3.5  |  nan    |     74.98 |
| GSE287362 | single-end, -s 1 | Solid_surface_M9_citrate_24h       |        447.12 |       3.81 |         92.17 |      590   |      1.05 |       0.96 |    2.5  |  nan    |     84.64 |
| ALE       | paired-end, -s 2 | galETKM_A5                         |         33.47 |      37.83 |          0.89 |        0   |     34.97 |       2.17 |   26    |    7.5  |   1011.94 |
| ALE       | paired-end, -s 2 | galETKM_A6                         |        414.99 |     395.17 |          1.05 |        1   |     25.23 |       2.97 |   21    |    7    |    679.65 |
| ALE       | paired-end, -s 2 | galETKM_A8                         |         32.55 |      35.71 |          0.91 |        0   |     23.64 |       1.74 |   15    |    4    |    821.68 |
| ALE       | paired-end, -s 2 | xylD_A1                            |         31.11 |      30.64 |          1.01 |        0   |     38.4  |       1.91 |   25.5  |    4    |    775.88 |
| ALE       | paired-end, -s 2 | xylD_A2                            |         34.05 |      37.89 |          0.9  |        0   |     31.69 |       1.6  |   20    |    4    |    794.91 |
| ALE       | paired-end, -s 2 | xylD_A3                            |         39.7  |      41.23 |          0.96 |        0   |     33.76 |       1.6  |   19.5  |    0.5  |   1008.36 |
| ALE       | paired-end, -s 2 | xylD_A4                            |         32.71 |      31.77 |          1.03 |        0.5 |     24.75 |       1.59 |   17    |    3.5  |    943.23 |
| GSE322955 | paired-end, -s 2 | M9_glucose                         |          7.76 |       5.96 |          1.28 |        0   |      3    |       1.18 |    3    |    2    |    164.08 |
| GSE322955 | paired-end, -s 2 | M9_glucose_NaCl                    |         17.06 |      13.27 |          1.28 |        0   |     10.4  |       1.87 |    7    |    4.5  |    205.2  |
| GSE85475  | single-end, -s 2 | WT_control_0min                    |          3.54 |       4.02 |          0.95 |      nan   |      3.65 |       2.76 |  nan    |    1.67 |   1375.26 |
| GSE85475  | single-end, -s 2 | NaCl_7min                          |          4.41 |       1.86 |          2.5  |      nan   |      9.63 |       5.25 |  nan    |    6    |    693.04 |
| GSE85475  | single-end, -s 2 | NaCl_60min                         |         10.69 |       8.65 |          1.2  |      nan   |     10.55 |       1.96 |  nan    |    7.33 |    934.08 |
| GSE85475  | single-end, -s 2 | IP_7min                            |          4.65 |       3.35 |          1.54 |      nan   |      4.42 |       3.1  |  nan    |    3.33 |    766.5  |
| GSE85475  | single-end, -s 2 | IP_60min                           |          4.22 |       2.59 |          1.62 |      nan   |      2.6  |       1.65 |  nan    |    0.33 |    424.22 |
| GSE85475  | single-end, -s 2 | H2O2_7min                          |          5.28 |       6.01 |          0.95 |      nan   |      3.86 |       1.73 |  nan    |    2    |    781.72 |
| GSE85475  | single-end, -s 2 | H2O2_60min                         |          6.37 |       4.18 |          1.44 |      nan   |      3.54 |       2.53 |  nan    |    3.67 |    289.95 |

## Most common RNA ends (fragments, summed per group)

| study     | group                              | end   | window              |   fragments with an end in window | most common positions (count)                    |
|:----------|:-----------------------------------|:------|:--------------------|----------------------------------:|:-------------------------------------------------|
| GSE281821 | WT_KT2440tel                       | +5'   | 3,005,100-3,005,250 |                                18 | 3,005,155 (3), 3,005,113 (2), 3,005,150 (1)      |
| GSE281821 | WT_KT2440tel                       | -5'   | 3,005,400-3,005,500 |                                15 | 3,005,456 (4), 3,005,439 (2), 3,005,441 (1)      |
| GSE281821 | WT_KT2440tel                       | -3'   | 3,005,200-3,005,300 |                                11 | 3,005,232 (4), 3,005,270 (2), 3,005,272 (2)      |
| GSE281821 | ppGpp0_mutant                      | +5'   | 3,005,100-3,005,250 |                                14 | 3,005,204 (2), 3,005,232 (2), 3,005,154 (1)      |
| GSE281821 | ppGpp0_mutant                      | -5'   | 3,005,400-3,005,500 |                                10 | 3,005,439 (3), 3,005,457 (1), 3,005,449 (1)      |
| GSE281821 | ppGpp0_mutant                      | -3'   | 3,005,200-3,005,300 |                                11 | 3,005,270 (4), 3,005,232 (3), 3,005,272 (2)      |
| GSE333645 | Gluconate                          | +5'   | 3,005,100-3,005,250 |                                52 | 3,005,146 (7), 3,005,123 (6), 3,005,166 (6)      |
| GSE333645 | Gluconate                          | -5'   | 3,005,400-3,005,500 |                               116 | 3,005,453 (26), 3,005,438 (19), 3,005,451 (13)   |
| GSE333645 | Gluconate                          | -3'   | 3,005,200-3,005,300 |                                75 | 3,005,271 (21), 3,005,263 (6), 3,005,273 (6)     |
| GSE333645 | RBDO                               | +5'   | 3,005,100-3,005,250 |                                60 | 3,005,158 (4), 3,005,168 (4), 3,005,201 (4)      |
| GSE333645 | RBDO                               | -5'   | 3,005,400-3,005,500 |                                77 | 3,005,455 (12), 3,005,453 (11), 3,005,454 (11)   |
| GSE333645 | RBDO                               | -3'   | 3,005,200-3,005,300 |                                60 | 3,005,231 (9), 3,005,271 (6), 3,005,232 (6)      |
| GSE333645 | R3HB                               | +5'   | 3,005,100-3,005,250 |                                54 | 3,005,166 (8), 3,005,114 (5), 3,005,156 (5)      |
| GSE333645 | R3HB                               | -5'   | 3,005,400-3,005,500 |                                91 | 3,005,454 (15), 3,005,451 (14), 3,005,448 (11)   |
| GSE333645 | R3HB                               | -3'   | 3,005,200-3,005,300 |                                83 | 3,005,230 (19), 3,005,257 (7), 3,005,229 (6)     |
| GSE149827 | Evolved_glucose_M9                 | +5'   | 3,005,100-3,005,250 |                                20 | 3,005,233 (3), 3,005,237 (2), 3,005,121 (2)      |
| GSE149827 | Evolved_glucose_M9                 | -5'   | 3,005,400-3,005,500 |                                 9 | 3,005,438 (3), 3,005,451 (1), 3,005,443 (1)      |
| GSE149827 | Evolved_glucose_M9                 | -3'   | 3,005,200-3,005,300 |                                 1 | 3,005,271 (1)                                    |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | +5'   | 3,005,100-3,005,250 |                                22 | 3,005,233 (4), 3,005,155 (2), 3,005,249 (2)      |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | -5'   | 3,005,400-3,005,500 |                                19 | 3,005,438 (6), 3,005,443 (4), 3,005,451 (2)      |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | -3'   | 3,005,200-3,005,300 |                                 9 | 3,005,233 (6), 3,005,229 (1), 3,005,271 (1)      |
| GSE149827 | WT_glucose_M9_external_reference   | +5'   | 3,005,100-3,005,250 |                                33 | 3,005,208 (5), 3,005,140 (3), 3,005,159 (2)      |
| GSE149827 | WT_glucose_M9_external_reference   | -5'   | 3,005,400-3,005,500 |                                29 | 3,005,438 (9), 3,005,454 (4), 3,005,449 (3)      |
| GSE149827 | WT_glucose_M9_external_reference   | -3'   | 3,005,200-3,005,300 |                                12 | 3,005,233 (2), 3,005,232 (2), 3,005,225 (1)      |
| GSE214391 | LB_control                         | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE214391 | LB_control                         | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE214391 | LB_control                         | -3'   | 3,005,200-3,005,300 |                                24 | 3,005,233 (5), 3,005,222 (3), 3,005,229 (3)      |
| GSE214391 | Selenite_1mM_1h                    | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE214391 | Selenite_1mM_1h                    | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE214391 | Selenite_1mM_1h                    | -3'   | 3,005,200-3,005,300 |                                77 | 3,005,233 (13), 3,005,232 (7), 3,005,271 (7)     |
| GSE118554 | Citrate_sole_carbon                | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE118554 | Citrate_sole_carbon                | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE118554 | Citrate_sole_carbon                | -3'   | 3,005,200-3,005,300 |                                22 | 3,005,233 (8), 3,005,273 (5), 3,005,271 (2)      |
| GSE118554 | Glucose_sole_carbon_control        | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE118554 | Glucose_sole_carbon_control        | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE118554 | Glucose_sole_carbon_control        | -3'   | 3,005,200-3,005,300 |                                11 | 3,005,233 (5), 3,005,271 (3), 3,005,238 (1)      |
| GSE287362 | Liquid_M9_citrate_12h_control      | +5'   | 3,005,100-3,005,250 |                                10 | 3,005,123 (2), 3,005,144 (2), 3,005,146 (2)      |
| GSE287362 | Liquid_M9_citrate_12h_control      | -5'   | 3,005,400-3,005,500 |                                13 | 3,005,454 (4), 3,005,445 (2), 3,005,455 (2)      |
| GSE287362 | Liquid_M9_citrate_12h_control      | -3'   | 3,005,200-3,005,300 |                               nan | not observable                                   |
| GSE287362 | Liquid_M9_citrate_24h_control      | +5'   | 3,005,100-3,005,250 |                                60 | 3,005,146 (39), 3,005,144 (7), 3,005,245 (4)     |
| GSE287362 | Liquid_M9_citrate_24h_control      | -5'   | 3,005,400-3,005,500 |                                 6 | 3,005,429 (2), 3,005,451 (1), 3,005,454 (1)      |
| GSE287362 | Liquid_M9_citrate_24h_control      | -3'   | 3,005,200-3,005,300 |                               nan | not observable                                   |
| GSE287362 | Solid_surface_M9_citrate_12h       | +5'   | 3,005,100-3,005,250 |                               751 | 3,005,146 (524), 3,005,144 (104), 3,005,143 (29) |
| GSE287362 | Solid_surface_M9_citrate_12h       | -5'   | 3,005,400-3,005,500 |                                17 | 3,005,458 (6), 3,005,460 (3), 3,005,405 (2)      |
| GSE287362 | Solid_surface_M9_citrate_12h       | -3'   | 3,005,200-3,005,300 |                               nan | not observable                                   |
| GSE287362 | Solid_surface_M9_citrate_24h       | +5'   | 3,005,100-3,005,250 |                              1360 | 3,005,146 (957), 3,005,144 (170), 3,005,143 (47) |
| GSE287362 | Solid_surface_M9_citrate_24h       | -5'   | 3,005,400-3,005,500 |                                12 | 3,005,458 (3), 3,005,484 (2), 3,005,420 (1)      |
| GSE287362 | Solid_surface_M9_citrate_24h       | -3'   | 3,005,200-3,005,300 |                               nan | not observable                                   |
| ALE       | galETKM_A5                         | +5'   | 3,005,100-3,005,250 |                                21 | 3,005,243 (3), 3,005,166 (2), 3,005,136 (2)      |
| ALE       | galETKM_A5                         | -5'   | 3,005,400-3,005,500 |                                61 | 3,005,438 (19), 3,005,454 (7), 3,005,451 (5)     |
| ALE       | galETKM_A5                         | -3'   | 3,005,200-3,005,300 |                                24 | 3,005,271 (5), 3,005,220 (3), 3,005,233 (2)      |
| ALE       | galETKM_A6                         | +5'   | 3,005,100-3,005,250 |                               623 | 3,005,233 (45), 3,005,168 (42), 3,005,156 (29)   |
| ALE       | galETKM_A6                         | -5'   | 3,005,400-3,005,500 |                                42 | 3,005,438 (15), 3,005,451 (7), 3,005,449 (4)     |
| ALE       | galETKM_A6                         | -3'   | 3,005,200-3,005,300 |                                23 | 3,005,232 (5), 3,005,233 (5), 3,005,244 (3)      |
| ALE       | galETKM_A8                         | +5'   | 3,005,100-3,005,250 |                                34 | 3,005,223 (5), 3,005,205 (5), 3,005,233 (4)      |
| ALE       | galETKM_A8                         | -5'   | 3,005,400-3,005,500 |                                30 | 3,005,438 (8), 3,005,455 (5), 3,005,440 (4)      |
| ALE       | galETKM_A8                         | -3'   | 3,005,200-3,005,300 |                                14 | 3,005,213 (3), 3,005,232 (2), 3,005,269 (2)      |
| ALE       | xylD_A1                            | +5'   | 3,005,100-3,005,250 |                                22 | 3,005,168 (5), 3,005,137 (3), 3,005,241 (3)      |
| ALE       | xylD_A1                            | -5'   | 3,005,400-3,005,500 |                                55 | 3,005,438 (16), 3,005,437 (7), 3,005,455 (7)     |
| ALE       | xylD_A1                            | -3'   | 3,005,200-3,005,300 |                                26 | 3,005,213 (7), 3,005,205 (5), 3,005,273 (3)      |
| ALE       | xylD_A2                            | +5'   | 3,005,100-3,005,250 |                                23 | 3,005,196 (3), 3,005,233 (3), 3,005,173 (3)      |
| ALE       | xylD_A2                            | -5'   | 3,005,400-3,005,500 |                                46 | 3,005,438 (14), 3,005,454 (7), 3,005,437 (3)     |
| ALE       | xylD_A2                            | -3'   | 3,005,200-3,005,300 |                                16 | 3,005,220 (4), 3,005,214 (3), 3,005,231 (3)      |
| ALE       | xylD_A3                            | +5'   | 3,005,100-3,005,250 |                                20 | 3,005,156 (7), 3,005,119 (2), 3,005,138 (2)      |
| ALE       | xylD_A3                            | -5'   | 3,005,400-3,005,500 |                                40 | 3,005,438 (10), 3,005,451 (4), 3,005,454 (4)     |
| ALE       | xylD_A3                            | -3'   | 3,005,200-3,005,300 |                                 3 | 3,005,254 (2), 3,005,271 (1)                     |
| ALE       | xylD_A4                            | +5'   | 3,005,100-3,005,250 |                                31 | 3,005,102 (6), 3,005,155 (3), 3,005,205 (2)      |
| ALE       | xylD_A4                            | -5'   | 3,005,400-3,005,500 |                                36 | 3,005,453 (10), 3,005,437 (4), 3,005,438 (4)     |
| ALE       | xylD_A4                            | -3'   | 3,005,200-3,005,300 |                                18 | 3,005,230 (3), 3,005,257 (3), 3,005,279 (2)      |
| GSE322955 | M9_glucose                         | +5'   | 3,005,100-3,005,250 |                                11 | 3,005,164 (2), 3,005,114 (1), 3,005,117 (1)      |
| GSE322955 | M9_glucose                         | -5'   | 3,005,400-3,005,500 |                                 6 | 3,005,442 (1), 3,005,457 (1), 3,005,452 (1)      |
| GSE322955 | M9_glucose                         | -3'   | 3,005,200-3,005,300 |                                 7 | 3,005,261 (2), 3,005,230 (1), 3,005,271 (1)      |
| GSE322955 | M9_glucose_NaCl                    | +5'   | 3,005,100-3,005,250 |                                27 | 3,005,233 (3), 3,005,102 (3), 3,005,237 (2)      |
| GSE322955 | M9_glucose_NaCl                    | -5'   | 3,005,400-3,005,500 |                                15 | 3,005,437 (4), 3,005,438 (3), 3,005,454 (2)      |
| GSE322955 | M9_glucose_NaCl                    | -3'   | 3,005,200-3,005,300 |                                10 | 3,005,271 (3), 3,005,270 (2), 3,005,222 (1)      |
| GSE85475  | WT_control_0min                    | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | WT_control_0min                    | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | WT_control_0min                    | -3'   | 3,005,200-3,005,300 |                                13 | 3,005,265 (2), 3,005,214 (2), 3,005,233 (2)      |
| GSE85475  | NaCl_7min                          | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | NaCl_7min                          | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | NaCl_7min                          | -3'   | 3,005,200-3,005,300 |                                32 | 3,005,271 (10), 3,005,233 (5), 3,005,240 (2)     |
| GSE85475  | NaCl_60min                         | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | NaCl_60min                         | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | NaCl_60min                         | -3'   | 3,005,200-3,005,300 |                                44 | 3,005,233 (6), 3,005,271 (6), 3,005,273 (5)      |
| GSE85475  | IP_7min                            | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | IP_7min                            | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | IP_7min                            | -3'   | 3,005,200-3,005,300 |                                13 | 3,005,271 (4), 3,005,273 (4), 3,005,274 (2)      |
| GSE85475  | IP_60min                           | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | IP_60min                           | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | IP_60min                           | -3'   | 3,005,200-3,005,300 |                                 3 | 3,005,271 (1), 3,005,277 (1), 3,005,281 (1)      |
| GSE85475  | H2O2_7min                          | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | H2O2_7min                          | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | H2O2_7min                          | -3'   | 3,005,200-3,005,300 |                                10 | 3,005,271 (3), 3,005,278 (2), 3,005,233 (1)      |
| GSE85475  | H2O2_60min                         | +5'   | 3,005,100-3,005,250 |                               nan | not observable                                   |
| GSE85475  | H2O2_60min                         | -5'   | 3,005,400-3,005,500 |                               nan | not observable                                   |
| GSE85475  | H2O2_60min                         | -3'   | 3,005,200-3,005,300 |                                19 | 3,005,233 (5), 3,005,271 (3), 3,005,279 (3)      |

## Does the antisense RNA follow PP_2628 or the read-through level?

Spearman correlation across the samples of each study (descriptive; n is small).

| study     |   n samples |   Spearman as_body vs PP_2628 |   Spearman as_body vs as_right (read-through level) |
|:----------|------------:|------------------------------:|----------------------------------------------------:|
| GSE281821 |           6 |                          0.03 |                                               -0.14 |
| GSE333645 |           6 |                         -0.03 |                                               -0.09 |
| GSE149827 |           8 |                         -0.14 |                                               -0.14 |
| GSE214391 |           4 |                          0.8  |                                                0.2  |
| GSE118554 |           6 |                          0.26 |                                               -0.49 |
| GSE287362 |           8 |                         -0.14 |                                                0.06 |
| ALE       |          14 |                          0.23 |                                                0.28 |
| GSE322955 |           4 |                          0.8  |                                               -0.2  |
| GSE85475  |          21 |                          0.14 |                                                0.56 |

## Sequences

- Stack, plus strand 3,005,146-3,005,196 (5′→3′): `TGCCGGCCTTGGCCAGTGGTGTGATCGATGCCATGAACGCAGCACCACCTG`
- Antisense RNA, minus strand 3,005,455-3,005,230 (5′→3′): `TAGACCCGCTGTGGCAACGGCAATTTGCGCAGCGCCTGCTGCACTTCGCTGACCCGCTGGCGGTACTGCGGCAAATCGGTATCGGCATAGGCCAAGGCGTATTTCAGGTGCTGCATGAGGTCACGCTGCAACTGCCCCTGGCCAGGAAAGGCCCGTTGCCACTGACGGGCCATCCAGTCCTCGACCCATTCGGGCCGGCGGCTGTTGCGGTCCTCGATCATCCGGT`

Per sample: `per_sample.tsv`; ends: `ends.tsv`; figure: `profiles.png`. Interpretation: `NOTES.md`.

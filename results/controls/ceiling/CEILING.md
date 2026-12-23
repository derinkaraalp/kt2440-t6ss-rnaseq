# A level bound on how much of an unstranded signal can be antisense

`pipeline/antisense_ceiling.py`. The coverage-shape test works on tssM3 only; this one works on whole units, and uses level instead of shape.

**One scale for all three matrices.** For every set, each sample's reads per kb over the set are divided by that sample's `-s 0` library size and by its `-s 0` median detected gene's RPKM - the same two numbers for the `-s 0`, sense and antisense matrices alike. Dividing each matrix by its own median gene instead inflates the antisense level about tenfold (the median gene's antisense is about a tenth of its total) and makes the ceiling incomparable with the all-reads level it is supposed to bound. An earlier version of this file did exactly that; the numbers below are on the shared scale, where level_sense + level_antisense reproduces level_all.

In a stranded library the antisense part can be measured on its own. The highest value it reaches is the ceiling. An unstranded sample measures sense and antisense together: above that ceiling, antisense alone is not enough.

**Which samples set the ceiling.** Only those where the set is actually antisense-dominated (measured sense share <= 0.5). Otherwise a sample in which the locus is switched on sets the antisense-only ceiling with that sense signal's own strand leak - which is what happened for K3 and K2 unit B, where the ceiling came from ALE A6, 79-84 % sense. `ceiling_all_stranded` is the old, unfiltered value, for comparison.

`antisense_ceiling` is the raw antisense level. `net_ceiling` takes the protocol's strand leak out of it: a stranded library puts a few per cent of every sense read on the other strand, so a highly expressed sense locus shows an antisense signal that is not antisense transcription. The net figure subtracts f/(1-f) of the sense level, with f the sample's own genome-wide wrong-strand share; on the shared scale the two are in the same units, so the subtraction is correctly sized. f is an upper bound on the leak (real antisense is in it too), so the net ceiling is a lower bound.

## The ceiling, from the stranded samples

| set                                    |   n_stranded_samples |   n_in_ceiling_pool |   antisense_level_min |   antisense_level_median |   antisense_ceiling | ceiling_from          |   net_ceiling | net_ceiling_from      |   ceiling_all_stranded |   sense_level_max |   ceiling_second_highest |   ceiling_p95 |   n_within_10pct_of_ceiling |
|:---------------------------------------|---------------------:|--------------------:|----------------------:|-------------------------:|--------------------:|:----------------------|--------------:|:----------------------|-----------------------:|------------------:|-------------------------:|--------------:|----------------------------:|
| K1 (PP_3088-3110)                      |                   77 |                   0 |              nan      |                 nan      |            nan      | none                  |      nan      | none                  |                 0.3048 |           21.6503 |                 nan      |      nan      |                         nan |
| K2 unit A (PP_4071-4073)               |                   77 |                  17 |                0.1597 |                   0.2419 |              0.3493 | GSE322955 SRX32368486 |        0.3447 | GSE322955 SRX32368486 |                 0.3493 |            4.3097 |                   0.328  |        0.3323 |                           3 |
| K2 unit B (PP_4074-4085)               |                   77 |                  68 |                0.0816 |                   0.1626 |              0.3252 | GSE85475 SRX2012765   |        0.3091 | GSE85475 SRX2012765   |                 0.3252 |            1.1547 |                   0.2854 |        0.2769 |                           1 |
| K3 unit A (PP_2625-2627)               |                   77 |                  26 |                0.1857 |                   0.4231 |              1.3485 | GSE214391 SRX17737871 |        1.3099 | GSE214391 SRX17737872 |                 1.3485 |            3.3573 |                   1.345  |        1.2257 |                           2 |
| K3 unit A without tssM3 (PP_2625-2626) |                   77 |                   2 |                0.0297 |                   0.0607 |              0.0916 | GSE287362 SRX27388803 |        0.0841 | GSE287362 SRX27388803 |                 0.0916 |            3.4302 |                   0.0297 |        0.0885 |                           1 |
| K3 unit B (PP_2610-2624)               |                   77 |                  68 |                0.0706 |                   0.1026 |              0.1853 | GSE322955 SRX32368487 |        0.1814 | GSE322955 SRX32368487 |                 0.1853 |            0.8347 |                   0.1845 |        0.1593 |                           2 |
| K3 unit B body (PP_2610-2622)          |                   77 |                  72 |                0.0562 |                   0.1092 |              0.1991 | GSE322955 SRX32368487 |        0.196  | GSE322955 SRX32368487 |                 0.1991 |            0.7694 |                   0.1912 |        0.1682 |                           2 |
| tssB2 (PP_4074)                        |                   77 |                  46 |                0.0308 |                   0.1117 |              0.3357 | GSE287362 SRX27388800 |        0.314  | GSE287362 SRX27388800 |                 0.3357 |            4.7343 |                   0.2986 |        0.2423 |                           1 |
| tssB3 (PP_2624)                        |                   77 |                  34 |                0.0122 |                   0.0448 |              0.1793 | GSE287362 SRX27388803 |        0.1669 | GSE287362 SRX27388803 |                 0.1793 |            2.6147 |                   0.0969 |        0.0825 |                           1 |
| tssM3 (PP_2627)                        |                   77 |                  30 |                0.288  |                   0.6796 |              2.1243 | GSE214391 SRX17737871 |        2.0736 | GSE214391 SRX17737872 |                 2.1243 |            3.3147 |                   2.1235 |        1.7851 |                           2 |

## Does the rule hold where the answer is known?

Stranded samples, split by whether their all-reads level clears their set's ceiling, against the sense share measured from the strand:

| clears_ceiling   |   count |   min |   median |   max |
|:-----------------|--------:|------:|---------:|------:|
| False            |     586 | 0     |    0.476 |     1 |
| True             |     176 | 0.132 |    0.704 |     1 |

Across all 762 stranded sample-set pairs, the margin above the ceiling (log2 of level_all / ceiling) and the measured sense share correlate at Spearman +0.19.

**Where the clears come from.** A rule that only ever fires at K1, the one cluster that is constitutively on, would say nothing about the silent clusters it is being applied to. Pairs clearing their ceiling, by set:

| set                                    |   clears |   pairs |
|:---------------------------------------|---------:|--------:|
| K1 (PP_3088-3110)                      |        0 |      77 |
| K2 unit A (PP_4071-4073)               |       62 |      77 |
| K2 unit B (PP_4074-4085)               |       20 |      77 |
| K3 unit A (PP_2625-2627)               |        5 |      77 |
| K3 unit A without tssM3 (PP_2625-2626) |       28 |      77 |
| K3 unit B (PP_2610-2624)               |       13 |      77 |
| K3 unit B body (PP_2610-2622)          |       12 |      77 |
| tssB2 (PP_4074)                        |       16 |      77 |
| tssB3 (PP_2624)                        |       15 |      77 |
| tssM3 (PP_2627)                        |        5 |      77 |

**How it behaves against the measured sense share.** Each stranded pair binned by its own sense share, and how often it clears:

| sense_band   |   clears |   pairs |   share_clearing |
|:-------------|---------:|--------:|-----------------:|
| < 0.5        |       53 |     363 |            0.146 |
| 0.5 - 0.8    |       72 |     213 |            0.338 |
| > 0.8        |       51 |     186 |            0.274 |

The bottom band is the important one. Clearing the ceiling implies only that SOME sense is present: all = sense + antisense exceeding max(antisense) never implies that the sense part dominates, and pairs below 0.5 sense do clear. So this test can say 'not antisense alone'; it cannot say 'this rise is sense'.

**Not circular.** Rebuilding the ceiling from the other studies each time (leave-one-study-out) changes 3 of 685 verdicts.

## The unstranded study, placed against it

| study       | group          | set                                    |   level_all |   antisense_ceiling |   x_ceiling |   net_ceiling |   x_net_ceiling |   n |
|:------------|:---------------|:---------------------------------------|------------:|--------------------:|------------:|--------------:|----------------:|----:|
| HNS_protein | WT_noplasmid   | K1 (PP_3088-3110)                      |       0.775 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | WT_noplasmid   | K2 unit A (PP_4071-4073)               |       0.407 |               0.349 |       1.165 |         0.345 |           1.18  |   2 |
| HNS_protein | WT_noplasmid   | K2 unit B (PP_4074-4085)               |       0.189 |               0.325 |       0.585 |         0.309 |           0.61  |   2 |
| HNS_protein | WT_noplasmid   | K3 unit A (PP_2625-2627)               |       1.302 |               1.348 |       0.965 |         1.31  |           0.995 |   2 |
| HNS_protein | WT_noplasmid   | K3 unit A without tssM3 (PP_2625-2626) |       0.111 |               0.092 |       1.215 |         0.084 |           1.325 |   2 |
| HNS_protein | WT_noplasmid   | K3 unit B (PP_2610-2624)               |       0.125 |               0.185 |       0.675 |         0.181 |           0.685 |   2 |
| HNS_protein | WT_noplasmid   | K3 unit B body (PP_2610-2622)          |       0.13  |               0.199 |       0.65  |         0.196 |           0.66  |   2 |
| HNS_protein | WT_noplasmid   | tssB2 (PP_4074)                        |       0.138 |               0.336 |       0.41  |         0.314 |           0.44  |   2 |
| HNS_protein | WT_noplasmid   | tssB3 (PP_2624)                        |       0.148 |               0.179 |       0.825 |         0.167 |           0.885 |   2 |
| HNS_protein | WT_noplasmid   | tssM3 (PP_2627)                        |       1.998 |               2.124 |       0.94  |         2.074 |           0.96  |   2 |
| HNS_protein | WT_pCAR1       | K1 (PP_3088-3110)                      |       0.905 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | WT_pCAR1       | K2 unit A (PP_4071-4073)               |       0.414 |               0.349 |       1.185 |         0.345 |           1.2   |   2 |
| HNS_protein | WT_pCAR1       | K2 unit B (PP_4074-4085)               |       0.262 |               0.325 |       0.805 |         0.309 |           0.85  |   2 |
| HNS_protein | WT_pCAR1       | K3 unit A (PP_2625-2627)               |       1.998 |               1.348 |       1.485 |         1.31  |           1.525 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit A without tssM3 (PP_2625-2626) |       0.658 |               0.092 |       7.185 |         0.084 |           7.825 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit B (PP_2610-2624)               |       0.193 |               0.185 |       1.045 |         0.181 |           1.065 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit B body (PP_2610-2622)          |       0.189 |               0.199 |       0.95  |         0.196 |           0.965 |   2 |
| HNS_protein | WT_pCAR1       | tssB2 (PP_4074)                        |       0.2   |               0.336 |       0.6   |         0.314 |           0.635 |   2 |
| HNS_protein | WT_pCAR1       | tssB3 (PP_2624)                        |       0.241 |               0.179 |       1.35  |         0.167 |           1.445 |   2 |
| HNS_protein | WT_pCAR1       | tssM3 (PP_2627)                        |       2.78  |               2.124 |       1.305 |         2.074 |           1.345 |   2 |
| HNS_protein | turA_noplasmid | K1 (PP_3088-3110)                      |       1.308 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | turA_noplasmid | K2 unit A (PP_4071-4073)               |       0.441 |               0.349 |       1.265 |         0.345 |           1.28  |   2 |
| HNS_protein | turA_noplasmid | K2 unit B (PP_4074-4085)               |       0.181 |               0.325 |       0.555 |         0.309 |           0.585 |   2 |
| HNS_protein | turA_noplasmid | K3 unit A (PP_2625-2627)               |       1.394 |               1.348 |       1.035 |         1.31  |           1.065 |   2 |
| HNS_protein | turA_noplasmid | K3 unit A without tssM3 (PP_2625-2626) |       0.23  |               0.092 |       2.51  |         0.084 |           2.735 |   2 |
| HNS_protein | turA_noplasmid | K3 unit B (PP_2610-2624)               |       0.13  |               0.185 |       0.7   |         0.181 |           0.715 |   2 |
| HNS_protein | turA_noplasmid | K3 unit B body (PP_2610-2622)          |       0.129 |               0.199 |       0.65  |         0.196 |           0.655 |   2 |
| HNS_protein | turA_noplasmid | tssB2 (PP_4074)                        |       0.158 |               0.336 |       0.475 |         0.314 |           0.505 |   2 |
| HNS_protein | turA_noplasmid | tssB3 (PP_2624)                        |       0.224 |               0.179 |       1.255 |         0.167 |           1.345 |   2 |
| HNS_protein | turA_noplasmid | tssM3 (PP_2627)                        |       2.073 |               2.124 |       0.975 |         2.074 |           1     |   2 |
| HNS_protein | turA_pCAR1     | K1 (PP_3088-3110)                      |       1.075 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | turA_pCAR1     | K2 unit A (PP_4071-4073)               |       0.602 |               0.349 |       1.725 |         0.345 |           1.75  |   2 |
| HNS_protein | turA_pCAR1     | K2 unit B (PP_4074-4085)               |       0.392 |               0.325 |       1.205 |         0.309 |           1.265 |   2 |
| HNS_protein | turA_pCAR1     | K3 unit A (PP_2625-2627)               |       2.45  |               1.348 |       1.82  |         1.31  |           1.87  |   2 |
| HNS_protein | turA_pCAR1     | K3 unit A without tssM3 (PP_2625-2626) |       1.081 |               0.092 |      11.805 |         0.084 |          12.86  |   2 |
| HNS_protein | turA_pCAR1     | K3 unit B (PP_2610-2624)               |       0.338 |               0.185 |       1.825 |         0.181 |           1.865 |   2 |
| HNS_protein | turA_pCAR1     | K3 unit B body (PP_2610-2622)          |       0.331 |               0.199 |       1.66  |         0.196 |           1.69  |   2 |
| HNS_protein | turA_pCAR1     | tssB2 (PP_4074)                        |       0.325 |               0.336 |       0.965 |         0.314 |           1.035 |   2 |
| HNS_protein | turA_pCAR1     | tssB3 (PP_2624)                        |       0.5   |               0.179 |       2.79  |         0.167 |           2.995 |   2 |
| HNS_protein | turA_pCAR1     | tssM3 (PP_2627)                        |       3.249 |               2.124 |       1.53  |         2.074 |           1.565 |   2 |

`x_ceiling` above 1 means the all-reads level is higher than antisense alone has ever reached for that set, so part of it has to be sense. Below 1 the test says nothing: antisense would suffice, it does not follow that it is antisense.

## Where each cluster actually sits, per group

The same unit, sense reads only, as a multiple of that sample's median gene. This is a level, not a fold change: it says whether a cluster is on at all, which a log2FC cannot.

|                                                     |   K1 (PP_3088-3110) |   K2 unit A (PP_4071-4073) |   K2 unit B (PP_4074-4085) |   K3 unit A (PP_2625-2627) |   K3 unit A without tssM3 (PP_2625-2626) |   K3 unit B (PP_2610-2624) |   K3 unit B body (PP_2610-2622) |   tssB2 (PP_4074) |   tssB3 (PP_2624) |   tssM3 (PP_2627) |
|:----------------------------------------------------|--------------------:|---------------------------:|---------------------------:|---------------------------:|-----------------------------------------:|---------------------------:|--------------------------------:|------------------:|------------------:|------------------:|
| ('ALE', 'galETKM_A5')                               |               1.518 |                      0.291 |                      0.046 |                      0.242 |                                    0.051 |                      0.023 |                           0.023 |             0.034 |             0.015 |             0.354 |
| ('ALE', 'galETKM_A6')                               |               4.634 |                      4.167 |                      1.082 |                      3.21  |                                    3.343 |                      0.708 |                           0.583 |             4.34  |             1.564 |             3.133 |
| ('ALE', 'galETKM_A8')                               |               1.27  |                      0.311 |                      0.054 |                      0.245 |                                    0.062 |                      0.026 |                           0.028 |             0.072 |             0.017 |             0.352 |
| ('ALE', 'xylD_A1')                                  |               2.715 |                      0.254 |                      0.052 |                      0.184 |                                    0.058 |                      0.032 |                           0.031 |             0.031 |             0.013 |             0.257 |
| ('ALE', 'xylD_A2')                                  |               1.879 |                      0.273 |                      0.05  |                      0.234 |                                    0.059 |                      0.032 |                           0.033 |             0.025 |             0.011 |             0.336 |
| ('ALE', 'xylD_A3')                                  |               1.261 |                      0.257 |                      0.045 |                      0.269 |                                    0.069 |                      0.029 |                           0.03  |             0.019 |             0.009 |             0.386 |
| ('ALE', 'xylD_A4')                                  |               1.865 |                      0.226 |                      0.05  |                      0.207 |                                    0.075 |                      0.034 |                           0.034 |             0.038 |             0.028 |             0.283 |
| ('GSE118554', 'Citrate_sole_carbon')                |               1.801 |                      0.232 |                      0.078 |                      0.275 |                                    0.061 |                      0.042 |                           0.038 |             0.051 |             0.076 |             0.4   |
| ('GSE118554', 'Glucose_sole_carbon_control')        |               2.422 |                      0.172 |                      0.104 |                      0.251 |                                    0.058 |                      0.033 |                           0.034 |             0.019 |             0.018 |             0.364 |
| ('GSE149827', 'Evolved_glucose_M9')                 |               3.443 |                      0.375 |                      0.092 |                      0.158 |                                    0.069 |                      0.055 |                           0.052 |             0.354 |             0.063 |             0.21  |
| ('GSE149827', 'WT_glucose_M9_TEA_hydrogen_sulfate') |               3.239 |                      0.266 |                      0.065 |                      0.2   |                                    0.042 |                      0.048 |                           0.046 |             0.117 |             0.046 |             0.292 |
| ('GSE149827', 'WT_glucose_M9_external_reference')   |               2.236 |                      0.283 |                      0.08  |                      0.181 |                                    0.07  |                      0.047 |                           0.047 |             0.105 |             0.047 |             0.246 |
| ('GSE214391', 'LB_control')                         |               1.766 |                      0.948 |                      0.127 |                      0.224 |                                    0.117 |                      0.078 |                           0.061 |             0.514 |             0.29  |             0.287 |
| ('GSE214391', 'Selenite_1mM_1h')                    |               0.948 |                      0.237 |                      0.055 |                      0.236 |                                    0.06  |                      0.037 |                           0.034 |             0.068 |             0.089 |             0.34  |
| ('GSE281821', 'WT_KT2440tel')                       |               3.895 |                      0.235 |                      0.09  |                      0.143 |                                    0.058 |                      0.058 |                           0.05  |             0.118 |             0.094 |             0.192 |
| ('GSE281821', 'ppGpp0_mutant')                      |               2.55  |                      0.275 |                      0.056 |                      0.173 |                                    0.059 |                      0.038 |                           0.031 |             0.171 |             0.115 |             0.24  |
| ('GSE287362', 'Liquid_M9_citrate_12h_control')      |               2.876 |                      0.219 |                      0.18  |                      0.263 |                                    0.064 |                      0.04  |                           0.04  |             0.057 |             0.021 |             0.379 |
| ('GSE287362', 'Liquid_M9_citrate_24h_control')      |               1.121 |                      0.231 |                      0.243 |                      0.379 |                                    0.058 |                      0.044 |                           0.043 |             0.053 |             0.012 |             0.566 |
| ('GSE287362', 'Solid_surface_M9_citrate_12h')       |               1.98  |                      0.216 |                      0.194 |                      0.839 |                                    0.03  |                      0.108 |                           0.11  |             0.147 |             0.045 |             1.311 |
| ('GSE287362', 'Solid_surface_M9_citrate_24h')       |               1.799 |                      0.208 |                      0.129 |                      1.154 |                                    0.031 |                      0.037 |                           0.04  |             0.052 |             0.01  |             1.81  |
| ('GSE322955', 'M9_glucose')                         |               2.443 |                      0.214 |                      0.104 |                      0.188 |                                    0.077 |                      0.057 |                           0.06  |             0.119 |             0.009 |             0.253 |
| ('GSE322955', 'M9_glucose_NaCl')                    |               2.431 |                      0.295 |                      0.187 |                      0.407 |                                    0.123 |                      0.103 |                           0.078 |             0.575 |             0.477 |             0.572 |
| ('GSE333645', 'Gluconate')                          |               2.82  |                      0.295 |                      0.018 |                      0.293 |                                    0.084 |                      0.008 |                           0.009 |             0.021 |             0.008 |             0.415 |
| ('GSE333645', 'R3HB')                               |               2.991 |                      0.332 |                      0.019 |                      0.281 |                                    0.085 |                      0.005 |                           0.005 |             0.013 |             0.009 |             0.395 |
| ('GSE333645', 'RBDO')                               |               2.44  |                      0.192 |                      0.019 |                      0.271 |                                    0.106 |                      0.01  |                           0.01  |             0.014 |             0.023 |             0.366 |
| ('GSE85475', 'H2O2_60min')                          |               1.195 |                      0.236 |                      0.063 |                      0.408 |                                    0.049 |                      0.04  |                           0.041 |             0.002 |             0.014 |             0.619 |
| ('GSE85475', 'H2O2_7min')                           |               2.504 |                      0.346 |                      0.16  |                      0.399 |                                    0.068 |                      0.043 |                           0.044 |             0.074 |             0.036 |             0.592 |
| ('GSE85475', 'IP_60min')                            |               3.389 |                      0.204 |                      0.084 |                      0.261 |                                    0.069 |                      0.046 |                           0.049 |             0.02  |             0.01  |             0.374 |
| ('GSE85475', 'IP_7min')                             |               3.388 |                      0.209 |                      0.062 |                      0.245 |                                    0.041 |                      0.037 |                           0.039 |             0.012 |             0.01  |             0.365 |
| ('GSE85475', 'NaCl_60min')                          |              19.023 |                      0.613 |                      0.295 |                      0.517 |                                    0.318 |                      0.689 |                           0.619 |             0.373 |             1.959 |             0.634 |
| ('GSE85475', 'NaCl_7min')                           |               2.821 |                      0.214 |                      0.102 |                      0.243 |                                    0.059 |                      0.086 |                           0.06  |             0.344 |             1.044 |             0.35  |
| ('GSE85475', 'WT_control_0min')                     |               2.873 |                      0.173 |                      0.045 |                      0.282 |                                    0.062 |                      0.03  |                           0.031 |             0.024 |             0.038 |             0.41  |

And the measured sense share of the same sets:

|                                                     |   K1 (PP_3088-3110) |   K2 unit A (PP_4071-4073) |   K2 unit B (PP_4074-4085) |   K3 unit A (PP_2625-2627) |   K3 unit A without tssM3 (PP_2625-2626) |   K3 unit B (PP_2610-2624) |   K3 unit B body (PP_2610-2622) |   tssB2 (PP_4074) |   tssB3 (PP_2624) |   tssM3 (PP_2627) |
|:----------------------------------------------------|--------------------:|---------------------------:|---------------------------:|---------------------------:|-----------------------------------------:|---------------------------:|--------------------------------:|------------------:|------------------:|------------------:|
| ('ALE', 'galETKM_A5')                               |               0.94  |                      0.729 |                      0.202 |                      0.597 |                                    0.701 |                      0.15  |                           0.143 |             0.171 |             0.233 |             0.59  |
| ('ALE', 'galETKM_A6')                               |               0.98  |                      0.981 |                      0.812 |                      0.974 |                                    0.995 |                      0.814 |                           0.769 |             0.943 |             0.974 |             0.961 |
| ('ALE', 'galETKM_A8')                               |               0.936 |                      0.724 |                      0.251 |                      0.666 |                                    0.741 |                      0.203 |                           0.2   |             0.264 |             0.292 |             0.658 |
| ('ALE', 'xylD_A1')                                  |               0.968 |                      0.654 |                      0.274 |                      0.64  |                                    0.756 |                      0.226 |                           0.212 |             0.173 |             0.344 |             0.628 |
| ('ALE', 'xylD_A2')                                  |               0.949 |                      0.73  |                      0.247 |                      0.69  |                                    0.806 |                      0.196 |                           0.189 |             0.138 |             0.238 |             0.68  |
| ('ALE', 'xylD_A3')                                  |               0.924 |                      0.715 |                      0.224 |                      0.665 |                                    0.735 |                      0.168 |                           0.162 |             0.149 |             0.143 |             0.658 |
| ('ALE', 'xylD_A4')                                  |               0.95  |                      0.612 |                      0.271 |                      0.632 |                                    0.806 |                      0.218 |                           0.206 |             0.256 |             0.315 |             0.612 |
| ('GSE118554', 'Citrate_sole_carbon')                |               0.95  |                      0.602 |                      0.316 |                      0.357 |                                    0.762 |                      0.251 |                           0.219 |             0.371 |             0.595 |             0.341 |
| ('GSE118554', 'Glucose_sole_carbon_control')        |               0.933 |                      0.573 |                      0.347 |                      0.519 |                                    0.779 |                      0.268 |                           0.253 |             0.188 |             0.25  |             0.504 |
| ('GSE149827', 'Evolved_glucose_M9')                 |               0.98  |                      0.811 |                      0.447 |                      0.155 |                                    0.923 |                      0.427 |                           0.396 |             0.791 |             0.75  |             0.134 |
| ('GSE149827', 'WT_glucose_M9_TEA_hydrogen_sulfate') |               0.969 |                      0.759 |                      0.418 |                      0.461 |                                    0.783 |                      0.373 |                           0.342 |             0.475 |             0.833 |             0.446 |
| ('GSE149827', 'WT_glucose_M9_external_reference')   |               0.969 |                      0.74  |                      0.392 |                      0.7   |                                    0.853 |                      0.34  |                           0.323 |             0.317 |             0.866 |             0.678 |
| ('GSE214391', 'LB_control')                         |               0.856 |                      0.798 |                      0.476 |                      0.431 |                                    0.77  |                      0.491 |                           0.424 |             0.724 |             0.776 |             0.39  |
| ('GSE214391', 'Selenite_1mM_1h')                    |               0.841 |                      0.588 |                      0.29  |                      0.149 |                                    0.788 |                      0.276 |                           0.252 |             0.45  |             0.679 |             0.138 |
| ('GSE281821', 'WT_KT2440tel')                       |               0.984 |                      0.649 |                      0.545 |                      0.602 |                                    0.878 |                      0.519 |                           0.458 |             0.679 |             0.967 |             0.57  |
| ('GSE281821', 'ppGpp0_mutant')                      |               0.972 |                      0.586 |                      0.337 |                      0.214 |                                    0.903 |                      0.339 |                           0.275 |             0.869 |             0.958 |             0.192 |
| ('GSE287362', 'Liquid_M9_citrate_12h_control')      |               0.934 |                      0.415 |                      0.483 |                      0.787 |                                    0.635 |                      0.202 |                           0.195 |             0.194 |             0.75  |             0.807 |
| ('GSE287362', 'Liquid_M9_citrate_24h_control')      |               0.866 |                      0.427 |                      0.565 |                      0.842 |                                    0.766 |                      0.231 |                           0.231 |             0.288 |             1     |             0.852 |
| ('GSE287362', 'Solid_surface_M9_citrate_12h')       |               0.912 |                      0.478 |                      0.525 |                      0.863 |                                    0.482 |                      0.363 |                           0.354 |             0.386 |             0.611 |             0.879 |
| ('GSE287362', 'Solid_surface_M9_citrate_24h')       |               0.92  |                      0.51  |                      0.45  |                      0.925 |                                    0.539 |                      0.261 |                           0.26  |             0.409 |             0.286 |             0.932 |
| ('GSE322955', 'M9_glucose')                         |               0.972 |                      0.471 |                      0.381 |                      0.708 |                                    0.809 |                      0.337 |                           0.329 |             0.583 |             0.25  |             0.693 |
| ('GSE322955', 'M9_glucose_NaCl')                    |               0.947 |                      0.471 |                      0.41  |                      0.73  |                                    0.867 |                      0.369 |                           0.293 |             0.855 |             0.956 |             0.716 |
| ('GSE333645', 'Gluconate')                          |               0.966 |                      0.752 |                      0.112 |                      0.714 |                                    0.833 |                      0.097 |                           0.096 |             0.188 |             0.163 |             0.702 |
| ('GSE333645', 'R3HB')                               |               0.968 |                      0.767 |                      0.122 |                      0.731 |                                    0.93  |                      0.06  |                           0.055 |             0.104 |             0.136 |             0.712 |
| ('GSE333645', 'RBDO')                               |               0.957 |                      0.725 |                      0.116 |                      0.617 |                                    0.901 |                      0.089 |                           0.082 |             0.117 |             0.408 |             0.586 |
| ('GSE85475', 'H2O2_60min')                          |               0.939 |                      0.498 |                      0.221 |                      0.724 |                                    0.718 |                      0.27  |                           0.261 |             0.016 |             0.317 |             0.725 |
| ('GSE85475', 'H2O2_7min')                           |               0.951 |                      0.611 |                      0.353 |                      0.471 |                                    0.75  |                      0.233 |                           0.227 |             0.296 |             0.414 |             0.461 |
| ('GSE85475', 'IP_60min')                            |               0.971 |                      0.552 |                      0.263 |                      0.597 |                                    0.833 |                      0.285 |                           0.273 |             0.25  |             1     |             0.581 |
| ('GSE85475', 'IP_7min')                             |               0.976 |                      0.519 |                      0.251 |                      0.419 |                                    0.768 |                      0.304 |                           0.299 |             0.667 |             0.194 |             0.408 |
| ('GSE85475', 'NaCl_60min')                          |               0.989 |                      0.792 |                      0.503 |                      0.531 |                                    0.95  |                      0.822 |                           0.792 |             0.752 |             0.963 |             0.47  |
| ('GSE85475', 'NaCl_7min')                           |               0.967 |                      0.6   |                      0.293 |                      0.431 |                                    0.831 |                      0.467 |                           0.354 |             0.882 |             0.978 |             0.411 |
| ('GSE85475', 'WT_control_0min')                     |               0.977 |                      0.524 |                      0.219 |                      0.368 |                                    0.793 |                      0.241 |                           0.232 |             0.56  |             0.767 |             0.35  |

## What this does not do

- It is an argument from the highest value observed, not a bound from first principles. A library whose antisense exceeded everything in these studies would break it.

- `-s 0` is not exactly sense + antisense: a fragment that overlaps two genes on opposite strands is ambiguous and is dropped at `-s 0` but counted at `-s 1`/`-s 2`. Within a unit the genes are tandem, so this bites mainly at unit edges.

- The ceiling is set by whichever stranded sample happens to be highest, so it moves when studies are added. `per_set.tsv` names the sample it came from.

- Samples whose own wrong-strand share is above 0.25 are left out of the ceiling, because their antisense level cannot be read: none.

- Clearing the ceiling bounds the antisense explanation; it does not establish that the signal is mostly sense. See the band table above.

Tables: `per_sample.tsv`, `per_set.tsv`.

Figure: `levels.png`.

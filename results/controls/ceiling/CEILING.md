# A level bound on how much of an unstranded signal can be antisense

`pipeline/antisense_ceiling.py`. The coverage-shape test works on tssM3 only; this one works on whole units, and uses level instead of shape.

**One scale for all three matrices.** For every set, each sample's reads per kb over the set are divided by that sample's `-s 0` library size and by its `-s 0` median detected gene's RPKM - the same two numbers for the `-s 0`, sense and antisense matrices alike. Dividing each matrix by its own median gene instead inflates the antisense level about tenfold (the median gene's antisense is about a tenth of its total) and makes the ceiling incomparable with the all-reads level it is supposed to bound. An earlier version of this file did exactly that; the numbers below are on the shared scale, where level_sense + level_antisense reproduces level_all.

In a stranded library the antisense part can be measured on its own. The highest value it reaches is the ceiling. An unstranded sample measures sense and antisense together: above that ceiling, antisense alone is not enough.

**Which samples set the ceiling.** Only those where the set is actually antisense-dominated (measured sense share <= 0.5). Otherwise a sample in which the locus is switched on sets the antisense-only ceiling with that sense signal's own strand leak - which is what happened for K3 and K2 unit B, where the ceiling came from ALE A6, 79-84 % sense. `ceiling_all_stranded` is the old, unfiltered value, for comparison.

`antisense_ceiling` is the raw antisense level. `net_ceiling` takes the protocol's strand leak out of it: a stranded library puts a few per cent of every sense read on the other strand, so a highly expressed sense locus shows an antisense signal that is not antisense transcription. The net figure subtracts f/(1-f) of the sense level, with f the sample's own genome-wide wrong-strand share; on the shared scale the two are in the same units, so the subtraction is correctly sized. f is an upper bound on the leak (real antisense is in it too), so the net ceiling is a lower bound.

## The ceiling, from the stranded samples

| set                      |   n_stranded_samples |   n_in_ceiling_pool |   antisense_level_min |   antisense_level_median |   antisense_ceiling | ceiling_from          |   net_ceiling | net_ceiling_from      |   ceiling_all_stranded |   sense_level_max |
|:-------------------------|---------------------:|--------------------:|----------------------:|-------------------------:|--------------------:|:----------------------|--------------:|:----------------------|-----------------------:|------------------:|
| K1 (PP_3088-3110)        |                   64 |                   0 |              nan      |                 nan      |            nan      | none                  |      nan      | none                  |                 0.3048 |           21.6503 |
| K2 unit A (PP_4071-4073) |                   64 |                  12 |                0.1597 |                   0.2747 |              0.3493 | GSE322955 SRX32368486 |        0.3447 | GSE322955 SRX32368486 |                 0.3493 |            4.3097 |
| K2 unit B (PP_4074-4085) |                   64 |                  55 |                0.0816 |                   0.1499 |              0.2854 | GSE85475 SRX2012754   |        0.2739 | GSE85475 SRX2012754   |                 0.3017 |            1.1547 |
| K3 unit A (PP_2625-2627) |                   64 |                  20 |                0.1857 |                   0.4652 |              1.3485 | GSE214391 SRX17737871 |        1.3099 | GSE214391 SRX17737872 |                 1.3485 |            3.3573 |
| K3 unit B (PP_2610-2624) |                   64 |                  55 |                0.0706 |                   0.0993 |              0.1853 | GSE322955 SRX32368487 |        0.1814 | GSE322955 SRX32368487 |                 0.1853 |            0.8347 |

## Does the rule hold where the answer is known?

Stranded samples, split by whether their all-reads level clears their set's ceiling, against the sense share measured from the strand:

| clears_ceiling   |   count |   min |   median |   max |
|:-----------------|--------:|------:|---------:|------:|
| False            |     235 | 0.031 |    0.537 | 0.99  |
| True             |      85 | 0.144 |    0.612 | 0.982 |

Across all 320 stranded sample-set pairs, the margin above the ceiling (log2 of level_all / ceiling) and the measured sense share correlate at Spearman +0.20.

**Where the clears come from.** A rule that only ever fires at K1, the one cluster that is constitutively on, would say nothing about the silent clusters it is being applied to. Pairs clearing their ceiling, by set:

| set                      |   clears |   pairs |
|:-------------------------|---------:|--------:|
| K1 (PP_3088-3110)        |        0 |      64 |
| K2 unit A (PP_4071-4073) |       50 |      64 |
| K2 unit B (PP_4074-4085) |       18 |      64 |
| K3 unit A (PP_2625-2627) |        5 |      64 |
| K3 unit B (PP_2610-2624) |       12 |      64 |

**How it behaves against the measured sense share.** Each stranded pair binned by its own sense share, and how often it clears:

| sense_band   |   clears |   pairs |   share_clearing |
|:-------------|---------:|--------:|-----------------:|
| < 0.5        |       32 |     142 |            0.225 |
| 0.5 - 0.8    |       41 |      97 |            0.423 |
| > 0.8        |       12 |      81 |            0.148 |

The bottom band is the important one. Clearing the ceiling implies only that SOME sense is present: all = sense + antisense exceeding max(antisense) never implies that the sense part dominates, and pairs below 0.5 sense do clear. So this test can say 'not antisense alone'; it cannot say 'this rise is sense'.

**Not circular.** Rebuilding the ceiling from the other studies each time (leave-one-study-out) changes 0 of 256 verdicts.

## The unstranded study, placed against it

| study       | group          | set                      |   level_all |   antisense_ceiling |   x_ceiling |   net_ceiling |   x_net_ceiling |   n |
|:------------|:---------------|:-------------------------|------------:|--------------------:|------------:|--------------:|----------------:|----:|
| HNS_protein | WT_noplasmid   | K1 (PP_3088-3110)        |       0.775 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | WT_noplasmid   | K2 unit A (PP_4071-4073) |       0.407 |               0.349 |       1.165 |         0.345 |           1.18  |   2 |
| HNS_protein | WT_noplasmid   | K2 unit B (PP_4074-4085) |       0.189 |               0.285 |       0.66  |         0.274 |           0.69  |   2 |
| HNS_protein | WT_noplasmid   | K3 unit A (PP_2625-2627) |       1.302 |               1.348 |       0.965 |         1.31  |           0.995 |   2 |
| HNS_protein | WT_noplasmid   | K3 unit B (PP_2610-2624) |       0.125 |               0.185 |       0.675 |         0.181 |           0.685 |   2 |
| HNS_protein | WT_pCAR1       | K1 (PP_3088-3110)        |       0.905 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | WT_pCAR1       | K2 unit A (PP_4071-4073) |       0.414 |               0.349 |       1.185 |         0.345 |           1.2   |   2 |
| HNS_protein | WT_pCAR1       | K2 unit B (PP_4074-4085) |       0.262 |               0.285 |       0.92  |         0.274 |           0.955 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit A (PP_2625-2627) |       1.998 |               1.348 |       1.485 |         1.31  |           1.525 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit B (PP_2610-2624) |       0.193 |               0.185 |       1.045 |         0.181 |           1.065 |   2 |
| HNS_protein | turA_noplasmid | K1 (PP_3088-3110)        |       1.308 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | turA_noplasmid | K2 unit A (PP_4071-4073) |       0.441 |               0.349 |       1.265 |         0.345 |           1.28  |   2 |
| HNS_protein | turA_noplasmid | K2 unit B (PP_4074-4085) |       0.181 |               0.285 |       0.63  |         0.274 |           0.66  |   2 |
| HNS_protein | turA_noplasmid | K3 unit A (PP_2625-2627) |       1.394 |               1.348 |       1.035 |         1.31  |           1.065 |   2 |
| HNS_protein | turA_noplasmid | K3 unit B (PP_2610-2624) |       0.13  |               0.185 |       0.7   |         0.181 |           0.715 |   2 |
| HNS_protein | turA_pCAR1     | K1 (PP_3088-3110)        |       1.075 |             nan     |     nan     |       nan     |         nan     |   2 |
| HNS_protein | turA_pCAR1     | K2 unit A (PP_4071-4073) |       0.602 |               0.349 |       1.725 |         0.345 |           1.75  |   2 |
| HNS_protein | turA_pCAR1     | K2 unit B (PP_4074-4085) |       0.392 |               0.285 |       1.37  |         0.274 |           1.43  |   2 |
| HNS_protein | turA_pCAR1     | K3 unit A (PP_2625-2627) |       2.45  |               1.348 |       1.82  |         1.31  |           1.87  |   2 |
| HNS_protein | turA_pCAR1     | K3 unit B (PP_2610-2624) |       0.338 |               0.185 |       1.825 |         0.181 |           1.865 |   2 |

`x_ceiling` above 1 means the all-reads level is higher than antisense alone has ever reached for that set, so part of it has to be sense. Below 1 the test says nothing: antisense would suffice, it does not follow that it is antisense.

## Where each cluster actually sits, per group

The same unit, sense reads only, as a multiple of that sample's median gene. This is a level, not a fold change: it says whether a cluster is on at all, which a log2FC cannot.

|                                                     |   K1 (PP_3088-3110) |   K2 unit A (PP_4071-4073) |   K2 unit B (PP_4074-4085) |   K3 unit A (PP_2625-2627) |   K3 unit B (PP_2610-2624) |
|:----------------------------------------------------|--------------------:|---------------------------:|---------------------------:|---------------------------:|---------------------------:|
| ('ALE', 'galETKM_A5')                               |               1.518 |                      0.291 |                      0.046 |                      0.242 |                      0.023 |
| ('ALE', 'galETKM_A6')                               |               4.634 |                      4.167 |                      1.082 |                      3.21  |                      0.708 |
| ('ALE', 'galETKM_A8')                               |               1.27  |                      0.311 |                      0.054 |                      0.245 |                      0.026 |
| ('ALE', 'xylD_A1')                                  |               2.715 |                      0.254 |                      0.052 |                      0.184 |                      0.032 |
| ('ALE', 'xylD_A2')                                  |               1.879 |                      0.273 |                      0.05  |                      0.234 |                      0.032 |
| ('ALE', 'xylD_A3')                                  |               1.261 |                      0.257 |                      0.045 |                      0.269 |                      0.029 |
| ('ALE', 'xylD_A4')                                  |               1.865 |                      0.226 |                      0.05  |                      0.207 |                      0.034 |
| ('GSE118554', 'Citrate_sole_carbon')                |               1.801 |                      0.232 |                      0.078 |                      0.275 |                      0.042 |
| ('GSE118554', 'Glucose_sole_carbon_control')        |               2.422 |                      0.172 |                      0.104 |                      0.251 |                      0.033 |
| ('GSE149827', 'Evolved_glucose_M9')                 |               3.443 |                      0.375 |                      0.092 |                      0.158 |                      0.055 |
| ('GSE149827', 'WT_glucose_M9_TEA_hydrogen_sulfate') |               3.239 |                      0.266 |                      0.065 |                      0.2   |                      0.048 |
| ('GSE149827', 'WT_glucose_M9_external_reference')   |               2.236 |                      0.283 |                      0.08  |                      0.181 |                      0.047 |
| ('GSE214391', 'LB_control')                         |               1.766 |                      0.948 |                      0.127 |                      0.224 |                      0.078 |
| ('GSE214391', 'Selenite_1mM_1h')                    |               0.948 |                      0.237 |                      0.055 |                      0.236 |                      0.037 |
| ('GSE281821', 'WT_KT2440tel')                       |               3.895 |                      0.235 |                      0.09  |                      0.143 |                      0.058 |
| ('GSE281821', 'ppGpp0_mutant')                      |               2.55  |                      0.275 |                      0.056 |                      0.173 |                      0.038 |
| ('GSE287362', 'Liquid_M9_citrate_12h_control')      |               2.876 |                      0.219 |                      0.18  |                      0.263 |                      0.04  |
| ('GSE287362', 'Liquid_M9_citrate_24h_control')      |               1.121 |                      0.231 |                      0.243 |                      0.379 |                      0.044 |
| ('GSE287362', 'Solid_surface_M9_citrate_12h')       |               1.98  |                      0.216 |                      0.194 |                      0.839 |                      0.108 |
| ('GSE287362', 'Solid_surface_M9_citrate_24h')       |               1.799 |                      0.208 |                      0.129 |                      1.154 |                      0.037 |
| ('GSE322955', 'M9_glucose')                         |               2.443 |                      0.214 |                      0.104 |                      0.188 |                      0.057 |
| ('GSE322955', 'M9_glucose_NaCl')                    |               2.431 |                      0.295 |                      0.187 |                      0.407 |                      0.103 |
| ('GSE333645', 'Gluconate')                          |               2.82  |                      0.295 |                      0.018 |                      0.293 |                      0.008 |
| ('GSE333645', 'R3HB')                               |               2.991 |                      0.332 |                      0.019 |                      0.281 |                      0.005 |
| ('GSE333645', 'RBDO')                               |               2.44  |                      0.192 |                      0.019 |                      0.271 |                      0.01  |
| ('GSE85475', 'NaCl_60min')                          |              19.023 |                      0.613 |                      0.295 |                      0.517 |                      0.689 |
| ('GSE85475', 'NaCl_7min')                           |               2.821 |                      0.214 |                      0.102 |                      0.243 |                      0.086 |
| ('GSE85475', 'WT_control_0min')                     |               2.873 |                      0.173 |                      0.045 |                      0.282 |                      0.03  |

And the measured sense share of the same sets:

|                                                     |   K1 (PP_3088-3110) |   K2 unit A (PP_4071-4073) |   K2 unit B (PP_4074-4085) |   K3 unit A (PP_2625-2627) |   K3 unit B (PP_2610-2624) |
|:----------------------------------------------------|--------------------:|---------------------------:|---------------------------:|---------------------------:|---------------------------:|
| ('ALE', 'galETKM_A5')                               |               0.94  |                      0.729 |                      0.202 |                      0.597 |                      0.15  |
| ('ALE', 'galETKM_A6')                               |               0.98  |                      0.981 |                      0.812 |                      0.974 |                      0.814 |
| ('ALE', 'galETKM_A8')                               |               0.936 |                      0.724 |                      0.251 |                      0.666 |                      0.203 |
| ('ALE', 'xylD_A1')                                  |               0.968 |                      0.654 |                      0.274 |                      0.64  |                      0.226 |
| ('ALE', 'xylD_A2')                                  |               0.949 |                      0.73  |                      0.247 |                      0.69  |                      0.196 |
| ('ALE', 'xylD_A3')                                  |               0.924 |                      0.715 |                      0.224 |                      0.665 |                      0.168 |
| ('ALE', 'xylD_A4')                                  |               0.95  |                      0.612 |                      0.271 |                      0.632 |                      0.218 |
| ('GSE118554', 'Citrate_sole_carbon')                |               0.95  |                      0.602 |                      0.316 |                      0.357 |                      0.251 |
| ('GSE118554', 'Glucose_sole_carbon_control')        |               0.933 |                      0.573 |                      0.347 |                      0.519 |                      0.268 |
| ('GSE149827', 'Evolved_glucose_M9')                 |               0.98  |                      0.811 |                      0.447 |                      0.155 |                      0.427 |
| ('GSE149827', 'WT_glucose_M9_TEA_hydrogen_sulfate') |               0.969 |                      0.759 |                      0.418 |                      0.461 |                      0.373 |
| ('GSE149827', 'WT_glucose_M9_external_reference')   |               0.969 |                      0.74  |                      0.392 |                      0.7   |                      0.34  |
| ('GSE214391', 'LB_control')                         |               0.856 |                      0.798 |                      0.476 |                      0.431 |                      0.491 |
| ('GSE214391', 'Selenite_1mM_1h')                    |               0.841 |                      0.588 |                      0.29  |                      0.149 |                      0.276 |
| ('GSE281821', 'WT_KT2440tel')                       |               0.984 |                      0.649 |                      0.545 |                      0.602 |                      0.519 |
| ('GSE281821', 'ppGpp0_mutant')                      |               0.972 |                      0.586 |                      0.337 |                      0.214 |                      0.339 |
| ('GSE287362', 'Liquid_M9_citrate_12h_control')      |               0.934 |                      0.415 |                      0.483 |                      0.787 |                      0.202 |
| ('GSE287362', 'Liquid_M9_citrate_24h_control')      |               0.866 |                      0.427 |                      0.565 |                      0.842 |                      0.231 |
| ('GSE287362', 'Solid_surface_M9_citrate_12h')       |               0.912 |                      0.478 |                      0.525 |                      0.863 |                      0.363 |
| ('GSE287362', 'Solid_surface_M9_citrate_24h')       |               0.92  |                      0.51  |                      0.45  |                      0.925 |                      0.261 |
| ('GSE322955', 'M9_glucose')                         |               0.972 |                      0.471 |                      0.381 |                      0.708 |                      0.337 |
| ('GSE322955', 'M9_glucose_NaCl')                    |               0.947 |                      0.471 |                      0.41  |                      0.73  |                      0.369 |
| ('GSE333645', 'Gluconate')                          |               0.966 |                      0.752 |                      0.112 |                      0.714 |                      0.097 |
| ('GSE333645', 'R3HB')                               |               0.968 |                      0.767 |                      0.122 |                      0.731 |                      0.06  |
| ('GSE333645', 'RBDO')                               |               0.957 |                      0.725 |                      0.116 |                      0.617 |                      0.089 |
| ('GSE85475', 'NaCl_60min')                          |               0.989 |                      0.792 |                      0.503 |                      0.531 |                      0.822 |
| ('GSE85475', 'NaCl_7min')                           |               0.967 |                      0.6   |                      0.293 |                      0.431 |                      0.467 |
| ('GSE85475', 'WT_control_0min')                     |               0.977 |                      0.524 |                      0.219 |                      0.368 |                      0.241 |

## What this does not do

- It is an argument from the highest value observed, not a bound from first principles. A library whose antisense exceeded everything in these studies would break it.

- `-s 0` is not exactly sense + antisense: a fragment that overlaps two genes on opposite strands is ambiguous and is dropped at `-s 0` but counted at `-s 1`/`-s 2`. Within a unit the genes are tandem, so this bites mainly at unit edges.

- The ceiling is set by whichever stranded sample happens to be highest, so it moves when studies are added. `per_set.tsv` names the sample it came from.

- Samples whose own wrong-strand share is above 0.25 are left out of the ceiling, because their antisense level cannot be read: SRX2012748.

- Clearing the ceiling bounds the antisense explanation; it does not establish that the signal is mostly sense. See the band table above.

Tables: `per_sample.tsv`, `per_set.tsv`.

Figure: `levels.png`.

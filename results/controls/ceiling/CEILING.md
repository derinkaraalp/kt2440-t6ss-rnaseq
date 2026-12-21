# A level bound on how much of an unstranded signal can be antisense

`pipeline/antisense_ceiling.py`. The coverage-shape test works on tssM3 only; this one works on whole units, and uses level instead of shape. For every set, each sample's RPKM over the set is divided by that sample's median gene RPKM (median over the genes it detects), so the number does not depend on library size or on sequencing depth.

In a stranded library the antisense part can be measured on its own. The highest value it reaches anywhere in this repository is the ceiling. An unstranded sample measures sense and antisense together: above that ceiling, antisense alone is not enough.

`antisense_ceiling` is the raw antisense level. `net_ceiling` takes the protocol's strand leak out of it: a stranded library puts a few per cent of every sense read on the other strand, so a highly expressed sense locus shows an antisense signal that is not antisense transcription. The net figure subtracts f/(1-f) of the sense level, with f the sample's own genome-wide wrong-strand share. f is an upper bound on the leak (real antisense is in it too), so the net ceiling is a lower bound.

## The ceiling, from the stranded samples

| set                      |   n_stranded_samples |   antisense_level_min |   antisense_level_median |   antisense_ceiling | ceiling_from          |   net_ceiling | net_ceiling_from      |   sense_level_max |
|:-------------------------|---------------------:|----------------------:|-------------------------:|--------------------:|:----------------------|--------------:|:----------------------|------------------:|
| K1 (PP_3088-3110)        |                   64 |                0.704  |                   0.9922 |              1.6039 | GSE85475 SRX2012756   |        1.1654 | GSE322955 SRX32368487 |           31.7676 |
| K2 unit A (PP_4071-4073) |                   64 |                0.502  |                   1.2115 |              3.4908 | GSE281821 SRR31337013 |        3.4834 | GSE281821 SRR31337013 |            4.4759 |
| K2 unit B (PP_4074-4085) |                   64 |                0.6113 |                   1.4849 |              2.8586 | ALE SRX8894566        |        2.7986 | ALE SRX8894566        |            1.1992 |
| K3 unit A (PP_2625-2627) |                   64 |                0.3849 |                   1.3664 |             12.3525 | GSE281821 SRR31337013 |       12.3473 | GSE281821 SRR31337013 |            3.4867 |
| K3 unit B (PP_2610-2624) |                   64 |                0.353  |                   0.9799 |              1.9125 | ALE SRX8894565        |        1.8775 | ALE SRX8894565        |            1.2247 |

## Does the rule hold where the answer is known?

Stranded samples, split by whether their all-reads level clears their set's ceiling, against the sense share measured from the strand:

| clears_ceiling   |   count |   min |   median |   max |
|:-----------------|--------:|------:|---------:|------:|
| False            |     264 | 0.031 |    0.485 | 0.978 |
| True             |      56 | 0.85  |    0.968 | 0.99  |

Across all 320 stranded sample-set pairs, the margin above the ceiling (log2 of level_all / ceiling) and the measured sense share correlate at Spearman +0.60.

## The unstranded study, placed against it

| study       | group          | set                      |   level_all |   antisense_ceiling |   x_ceiling |   net_ceiling |   x_net_ceiling |   n |
|:------------|:---------------|:-------------------------|------------:|--------------------:|------------:|--------------:|----------------:|----:|
| HNS_protein | WT_noplasmid   | K1 (PP_3088-3110)        |       0.775 |               1.604 |       0.485 |         1.165 |           0.665 |   2 |
| HNS_protein | WT_noplasmid   | K2 unit A (PP_4071-4073) |       0.407 |               3.491 |       0.115 |         3.483 |           0.115 |   2 |
| HNS_protein | WT_noplasmid   | K2 unit B (PP_4074-4085) |       0.189 |               2.859 |       0.065 |         2.799 |           0.065 |   2 |
| HNS_protein | WT_noplasmid   | K3 unit A (PP_2625-2627) |       1.302 |              12.352 |       0.105 |        12.347 |           0.105 |   2 |
| HNS_protein | WT_noplasmid   | K3 unit B (PP_2610-2624) |       0.125 |               1.912 |       0.065 |         1.878 |           0.065 |   2 |
| HNS_protein | WT_pCAR1       | K1 (PP_3088-3110)        |       0.905 |               1.604 |       0.565 |         1.165 |           0.78  |   2 |
| HNS_protein | WT_pCAR1       | K2 unit A (PP_4071-4073) |       0.414 |               3.491 |       0.12  |         3.483 |           0.12  |   2 |
| HNS_protein | WT_pCAR1       | K2 unit B (PP_4074-4085) |       0.262 |               2.859 |       0.095 |         2.799 |           0.095 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit A (PP_2625-2627) |       1.998 |              12.352 |       0.165 |        12.347 |           0.165 |   2 |
| HNS_protein | WT_pCAR1       | K3 unit B (PP_2610-2624) |       0.193 |               1.912 |       0.1   |         1.878 |           0.1   |   2 |
| HNS_protein | turA_noplasmid | K1 (PP_3088-3110)        |       1.308 |               1.604 |       0.815 |         1.165 |           1.125 |   2 |
| HNS_protein | turA_noplasmid | K2 unit A (PP_4071-4073) |       0.441 |               3.491 |       0.125 |         3.483 |           0.125 |   2 |
| HNS_protein | turA_noplasmid | K2 unit B (PP_4074-4085) |       0.181 |               2.859 |       0.065 |         2.799 |           0.065 |   2 |
| HNS_protein | turA_noplasmid | K3 unit A (PP_2625-2627) |       1.394 |              12.352 |       0.11  |        12.347 |           0.11  |   2 |
| HNS_protein | turA_noplasmid | K3 unit B (PP_2610-2624) |       0.13  |               1.912 |       0.065 |         1.878 |           0.07  |   2 |
| HNS_protein | turA_pCAR1     | K1 (PP_3088-3110)        |       1.075 |               1.604 |       0.67  |         1.165 |           0.92  |   2 |
| HNS_protein | turA_pCAR1     | K2 unit A (PP_4071-4073) |       0.602 |               3.491 |       0.17  |         3.483 |           0.17  |   2 |
| HNS_protein | turA_pCAR1     | K2 unit B (PP_4074-4085) |       0.392 |               2.859 |       0.14  |         2.799 |           0.14  |   2 |
| HNS_protein | turA_pCAR1     | K3 unit A (PP_2625-2627) |       2.45  |              12.352 |       0.195 |        12.347 |           0.195 |   2 |
| HNS_protein | turA_pCAR1     | K3 unit B (PP_2610-2624) |       0.338 |               1.912 |       0.18  |         1.878 |           0.18  |   2 |

`x_ceiling` above 1 means the all-reads level is higher than antisense alone has ever reached for that set, so part of it has to be sense. Below 1 the test says nothing: antisense would suffice, it does not follow that it is antisense.

## Where each cluster actually sits, per group

The same unit, sense reads only, as a multiple of that sample's median gene. This is a level, not a fold change: it says whether a cluster is on at all, which a log2FC cannot.

|                                                     |   K1 (PP_3088-3110) |   K2 unit A (PP_4071-4073) |   K2 unit B (PP_4074-4085) |   K3 unit A (PP_2625-2627) |   K3 unit B (PP_2610-2624) |
|:----------------------------------------------------|--------------------:|---------------------------:|---------------------------:|---------------------------:|---------------------------:|
| ('ALE', 'galETKM_A5')                               |               1.644 |                      0.315 |                      0.049 |                      0.263 |                      0.024 |
| ('ALE', 'galETKM_A6')                               |               4.822 |                      4.337 |                      1.126 |                      3.341 |                      0.737 |
| ('ALE', 'galETKM_A8')                               |               1.344 |                      0.329 |                      0.057 |                      0.259 |                      0.028 |
| ('ALE', 'xylD_A1')                                  |               2.9   |                      0.271 |                      0.055 |                      0.196 |                      0.034 |
| ('ALE', 'xylD_A2')                                  |               2.025 |                      0.295 |                      0.054 |                      0.252 |                      0.034 |
| ('ALE', 'xylD_A3')                                  |               1.358 |                      0.277 |                      0.049 |                      0.29  |                      0.031 |
| ('ALE', 'xylD_A4')                                  |               1.99  |                      0.241 |                      0.054 |                      0.22  |                      0.036 |
| ('GSE118554', 'Citrate_sole_carbon')                |               2.15  |                      0.277 |                      0.094 |                      0.328 |                      0.05  |
| ('GSE118554', 'Glucose_sole_carbon_control')        |               2.91  |                      0.207 |                      0.125 |                      0.303 |                      0.04  |
| ('GSE149827', 'Evolved_glucose_M9')                 |               3.566 |                      0.388 |                      0.095 |                      0.164 |                      0.057 |
| ('GSE149827', 'WT_glucose_M9_TEA_hydrogen_sulfate') |               3.406 |                      0.28  |                      0.068 |                      0.211 |                      0.05  |
| ('GSE149827', 'WT_glucose_M9_external_reference')   |               2.363 |                      0.299 |                      0.085 |                      0.191 |                      0.049 |
| ('GSE214391', 'LB_control')                         |               2.321 |                      1.246 |                      0.167 |                      0.295 |                      0.102 |
| ('GSE214391', 'Selenite_1mM_1h')                    |               1.254 |                      0.314 |                      0.073 |                      0.313 |                      0.049 |
| ('GSE281821', 'WT_KT2440tel')                       |               4.219 |                      0.255 |                      0.097 |                      0.154 |                      0.062 |
| ('GSE281821', 'ppGpp0_mutant')                      |               2.836 |                      0.307 |                      0.062 |                      0.194 |                      0.043 |
| ('GSE287362', 'Liquid_M9_citrate_12h_control')      |               3.806 |                      0.29  |                      0.238 |                      0.348 |                      0.053 |
| ('GSE287362', 'Liquid_M9_citrate_24h_control')      |               1.494 |                      0.308 |                      0.324 |                      0.504 |                      0.058 |
| ('GSE287362', 'Solid_surface_M9_citrate_12h')       |               2.728 |                      0.299 |                      0.272 |                      1.162 |                      0.153 |
| ('GSE287362', 'Solid_surface_M9_citrate_24h')       |               2.285 |                      0.264 |                      0.165 |                      1.468 |                      0.047 |
| ('GSE322955', 'M9_glucose')                         |               2.754 |                      0.242 |                      0.117 |                      0.212 |                      0.064 |
| ('GSE322955', 'M9_glucose_NaCl')                    |               2.88  |                      0.35  |                      0.222 |                      0.482 |                      0.122 |
| ('GSE333645', 'Gluconate')                          |               3.145 |                      0.328 |                      0.02  |                      0.327 |                      0.009 |
| ('GSE333645', 'R3HB')                               |               3.382 |                      0.376 |                      0.022 |                      0.318 |                      0.006 |
| ('GSE333645', 'RBDO')                               |               2.714 |                      0.213 |                      0.021 |                      0.301 |                      0.011 |
| ('GSE85475', 'NaCl_60min')                          |              27.477 |                      0.884 |                      0.427 |                      0.746 |                      0.996 |
| ('GSE85475', 'NaCl_7min')                           |               3.404 |                      0.258 |                      0.124 |                      0.293 |                      0.104 |
| ('GSE85475', 'WT_control_0min')                     |               3.366 |                      0.203 |                      0.052 |                      0.33  |                      0.036 |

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

Tables: `per_sample.tsv`, `per_set.tsv`.

Figure: `levels.png`.

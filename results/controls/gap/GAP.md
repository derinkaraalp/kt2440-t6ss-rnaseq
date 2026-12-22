# Transcript starts inside the two divergent gaps

`pipeline/gap_promoter.py`. Per-base fragment depth across each cluster's divergent intergenic gap, split by the strand the library reports, as a multiple of that sample's median gene depth. Both units run outward from the gap, so two opposite transitions inside it - minus falling, plus rising, with a quiet zone between - is the divergent-promoter-pair signature. One promoter on one side cannot make two; read-through from a neighbour would carry a single strand straight across.

This replaces T10's first argument for the gap, which compared a strand-BLIND gain over the gap with DESeq2 unit medians. That comparison does not hold: the window holds the 3' end of one transcript and the 5' end of the other, and the same-size window moved into the neighbouring genes gains as much.

## K3: 326 bp, 3,000,996-3,001,321, between PP_2624 tssB3 (-) and PP_2625 vasI3 (+)

Mean depth over each third of the gap, as a multiple of the median gene:

| study       | group                              |   n | stranded   |   minus_left |   minus_mid |   minus_right |   plus_left |   plus_mid |   plus_right |   n_frag_window_all |
|:------------|:-----------------------------------|----:|:-----------|-------------:|------------:|--------------:|------------:|-----------:|-------------:|--------------------:|
| ALE         | galETKM_A5                         |   2 | True       |       0.0032 |      0      |        0      |      0.0012 |     0.0065 |       0.0207 |             69.5    |
| ALE         | galETKM_A6                         |   2 | True       |       0.7674 |      0.0056 |        0.01   |      0.0589 |     0.213  |       1.8779 |           3107      |
| ALE         | galETKM_A8                         |   2 | True       |       0.0051 |      0      |        0      |      0.0142 |     0.0136 |       0.018  |             65      |
| ALE         | xylD_A1                            |   2 | True       |       0.0034 |      0      |        0      |      0.0192 |     0.0148 |       0.0377 |             86      |
| ALE         | xylD_A2                            |   2 | True       |       0.0028 |      0.0028 |        0.0012 |      0.0228 |     0.0304 |       0.0374 |            105      |
| ALE         | xylD_A3                            |   2 | True       |       0.0036 |      0.0095 |        0.0097 |      0.0084 |     0.0146 |       0.037  |             72      |
| ALE         | xylD_A4                            |   2 | True       |       0.0082 |      0      |        0      |      0.0311 |     0.0357 |       0.0452 |            117.5    |
| GSE118554   | Citrate_sole_carbon                |   3 | True       |       0.3923 |      0.0208 |        0.0134 |      0.067  |     0.1337 |       0.036  |             28      |
| GSE118554   | Glucose_sole_carbon_control        |   3 | True       |       0      |      0      |        0      |      0.0316 |     0.0069 |       0.0389 |              5.6667 |
| GSE149827   | Evolved_glucose_M9                 |   2 | True       |       0.0422 |      0.0023 |        0      |      0.0144 |     0.0198 |       0.062  |             62.5    |
| GSE149827   | WT_glucose_M9_TEA_hydrogen_sulfate |   2 | True       |       0.0098 |      0      |        0      |      0.0155 |     0.007  |       0.0234 |             34      |
| GSE149827   | WT_glucose_M9_external_reference   |   4 | True       |       0.03   |      0.0036 |        0.0015 |      0.0085 |     0.0284 |       0.0549 |             58.75   |
| GSE214391   | LB_control                         |   2 | True       |       0      |      0.0107 |        0.0111 |      0.1569 |     0      |       0.0516 |            220.5    |
| GSE214391   | Selenite_1mM_1h                    |   2 | True       |       0      |      0      |        0.0081 |      0.0387 |     0.0198 |       0.0528 |            127.5    |
| GSE281821   | WT_KT2440tel                       |   3 | True       |       0.0094 |      0      |        0      |      0.0034 |     0.0099 |       0.0143 |             33.3333 |
| GSE281821   | ppGpp0_mutant                      |   3 | True       |       0.0464 |      0      |        0.0101 |      0.0036 |     0.042  |       0.0425 |             25.3333 |
| GSE287362   | Liquid_M9_citrate_12h_control      |   2 | True       |       0.0738 |      0      |        0      |      0      |     0      |       0      |             11.5    |
| GSE287362   | Liquid_M9_citrate_24h_control      |   2 | True       |       0.375  |      0      |        0      |      0      |     0      |       0      |             12      |
| GSE287362   | Solid_surface_M9_citrate_12h       |   2 | True       |       1.0341 |      0.1468 |        0.0134 |      0.2096 |     0.0788 |       0      |             33      |
| GSE287362   | Solid_surface_M9_citrate_24h       |   2 | True       |       0.0816 |      0.0125 |        0.018  |      0.1245 |     0.0304 |       0      |             13.5    |
| GSE322955   | M9_glucose                         |   2 | True       |       0.0082 |      0.0154 |        0.0154 |      0.0334 |     0.058  |       0.0616 |             31      |
| GSE322955   | M9_glucose_NaCl                    |   2 | True       |       0.7501 |      0.0091 |        0.0121 |      0.0139 |     0.0575 |       0.2471 |             79.5    |
| GSE333645   | Gluconate                          |   2 | True       |       0.0094 |      0      |        0      |      0.01   |     0.0292 |       0.0503 |             74.5    |
| GSE333645   | R3HB                               |   2 | True       |       0.005  |      0      |        0      |      0.0112 |     0.0112 |       0.017  |             85.5    |
| GSE333645   | RBDO                               |   2 | True       |       0.0115 |      0      |        0.0018 |      0.0052 |     0.0089 |       0.0307 |            126      |
| GSE85475    | NaCl_60min                         |   3 | True       |       3.57   |      0.1306 |        0.0657 |      0.0789 |     0.344  |       0.4994 |            287.333  |
| GSE85475    | NaCl_7min                          |   3 | True       |      10.1916 |      0.007  |        0      |      0.0548 |     0.2663 |       0.3128 |            161      |
| GSE85475    | WT_control_0min                    |   3 | True       |       0.0226 |      0      |        0      |      0.02   |     0.0342 |       0.0592 |             17.3333 |
| HNS_protein | WT_noplasmid                       |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |             53      |
| HNS_protein | WT_pCAR1                           |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |            226      |
| HNS_protein | turA_noplasmid                     |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |             99.5    |
| HNS_protein | turA_pCAR1                         |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |            610.5    |

Where each strand turns over (half of its own range in the gap +/- 200 bp):

| study     | group                              | minus_is   | plus_is   |   minus_max |   minus_n_frag |    minus_turn |   minus_peak_is_interior |   plus_max |   plus_n_frag |     plus_turn | plus_turn_why       | minus_turn_why      |   plus_peak_is_interior |   turn_gap_bp |   both_inside |
|:----------|:-----------------------------------|:-----------|:----------|------------:|---------------:|--------------:|-------------------------:|-----------:|--------------:|--------------:|:--------------------|:--------------------|------------------------:|--------------:|--------------:|
| ALE       | galETKM_A5                         | unit B     | unit A    |      0.0136 |           11   | nan           |                      nan |     0.0818 |          58.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| ALE       | galETKM_A6                         | unit B     | unit A    |      2.1372 |          779.5 |   3.00102e+06 |                        0 |     6.6865 |        2327.5 |   3.00131e+06 | nan                 | nan                 |                       0 |           290 |             1 |
| ALE       | galETKM_A8                         | unit B     | unit A    |      0.0296 |           10.5 | nan           |                      nan |     0.12   |          54.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| ALE       | xylD_A1                            | unit B     | unit A    |      0.0222 |           15.5 | nan           |                      nan |     0.0862 |          70.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| ALE       | xylD_A2                            | unit B     | unit A    |      0.0118 |           13.5 | nan           |                      nan |     0.0586 |          91.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| ALE       | xylD_A3                            | unit B     | unit A    |      0.0152 |           11.5 | nan           |                      nan |     0.091  |          60.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| ALE       | xylD_A4                            | unit B     | unit A    |      0.0326 |           22   | nan           |                      nan |     0.1018 |          95.5 | nan           | profile never rises | profile never rises |                     nan |           nan |           nan |
| GSE118554 | Citrate_sole_carbon                | unit B     | unit A    |      0.4979 |           15.3 | nan           |                      nan |     0.2008 |          12.7 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE118554 | Glucose_sole_carbon_control        | unit B     | unit A    |      0      |            1   | nan           |                      nan |     0.0421 |           4.7 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE149827 | Evolved_glucose_M9                 | unit B     | unit A    |      0.0869 |           19   | nan           |                      nan |     0.1388 |          43.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | unit B     | unit A    |      0.0719 |           13   | nan           |                      nan |     0.055  |          21   | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE149827 | WT_glucose_M9_external_reference   | unit B     | unit A    |      0.0522 |           11.2 | nan           |                      nan |     0.0811 |          47.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE214391 | LB_control                         | unit B     | unit A    |      1.3171 |          119.5 |   3.00086e+06 |                        0 |     0.646  |         101   |   3.00146e+06 | nan                 | nan                 |                       0 |           600 |             0 |
| GSE214391 | Selenite_1mM_1h                    | unit B     | unit A    |      0.4609 |           49.5 |   3.00086e+06 |                        0 |     0.2613 |          78   |   3.00147e+06 | nan                 | nan                 |                       0 |           610 |             0 |
| GSE281821 | WT_KT2440tel                       | unit B     | unit A    |      0.0784 |           17.3 | nan           |                      nan |     0.0508 |          16   | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE281821 | ppGpp0_mutant                      | unit B     | unit A    |      0.1574 |           11.3 | nan           |                      nan |     0.0492 |          14   | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE287362 | Liquid_M9_citrate_12h_control      | unit B     | unit A    |      0.1578 |            2   | nan           |                      nan |     0      |           9.5 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE287362 | Liquid_M9_citrate_24h_control      | unit B     | unit A    |      0.8015 |            5.5 | nan           |                      nan |     0.216  |           6.5 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE287362 | Solid_surface_M9_citrate_12h       | unit B     | unit A    |      2.0365 |           22.5 |   3.00106e+06 |                        1 |     0.5455 |          10.5 | nan           | too few fragments   | nan                 |                     nan |           nan |           nan |
| GSE287362 | Solid_surface_M9_citrate_24h       | unit B     | unit A    |      0.1656 |            3   | nan           |                      nan |     0.2662 |          10.5 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE322955 | M9_glucose                         | unit B     | unit A    |      0.0272 |            4.5 | nan           |                      nan |     0.0888 |          26.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE322955 | M9_glucose_NaCl                    | unit B     | unit A    |      1.0418 |           49   |   3.00107e+06 |                        1 |     0.2934 |          30.5 |   3.00122e+06 | nan                 | nan                 |                       1 |           150 |             1 |
| GSE333645 | Gluconate                          | unit B     | unit A    |      0.0195 |            8   | nan           |                      nan |     0.1757 |          66.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE333645 | R3HB                               | unit B     | unit A    |      0.0223 |            4   | nan           |                      nan |     0.0704 |          81.5 | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE333645 | RBDO                               | unit B     | unit A    |      0.0416 |           13   | nan           |                      nan |     0.1657 |         113   | nan           | profile never rises | too few fragments   |                     nan |           nan |           nan |
| GSE85475  | NaCl_60min                         | unit B     | unit A    |      6.3967 |          223.3 |   3.00104e+06 |                        1 |     0.5884 |          64   |   3.00113e+06 | nan                 | nan                 |                       1 |            90 |             1 |
| GSE85475  | NaCl_7min                          | unit B     | unit A    |     13.8292 |          145.3 |   3.00108e+06 |                        1 |     0.3715 |          15.7 | nan           | too few fragments   | nan                 |                     nan |           nan |           nan |
| GSE85475  | WT_control_0min                    | unit B     | unit A    |      0.1112 |            3.7 | nan           |                      nan |     0.0975 |          11   | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |

Figure: `gap_K3.png`.

## K2: 274 bp, 4,601,892-4,602,165, between PP_4073 vasI2 (-) and PP_4074 tssB2 (+)

Mean depth over each third of the gap, as a multiple of the median gene:

| study       | group                              |   n | stranded   |   minus_left |   minus_mid |   minus_right |   plus_left |   plus_mid |   plus_right |   n_frag_window_all |
|:------------|:-----------------------------------|----:|:-----------|-------------:|------------:|--------------:|------------:|-----------:|-------------:|--------------------:|
| ALE         | galETKM_A5                         |   2 | True       |       0.1258 |      0.0363 |        0.0426 |      0.0014 |     0.0061 |       0.0356 |            211.5    |
| ALE         | galETKM_A6                         |   2 | True       |       3.856  |      0.6631 |        0.1018 |      0.0218 |     0.2278 |       2.1958 |           6140      |
| ALE         | galETKM_A8                         |   2 | True       |       0.1891 |      0.0646 |        0.057  |      0      |     0.0063 |       0.0614 |            254.5    |
| ALE         | xylD_A1                            |   2 | True       |       0.1198 |      0.0378 |        0.0188 |      0      |     0.0102 |       0.0359 |            199      |
| ALE         | xylD_A2                            |   2 | True       |       0.0809 |      0.0424 |        0.0538 |      0.0008 |     0.0032 |       0.0156 |            179.5    |
| ALE         | xylD_A3                            |   2 | True       |       0.0562 |      0.0206 |        0.0264 |      0      |     0      |       0.0068 |            122.5    |
| ALE         | xylD_A4                            |   2 | True       |       0.0662 |      0.0342 |        0.0162 |      0      |     0.0016 |       0.018  |            166      |
| GSE118554   | Citrate_sole_carbon                |   3 | True       |       0.412  |      0.0866 |        0      |      0.0127 |     0.0202 |       0.1988 |             35.6667 |
| GSE118554   | Glucose_sole_carbon_control        |   3 | True       |       0.0795 |      0      |        0      |      0      |     0.0453 |       0.1202 |             10.6667 |
| GSE149827   | Evolved_glucose_M9                 |   2 | True       |       0.4188 |      0.1362 |        0.0738 |      0.0192 |     0.0411 |       0.3308 |            379.5    |
| GSE149827   | WT_glucose_M9_TEA_hydrogen_sulfate |   2 | True       |       0.099  |      0.0568 |        0.0908 |      0.0024 |     0.0107 |       0.0694 |            144.5    |
| GSE149827   | WT_glucose_M9_external_reference   |   4 | True       |       0.3178 |      0.2014 |        0.1665 |      0.0067 |     0.018  |       0.0906 |            205.75   |
| GSE214391   | LB_control                         |   2 | True       |       0.0834 |      0.0993 |        0.2124 |      0.1907 |     0.0186 |       0.0088 |            968.5    |
| GSE214391   | Selenite_1mM_1h                    |   2 | True       |       0.1153 |      0.0156 |        0.0258 |      0.0337 |     0      |       0.0138 |            292      |
| GSE281821   | WT_KT2440tel                       |   3 | True       |       0.1539 |      0.0357 |        0.0697 |      0      |     0      |       0.0012 |             77.6667 |
| GSE281821   | ppGpp0_mutant                      |   3 | True       |       0.252  |      0.0681 |        0.0184 |      0      |     0      |       0.0005 |             76.6667 |
| GSE287362   | Liquid_M9_citrate_12h_control      |   2 | True       |       0.3327 |      0      |        0      |      0.0429 |     0      |       0      |             22.5    |
| GSE287362   | Liquid_M9_citrate_24h_control      |   2 | True       |       0      |      0.038  |        0.083  |      0.0958 |     0      |       0.067  |             17      |
| GSE287362   | Solid_surface_M9_citrate_12h       |   2 | True       |       0.3092 |      0      |        0      |      0.8953 |     0.1259 |       0.4316 |             40.5    |
| GSE287362   | Solid_surface_M9_citrate_24h       |   2 | True       |       0.2586 |      0      |        0.0254 |      0      |     0      |       0.0493 |             27.5    |
| GSE322955   | M9_glucose                         |   2 | True       |       0.5854 |      0.1635 |        0.0728 |      0.0268 |     0.0644 |       0.2439 |             88.5    |
| GSE322955   | M9_glucose_NaCl                    |   2 | True       |       0.7919 |      0.4288 |        0.1729 |      0.0086 |     0.0972 |       1.1398 |            145.5    |
| GSE333645   | Gluconate                          |   2 | True       |       0.189  |      0.0452 |        0.0294 |      0      |     0      |       0      |            235.5    |
| GSE333645   | R3HB                               |   2 | True       |       0.1778 |      0.0262 |        0.0264 |      0      |     0.0046 |       0.0298 |            384      |
| GSE333645   | RBDO                               |   2 | True       |       0.0984 |      0.0163 |        0.0136 |      0      |     0.0004 |       0.003  |            212      |
| GSE85475    | NaCl_60min                         |   3 | True       |       0.3666 |      0.1685 |        0.0584 |      0.0407 |     0.1032 |       1.2773 |            173      |
| GSE85475    | NaCl_7min                          |   3 | True       |       0.2549 |      0.0964 |        0.0047 |      0      |     0.0297 |       1.6565 |             54.3333 |
| GSE85475    | WT_control_0min                    |   3 | True       |       0.1238 |      0.066  |        0.0124 |      0      |     0.0176 |       0.0703 |             21.6667 |
| HNS_protein | WT_noplasmid                       |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |             81      |
| HNS_protein | WT_pCAR1                           |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |            132.5    |
| HNS_protein | turA_noplasmid                     |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |            130      |
| HNS_protein | turA_pCAR1                         |   2 | False      |     nan      |    nan      |      nan      |    nan      |   nan      |     nan      |            401.5    |

Where each strand turns over (half of its own range in the gap +/- 200 bp):

| study     | group                              | minus_is   | plus_is   |   minus_max |   minus_n_frag |    minus_turn |   minus_peak_is_interior |   plus_max |   plus_n_frag |     plus_turn | plus_turn_why       | minus_turn_why      |   plus_peak_is_interior |   turn_gap_bp |   both_inside |
|:----------|:-----------------------------------|:-----------|:----------|------------:|---------------:|--------------:|-------------------------:|-----------:|--------------:|--------------:|:--------------------|:--------------------|------------------------:|--------------:|--------------:|
| ALE       | galETKM_A5                         | unit A     | unit B    |      0.3876 |          188.5 |   4.6019e+06  |                        1 |     0.0402 |          23   | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| ALE       | galETKM_A6                         | unit A     | unit B    |     14.8585 |         3790   |   4.6019e+06  |                        1 |     5.1602 |        2350   |   4.60214e+06 | nan                 | nan                 |                       0 |           240 |             1 |
| ALE       | galETKM_A8                         | unit A     | unit B    |      0.5826 |          220.5 |   4.6019e+06  |                        1 |     0.1064 |          34   | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| ALE       | xylD_A1                            | unit A     | unit B    |      0.4709 |          176.5 |   4.60189e+06 |                        1 |     0.041  |          22.5 | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| ALE       | xylD_A2                            | unit A     | unit B    |      0.3518 |          154.5 |   4.60236e+06 |                        1 |     0.0301 |          25   | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| ALE       | xylD_A3                            | unit A     | unit B    |      0.1913 |          102.5 | nan           |                      nan |     0.0284 |          20   | nan           | profile never rises | profile never rises |                     nan |           nan |           nan |
| ALE       | xylD_A4                            | unit A     | unit B    |      0.2484 |          138.5 |   4.60236e+06 |                        1 |     0.038  |          27.5 | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| GSE118554 | Citrate_sole_carbon                | unit A     | unit B    |      0.5872 |           26.7 |   4.60197e+06 |                        1 |     0.2529 |           9   | nan           | too few fragments   | nan                 |                     nan |           nan |           nan |
| GSE118554 | Glucose_sole_carbon_control        | unit A     | unit B    |      0.1665 |            8   | nan           |                      nan |     0.1682 |           2.7 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE149827 | Evolved_glucose_M9                 | unit A     | unit B    |      1.1757 |          267   |   4.60191e+06 |                        1 |     0.452  |         112.5 |   4.60208e+06 | nan                 | nan                 |                       1 |           170 |             1 |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | unit A     | unit B    |      0.5501 |          106.5 |   4.60186e+06 |                        1 |     0.1792 |          38   | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| GSE149827 | WT_glucose_M9_external_reference   | unit A     | unit B    |      0.5761 |          170.5 |   4.60191e+06 |                        1 |     0.1198 |          35.2 | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| GSE214391 | LB_control                         | unit A     | unit B    |      8.3036 |          679.5 |   4.60171e+06 |                        0 |     2.5756 |         289   |   4.60229e+06 | nan                 | nan                 |                       1 |           580 |             0 |
| GSE214391 | Selenite_1mM_1h                    | unit A     | unit B    |      1.7862 |          234   |   4.60171e+06 |                        0 |     0.2438 |          58   |   4.60186e+06 | nan                 | nan                 |                       1 |           150 |             0 |
| GSE281821 | WT_KT2440tel                       | unit A     | unit B    |      0.6628 |           56.3 |   4.60189e+06 |                        1 |     0.1251 |          21.3 | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| GSE281821 | ppGpp0_mutant                      | unit A     | unit B    |      0.8002 |           55.7 |   4.6019e+06  |                        1 |     0.2063 |          21   |   4.6022e+06  | nan                 | nan                 |                       1 |           300 |             0 |
| GSE287362 | Liquid_M9_citrate_12h_control      | unit A     | unit B    |      0.6068 |           18   | nan           |                      nan |     0.4332 |           4.5 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE287362 | Liquid_M9_citrate_24h_control      | unit A     | unit B    |      0.3762 |           13   | nan           |                      nan |     0.3206 |           4   | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |
| GSE287362 | Solid_surface_M9_citrate_12h       | unit A     | unit B    |      0.6296 |           17   | nan           |                      nan |     2.9456 |          23.5 |   4.60186e+06 | nan                 | too few fragments   |                       1 |           nan |           nan |
| GSE287362 | Solid_surface_M9_citrate_24h       | unit A     | unit B    |      0.4906 |           20.5 |   4.60194e+06 |                        1 |     0.195  |           7   | nan           | too few fragments   | nan                 |                     nan |           nan |           nan |
| GSE322955 | M9_glucose                         | unit A     | unit B    |      0.9642 |           65.5 |   4.60193e+06 |                        1 |     0.271  |          23   |   4.60206e+06 | nan                 | nan                 |                       1 |           130 |             1 |
| GSE322955 | M9_glucose_NaCl                    | unit A     | unit B    |      1.0614 |           80.5 |   4.60194e+06 |                        1 |     1.2896 |          65   |   4.60208e+06 | nan                 | nan                 |                       1 |           140 |             1 |
| GSE333645 | Gluconate                          | unit A     | unit B    |      0.7851 |          222.5 |   4.60189e+06 |                        0 |     0.0434 |          13   | nan           | too few fragments   | nan                 |                     nan |           nan |           nan |
| GSE333645 | R3HB                               | unit A     | unit B    |      0.9964 |          362.5 |   4.60186e+06 |                        0 |     0.0325 |          21.5 | nan           | profile never rises | nan                 |                     nan |           nan |           nan |
| GSE333645 | RBDO                               | unit A     | unit B    |      0.4229 |          197.5 |   4.60188e+06 |                        1 |     0.0146 |          14.5 | nan           | too few fragments   | nan                 |                     nan |           nan |           nan |
| GSE85475  | NaCl_60min                         | unit A     | unit B    |      1.8391 |          109.7 |   4.60188e+06 |                        1 |     1.6647 |          63.3 |   4.60209e+06 | nan                 | nan                 |                       1 |           210 |             0 |
| GSE85475  | NaCl_7min                          | unit A     | unit B    |      0.7651 |           24.3 |   4.6019e+06  |                        1 |     2.258  |          30   |   4.60209e+06 | nan                 | nan                 |                       1 |           190 |             1 |
| GSE85475  | WT_control_0min                    | unit A     | unit B    |      0.1361 |           15.7 | nan           |                      nan |     0.0975 |           4.3 | nan           | too few fragments   | too few fragments   |                     nan |           nan |           nan |

Figure: `gap_K2.png`.

## What this cannot say

- A coverage transition is not a transcription start site. It is equally consistent with an RNA processing site, and these are not capped RNAs. 5'-end mapping (RACE, dRNA-seq, Cappable-seq) is what would settle it.

- Single-end libraries give one end of each fragment, so their profiles are shifted by up to a read length. The paired studies (ALE, GSE149827, GSE322955, GSE333645, HNS_protein) are the ones to read for position.

- Fragment counts over these gaps are small in several groups; `n_frag_window_all` is printed beside every profile and in the tables for that reason.

Tables: `per_sample.tsv`, `per_group.tsv`, `profiles.tsv`, `transitions.tsv`.

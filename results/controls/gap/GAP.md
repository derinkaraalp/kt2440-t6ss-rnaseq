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
| GSE85475    | WT_control_0min                    |   3 | True       |       0.0151 |      0      |        0      |      0.0459 |     0.0554 |       0.0394 |             17.3333 |
| HNS_protein | WT_noplasmid                       |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |             53      |
| HNS_protein | WT_pCAR1                           |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |            226      |
| HNS_protein | turA_noplasmid                     |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |             99.5    |
| HNS_protein | turA_pCAR1                         |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |            610.5    |

Where each strand turns over (half of its own range in the gap +/- 200 bp):

| study     | group                              | minus_is   | plus_is   |    minus_turn |   minus_max |     plus_turn |   plus_max |   turn_gap_bp |   both_inside |
|:----------|:-----------------------------------|:-----------|:----------|--------------:|------------:|--------------:|-----------:|--------------:|--------------:|
| ALE       | galETKM_A5                         | unit B     | unit A    |   3.00151e+06 |      0.0136 |   3.00132e+06 |     0.0818 |          -190 |             0 |
| ALE       | galETKM_A6                         | unit B     | unit A    |   3.00102e+06 |      2.1372 |   3.00131e+06 |     6.6865 |           290 |             1 |
| ALE       | galETKM_A8                         | unit B     | unit A    |   3.001e+06   |      0.0296 |   3.0014e+06  |     0.12   |           400 |             0 |
| ALE       | xylD_A1                            | unit B     | unit A    |   3.00151e+06 |      0.0222 |   3.00129e+06 |     0.0862 |          -220 |             0 |
| ALE       | xylD_A2                            | unit B     | unit A    |   3.00151e+06 |      0.0118 |   3.00106e+06 |     0.0586 |          -450 |             0 |
| ALE       | xylD_A3                            | unit B     | unit A    |   3.00151e+06 |      0.0152 |   3.00129e+06 |     0.091  |          -220 |             0 |
| ALE       | xylD_A4                            | unit B     | unit A    |   3.00151e+06 |      0.0326 |   3.00141e+06 |     0.1018 |          -100 |             0 |
| GSE118554 | Citrate_sole_carbon                | unit B     | unit A    |   3.00109e+06 |      0.4979 |   3.00092e+06 |     0.2008 |          -170 |             0 |
| GSE118554 | Glucose_sole_carbon_control        | unit B     | unit A    | nan           |      0      |   3.00102e+06 |     0.0421 |           nan |           nan |
| GSE149827 | Evolved_glucose_M9                 | unit B     | unit A    |   3.00106e+06 |      0.0869 |   3.00129e+06 |     0.1388 |           230 |             1 |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | unit B     | unit A    |   3.00094e+06 |      0.0719 |   3.00127e+06 |     0.055  |           330 |             0 |
| GSE149827 | WT_glucose_M9_external_reference   | unit B     | unit A    |   3.00104e+06 |      0.0522 |   3.00124e+06 |     0.0811 |           200 |             1 |
| GSE214391 | LB_control                         | unit B     | unit A    |   3.00086e+06 |      1.3171 |   3.00146e+06 |     0.646  |           600 |             0 |
| GSE214391 | Selenite_1mM_1h                    | unit B     | unit A    |   3.00086e+06 |      0.4609 |   3.00147e+06 |     0.2613 |           610 |             0 |
| GSE281821 | WT_KT2440tel                       | unit B     | unit A    |   3.001e+06   |      0.0784 |   3.00144e+06 |     0.0508 |           440 |             0 |
| GSE281821 | ppGpp0_mutant                      | unit B     | unit A    |   3.00101e+06 |      0.1574 |   3.00109e+06 |     0.0492 |            80 |             1 |
| GSE287362 | Liquid_M9_citrate_12h_control      | unit B     | unit A    |   3.00106e+06 |      0.1578 | nan           |     0      |           nan |           nan |
| GSE287362 | Liquid_M9_citrate_24h_control      | unit B     | unit A    |   3.00106e+06 |      0.8015 |   3.00139e+06 |     0.216  |           330 |             0 |
| GSE287362 | Solid_surface_M9_citrate_12h       | unit B     | unit A    |   3.00106e+06 |      2.0365 |   3.00091e+06 |     0.5455 |          -150 |             0 |
| GSE287362 | Solid_surface_M9_citrate_24h       | unit B     | unit A    |   3.00106e+06 |      0.1656 |   3.001e+06   |     0.2662 |           -60 |             1 |
| GSE322955 | M9_glucose                         | unit B     | unit A    |   3.00132e+06 |      0.0272 |   3.00108e+06 |     0.0888 |          -240 |             0 |
| GSE322955 | M9_glucose_NaCl                    | unit B     | unit A    |   3.00107e+06 |      1.0418 |   3.00122e+06 |     0.2934 |           150 |             1 |
| GSE333645 | Gluconate                          | unit B     | unit A    |   3.00151e+06 |      0.0195 |   3.00134e+06 |     0.1757 |          -170 |             0 |
| GSE333645 | R3HB                               | unit B     | unit A    |   3.00102e+06 |      0.0223 |   3.00134e+06 |     0.0704 |           320 |             0 |
| GSE333645 | RBDO                               | unit B     | unit A    |   3.00099e+06 |      0.0416 |   3.00134e+06 |     0.1657 |           350 |             0 |
| GSE85475  | NaCl_60min                         | unit B     | unit A    |   3.00104e+06 |      6.3967 |   3.00113e+06 |     0.5884 |            90 |             1 |
| GSE85475  | NaCl_7min                          | unit B     | unit A    |   3.00108e+06 |     13.8292 |   3.00113e+06 |     0.3715 |            50 |             1 |
| GSE85475  | WT_control_0min                    | unit B     | unit A    |   3.00095e+06 |      0.1165 |   3.00106e+06 |     0.168  |           110 |             0 |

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
| GSE85475    | WT_control_0min                    |   3 | True       |       0.1302 |      0.044  |        0.0082 |      0      |     0.0117 |       0.0469 |             21.6667 |
| HNS_protein | WT_noplasmid                       |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |             81      |
| HNS_protein | WT_pCAR1                           |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |            132.5    |
| HNS_protein | turA_noplasmid                     |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |            130      |
| HNS_protein | turA_pCAR1                         |   2 | False      |       0      |      0      |        0      |      0      |     0      |       0      |            401.5    |

Where each strand turns over (half of its own range in the gap +/- 200 bp):

| study     | group                              | minus_is   | plus_is   |   minus_turn |   minus_max |   plus_turn |   plus_max |   turn_gap_bp | both_inside   |
|:----------|:-----------------------------------|:-----------|:----------|-------------:|------------:|------------:|-----------:|--------------:|:--------------|
| ALE       | galETKM_A5                         | unit A     | unit B    |  4.6019e+06  |      0.3876 | 4.60207e+06 |     0.0402 |           170 | True          |
| ALE       | galETKM_A6                         | unit A     | unit B    |  4.6019e+06  |     14.8585 | 4.60214e+06 |     5.1602 |           240 | True          |
| ALE       | galETKM_A8                         | unit A     | unit B    |  4.6019e+06  |      0.5826 | 4.60211e+06 |     0.1064 |           210 | True          |
| ALE       | xylD_A1                            | unit A     | unit B    |  4.60189e+06 |      0.4709 | 4.60205e+06 |     0.041  |           160 | True          |
| ALE       | xylD_A2                            | unit A     | unit B    |  4.60236e+06 |      0.3518 | 4.60212e+06 |     0.0301 |          -240 | False         |
| ALE       | xylD_A3                            | unit A     | unit B    |  4.60236e+06 |      0.1913 | 4.60215e+06 |     0.0284 |          -210 | False         |
| ALE       | xylD_A4                            | unit A     | unit B    |  4.60236e+06 |      0.2484 | 4.60212e+06 |     0.038  |          -240 | False         |
| GSE118554 | Citrate_sole_carbon                | unit A     | unit B    |  4.60197e+06 |      0.5872 | 4.60209e+06 |     0.2529 |           120 | True          |
| GSE118554 | Glucose_sole_carbon_control        | unit A     | unit B    |  4.60227e+06 |      0.1665 | 4.60204e+06 |     0.1682 |          -230 | False         |
| GSE149827 | Evolved_glucose_M9                 | unit A     | unit B    |  4.60191e+06 |      1.1757 | 4.60208e+06 |     0.452  |           170 | True          |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | unit A     | unit B    |  4.60186e+06 |      0.5501 | 4.60216e+06 |     0.1792 |           300 | False         |
| GSE149827 | WT_glucose_M9_external_reference   | unit A     | unit B    |  4.60191e+06 |      0.5761 | 4.60207e+06 |     0.1198 |           160 | True          |
| GSE214391 | LB_control                         | unit A     | unit B    |  4.60171e+06 |      8.3036 | 4.60229e+06 |     2.5756 |           580 | False         |
| GSE214391 | Selenite_1mM_1h                    | unit A     | unit B    |  4.60171e+06 |      1.7862 | 4.60186e+06 |     0.2438 |           150 | False         |
| GSE281821 | WT_KT2440tel                       | unit A     | unit B    |  4.60189e+06 |      0.6628 | 4.60219e+06 |     0.1251 |           300 | False         |
| GSE281821 | ppGpp0_mutant                      | unit A     | unit B    |  4.6019e+06  |      0.8002 | 4.6022e+06  |     0.2063 |           300 | False         |
| GSE287362 | Liquid_M9_citrate_12h_control      | unit A     | unit B    |  4.60236e+06 |      0.6068 | 4.60218e+06 |     0.4332 |          -180 | False         |
| GSE287362 | Liquid_M9_citrate_24h_control      | unit A     | unit B    |  4.60236e+06 |      0.3762 | 4.60187e+06 |     0.3206 |          -490 | False         |
| GSE287362 | Solid_surface_M9_citrate_12h       | unit A     | unit B    |  4.60195e+06 |      0.6296 | 4.60186e+06 |     2.9456 |           -90 | False         |
| GSE287362 | Solid_surface_M9_citrate_24h       | unit A     | unit B    |  4.60194e+06 |      0.4906 | 4.60214e+06 |     0.195  |           200 | True          |
| GSE322955 | M9_glucose                         | unit A     | unit B    |  4.60193e+06 |      0.9642 | 4.60206e+06 |     0.271  |           130 | True          |
| GSE322955 | M9_glucose_NaCl                    | unit A     | unit B    |  4.60194e+06 |      1.0614 | 4.60208e+06 |     1.2896 |           140 | True          |
| GSE333645 | Gluconate                          | unit A     | unit B    |  4.60189e+06 |      0.7851 | 4.60235e+06 |     0.0434 |           460 | False         |
| GSE333645 | R3HB                               | unit A     | unit B    |  4.60186e+06 |      0.9964 | 4.60207e+06 |     0.0325 |           210 | False         |
| GSE333645 | RBDO                               | unit A     | unit B    |  4.60188e+06 |      0.4229 | 4.60232e+06 |     0.0146 |           440 | False         |
| GSE85475  | NaCl_60min                         | unit A     | unit B    |  4.60188e+06 |      1.8391 | 4.60209e+06 |     1.6647 |           210 | False         |
| GSE85475  | NaCl_7min                          | unit A     | unit B    |  4.6019e+06  |      0.7651 | 4.60209e+06 |     2.258  |           190 | True          |
| GSE85475  | WT_control_0min                    | unit A     | unit B    |  4.60191e+06 |      0.2421 | 4.60169e+06 |     0.0757 |          -220 | False         |

Figure: `gap_K2.png`.

## What this cannot say

- A coverage transition is not a transcription start site. It is equally consistent with an RNA processing site, and these are not capped RNAs. 5'-end mapping (RACE, dRNA-seq, Cappable-seq) is what would settle it.

- Single-end libraries give one end of each fragment, so their profiles are shifted by up to a read length. The paired studies (ALE, GSE149827, GSE322955, GSE333645, HNS_protein) are the ones to read for position.

- Fragment counts over these gaps are small in several groups; `n_frag_window_all` is printed beside every profile and in the tables for that reason.

Tables: `per_sample.tsv`, `per_group.tsv`, `profiles.tsv`, `transitions.tsv`.

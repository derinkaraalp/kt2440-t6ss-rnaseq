# GSE281821 recount summary

Strandedness call: **-s 2** (reverse stranded (RF / dUTP))

## Strandedness (featureCounts assigned pairs)

| sample      |   assigned_s0 |   assigned_s1 |   assigned_s2 |   frac_s1 |   frac_s2 |   call |
|:------------|--------------:|--------------:|--------------:|----------:|----------:|-------:|
| SRR31337015 |       4340482 |        170978 |       4234370 |    0.0388 |    0.9612 |      2 |
| SRR31337016 |       4543559 |        124400 |       4480520 |    0.027  |    0.973  |      2 |
| SRR31337012 |       4680667 |        124659 |       4607779 |    0.0263 |    0.9737 |      2 |
| SRR31337013 |       4641410 |        130215 |       4564949 |    0.0277 |    0.9723 |      2 |
| SRR31337014 |       3550996 |        113233 |       3477200 |    0.0315 |    0.9685 |      2 |
| SRR31337017 |       4595577 |        135612 |       4506651 |    0.0292 |    0.9708 |      2 |

## QC

| sample      |   read_pairs_raw |   read_pairs_trimmed |   bowtie2_overall_% |   concordant_1x_% |   assigned_s0_% |   assigned_s2_% |
|:------------|-----------------:|---------------------:|--------------------:|------------------:|----------------:|----------------:|
| SRR31337015 |          4881924 |              4691456 |               99.12 |             82.17 |           92.52 |           90.26 |
| SRR31337016 |          5063508 |              4868584 |               99.29 |             75.04 |           93.32 |           92.03 |
| SRR31337012 |          5155058 |              4954541 |               99.39 |             65.63 |           94.47 |           93    |
| SRR31337013 |          5282433 |              5064489 |               98.95 |             83.1  |           91.65 |           90.14 |
| SRR31337014 |          4013584 |              3848523 |               98.5  |             80.95 |           92.27 |           90.35 |
| SRR31337017 |          5170494 |              4977285 |               99.14 |             70    |           92.33 |           90.54 |

All samples at or above 90 % overall alignment.

## Reproduction of the earlier Colab run (-s 0, prev_indep_s0_log2fc)

Expected: small differences only (pseudogenes are now counted, which shifts size factors slightly). A large difference means something else changed.

Targets compared: 54; max |log2FC difference|: 0.159; median: 0.001

Targets with |difference| > 0.2:

none

## K2 / K3 genes

| cluster   | gene           | old_locus_tag   | biotype        | strand   |   baseMean_s2 |   prev_indep_s0_log2fc |   log2fc_s0 |   padj_s0 |   log2fc_s2 |    padj_s2 |   log2fc_s2_Q10 |   padj_s2_Q10 |   mapq10_retained_% |   antisense_% |
|:----------|:---------------|:----------------|:---------------|:---------|--------------:|-----------------------:|------------:|----------:|------------:|-----------:|----------------:|--------------:|--------------------:|--------------:|
| K2        | tssM2          | PP_4071         | protein_coding | -        |        145    |                -0.0278 |     -0.0274 |  0.907    |     -0.221  |   0.395    |         -0.215  |      0.409    |                99.7 |          48.7 |
| K2        | tssA2          | PP_4072         | protein_coding | -        |         41.8  |                 0.43   |      0.431  |  0.171    |      0.336  |   0.323    |          0.351  |      0.299    |                99.6 |          11.2 |
| K2        | VasI2          | PP_4073         | protein_coding | -        |         42    |                 0.0436 |      0.0442 |  0.922    |      0.0405 |   0.925    |          0.0433 |      0.921    |               100   |           1.2 |
| K2        | tssB2          | PP_4074         | protein_coding | +        |         11.3  |                -0.264  |     -0.105  |  0.864    |      0.234  |   0.714    |          0.284  |      0.65     |                98.5 |          22.7 |
| K2        | tssC2*         | PP_4075         | pseudogene     | +        |         33.1  |               nan      |      0.0608 |  0.884    |     -0.206  |   0.608    |         -0.203  |      0.613    |               100   |          22.9 |
| K2        | tssE2          | PP_4076         | protein_coding | +        |        nan    |                 0.469  |      0.465  |  0.619    |    nan      | nan        |        nan      |    nan        |               100   |          69   |
| K2        | tssF2          | PP_4077         | protein_coding | +        |          4.36 |                 0.52   |      0.52   |  0.0734   |      0.943  |   0.312    |          0.946  |      0.309    |               100   |          92.9 |
| K2        | tssG2          | PP_4078         | protein_coding | +        |          1.87 |                 0.333  |      0.333  |  0.548    |     -0.286  |   0.855    |         -0.283  |    nan        |               100   |          88.5 |
| K2        | tssJ2          | PP_4079         | protein_coding | +        |          2.12 |                 0.0496 |      0.0501 |  0.945    |     -0.731  |   0.609    |         -0.727  |    nan        |               100   |          83.1 |
| K2        | tssK2          | PP_4080         | protein_coding | +        |          6.36 |                 0.408  |      0.409  |  0.471    |      0.312  |   0.718    |          0.316  |      0.713    |               100   |          58.2 |
| K2        | tssL2          | PP_4081         | protein_coding | +        |          5.04 |                -0.169  |     -0.168  |  0.74     |     -0.46   |   0.637    |         -0.471  |      0.632    |                93.3 |          76   |
| K2        | tssD2 / hcp2   | PP_4082         | protein_coding | +        |         23.4  |                -1.24   |     -1.26   |  2.19e-05 |     -2.41   |   8.59e-08 |         -2.49   |      0.000121 |                46.1 |          47.8 |
| K2        | vgrG2* / tssI2 | PP_4083         | pseudogene     | +        |          4.46 |               nan      |      0.203  |  0.75     |      0.119  |   0.912    |         -0.0716 |      0.952    |                78.6 |          63.6 |
| K2        |                | PP_4084         | protein_coding | +        |        nan    |               nan      |     -0.604  |  0.3      |    nan      | nan        |        nan      |    nan        |               100   |          91.9 |
| K2        | Tke4           | PP_4085         | protein_coding | +        |         90.2  |                -0.761  |     -0.761  |  0.00115  |     -1.53   |   1.06e-07 |         -1.52   |      2.28e-07 |                97.8 |          39.5 |
| K3        |                | PP_2610         | protein_coding | -        |          4.06 |               nan      |      0.857  |  0.065    |      0.523  |   0.607    |          0.526  |      0.605    |               100   |          84   |
| K3        |                | PP_2611         | protein_coding | -        |          8    |               nan      |      0.483  |  0.299    |     -0.78   |   0.267    |         -1.05   |      0.155    |                93.8 |          62.5 |
| K3        | Tke5           | PP_2612         | protein_coding | -        |         18.4  |                -0.0868 |     -0.0863 |  0.858    |     -0.405  |   0.406    |         -0.782  |      0.274    |                42.9 |          36.4 |
| K3        |                | PP_2613         | protein_coding | -        |          4.47 |               nan      |     -0.183  |  0.812    |      0.17   |   0.876    |          0.173  |      0.875    |               100   |          54.4 |
| K3        | vgrG3 / tssI3  | PP_2614         | protein_coding | -        |          9.27 |                -0.0102 |     -0.0103 |  0.988    |     -0.844  |   0.233    |         -1.08   |      0.152    |                89.5 |          47.7 |
| K3        | tssD3 / hcp3   | PP_2615         | protein_coding | -        |         23.4  |                -1.42   |     -1.42   |  4.74e-06 |     -2.63   |   1.1e-08  |         -2.48   |      3.77e-05 |                55   |          49.5 |
| K3        | tssL3          | PP_2616         | protein_coding | -        |          4.64 |                 0.272  |      0.273  |  0.597    |     -0.646  |   0.489    |         -0.369  |      0.72     |                89.3 |          81.2 |
| K3        | tssK3          | PP_2617         | protein_coding | -        |          7.32 |                 0.306  |      0.307  |  0.56     |     -1.02   |   0.149    |         -0.97   |      0.172    |                97.8 |          52.6 |
| K3        | tssJ3          | PP_2618         | protein_coding | -        |          1.94 |                -0.265  |     -0.265  |  0.699    |     -0.0482 |   0.975    |         -0.0453 |    nan        |               100   |          79.7 |
| K3        | Fha3           | PP_2619         | protein_coding | -        |          2.35 |                -0.171  |     -0.17   |  0.834    |     -0.386  |   0.783    |         -0.383  |    nan        |               100   |          74.5 |
| K3        | tssG3          | PP_2620         | protein_coding | -        |          3.92 |                -0.972  |     -0.972  |  0.231    |     -0.936  |   0.37     |         -0.932  |      0.371    |               100   |          39.5 |
| K3        | tssF3          | PP_2621         | protein_coding | -        |          5.25 |                -0.749  |     -0.749  |  0.0315   |     -1.33   |   0.125    |         -1.33   |      0.125    |               100   |          85.4 |
| K3        | tssE3          | PP_2622         | protein_coding | -        |        nan    |                 0.252  |      0.253  |  0.87     |    nan      | nan        |        nan      |    nan        |               100   |          38.5 |
| K3        | tssC3          | PP_2623         | protein_coding | -        |         25.2  |                -0.518  |     -0.518  |  0.176    |     -0.807  |   0.0483   |         -0.803  |      0.0492   |               100   |          20.1 |
| K3        | tssB3          | PP_2624         | protein_coding | -        |          8.19 |                -0.0301 |     -0.03   |  0.976    |     -0.0179 |   0.983    |         -0.0141 |      0.986    |               100   |           3.8 |
| K3        | VasI3          | PP_2625         | protein_coding | +        |          8.88 |                -0.299  |     -0.299  |  0.679    |     -0.354  |   0.627    |         -0.352  |      0.629    |               100   |           1.8 |
| K3        | tssA3          | PP_2626         | protein_coding | +        |         10.7  |                -0.348  |     -0.347  |  0.55     |     -0.178  |   0.784    |         -0.175  |      0.788    |               100   |          16.7 |
| K3        | tssM3          | PP_2627         | protein_coding | +        |        122    |                 1.41   |      1.41   |  2.35e-15 |      0.027  |   0.918    |          0.0266 |      0.922    |                99.9 |          72   |

### Significance (padj < 0.05) or direction changed: s0 -> s2

| cluster   | gene   | old_locus_tag   |   log2fc_s0 |   padj_s0 |   log2fc_s2 |   padj_s2 | change              |
|:----------|:-------|:----------------|------------:|----------:|------------:|----------:|:--------------------|
| K2        | tssB2  | PP_4074         |     -0.105  |  0.864    |       0.234 |    0.714  | direction flipped   |
| K2        | tssC2* | PP_4075         |      0.0608 |  0.884    |      -0.206 |    0.608  | direction flipped   |
| K2        | tssG2  | PP_4078         |      0.333  |  0.548    |      -0.286 |    0.855  | direction flipped   |
| K2        | tssJ2  | PP_4079         |      0.0501 |  0.945    |      -0.731 |    0.609  | direction flipped   |
| K3        |        | PP_2611         |      0.483  |  0.299    |      -0.78  |    0.267  | direction flipped   |
| K3        |        | PP_2613         |     -0.183  |  0.812    |       0.17  |    0.876  | direction flipped   |
| K3        | tssL3  | PP_2616         |      0.273  |  0.597    |      -0.646 |    0.489  | direction flipped   |
| K3        | tssK3  | PP_2617         |      0.307  |  0.56     |      -1.02  |    0.149  | direction flipped   |
| K3        | tssF3  | PP_2621         |     -0.749  |  0.0315   |      -1.33  |    0.125  | significance lost   |
| K3        | tssC3  | PP_2623         |     -0.518  |  0.176    |      -0.807 |    0.0483 | significance gained |
| K3        | tssM3  | PP_2627         |      1.41   |  2.35e-15 |       0.027 |    0.918  | significance lost   |

### Significance or direction changed: s2 -> s2_Q10 (MAPQ >= 10)

| cluster   | gene           | old_locus_tag   |   log2fc_s2 |   padj_s2 |   log2fc_s2_Q10 |   padj_s2_Q10 | change            |
|:----------|:---------------|:----------------|------------:|----------:|----------------:|--------------:|:------------------|
| K2        | vgrG2* / tssI2 | PP_4083         |       0.119 |     0.912 |         -0.0716 |         0.952 | direction flipped |

### Sense / antisense raw pair counts (sum over all samples)

| cluster   | gene           | old_locus_tag   | strand   |   raw_total_s0 |   sense_raw |   antisense_raw |   antisense_% |
|:----------|:---------------|:----------------|:---------|---------------:|------------:|----------------:|--------------:|
| K2        | tssM2          | PP_4071         | -        |           1652 |         872 |             829 |          48.7 |
| K2        | tssA2          | PP_4072         | -        |            286 |         254 |              32 |          11.2 |
| K2        | VasI2          | PP_4073         | -        |            257 |         254 |               3 |           1.2 |
| K2        | tssB2          | PP_4074         | +        |             88 |          68 |              20 |          22.7 |
| K2        | tssC2*         | PP_4075         | +        |            256 |         199 |              59 |          22.9 |
| K2        | tssE2          | PP_4076         | +        |             29 |           9 |              20 |          69   |
| K2        | tssF2          | PP_4077         | +        |            376 |          27 |             352 |          92.9 |
| K2        | tssG2          | PP_4078         | +        |             95 |          11 |              85 |          88.5 |
| K2        | tssJ2          | PP_4079         | +        |             76 |          13 |              64 |          83.1 |
| K2        | tssK2          | PP_4080         | +        |             91 |          38 |              53 |          58.2 |
| K2        | tssL2          | PP_4081         | +        |            124 |          30 |              95 |          76   |
| K2        | tssD2 / hcp2   | PP_4082         | +        |            269 |         141 |             129 |          47.8 |
| K2        | vgrG2* / tssI2 | PP_4083         | +        |             77 |          28 |              49 |          63.6 |
| K2        |                | PP_4084         | +        |             86 |           7 |              79 |          91.9 |
| K2        | Tke4           | PP_4085         | +        |            907 |         551 |             359 |          39.5 |
| K3        |                | PP_2610         | -        |            109 |          25 |             131 |          84   |
| K3        |                | PP_2611         | -        |            127 |          48 |              80 |          62.5 |
| K3        | Tke5           | PP_2612         | -        |            175 |         112 |              64 |          36.4 |
| K3        |                | PP_2613         | -        |             57 |          26 |              31 |          54.4 |
| K3        | vgrG3 / tssI3  | PP_2614         | -        |            108 |          57 |              52 |          47.7 |
| K3        | tssD3 / hcp3   | PP_2615         | -        |            275 |         140 |             137 |          49.5 |
| K3        | tssL3          | PP_2616         | -        |            147 |          28 |             121 |          81.2 |
| K3        | tssK3          | PP_2617         | -        |             95 |          45 |              50 |          52.6 |
| K3        | tssJ3          | PP_2618         | -        |             59 |          12 |              47 |          79.7 |
| K3        | Fha3           | PP_2619         | -        |             55 |          14 |              41 |          74.5 |
| K3        | tssG3          | PP_2620         | -        |             38 |          23 |              15 |          39.5 |
| K3        | tssF3          | PP_2621         | -        |            205 |          31 |             182 |          85.4 |
| K3        | tssE3          | PP_2622         | -        |             13 |           8 |               5 |          38.5 |
| K3        | tssC3          | PP_2623         | -        |            189 |         151 |              38 |          20.1 |
| K3        | tssB3          | PP_2624         | -        |             52 |          50 |               2 |           3.8 |
| K3        | VasI3          | PP_2625         | +        |             55 |          54 |               1 |           1.8 |
| K3        | tssA3          | PP_2626         | +        |             78 |          65 |              13 |          16.7 |
| K3        | tssM3          | PP_2627         | +        |           2058 |         742 |            1911 |          72   |

## hcp2 / hcp3 raw pair counts: all vs MAPQ >= 10

| gene   | sample      | group         |   raw_all |   raw_mapq10 |
|:-------|:------------|:--------------|----------:|-------------:|
| hcp2   | SRR31337015 | WT_KT2440tel  |        36 |           17 |
| hcp2   | SRR31337016 | WT_KT2440tel  |        45 |           22 |
| hcp2   | SRR31337012 | WT_KT2440tel  |        37 |           16 |
| hcp2   | SRR31337013 | ppGpp0_mutant |        11 |            4 |
| hcp2   | SRR31337014 | ppGpp0_mutant |         4 |            3 |
| hcp2   | SRR31337017 | ppGpp0_mutant |         8 |            3 |
| hcp3   | SRR31337015 | WT_KT2440tel  |        37 |           21 |
| hcp3   | SRR31337016 | WT_KT2440tel  |        44 |           19 |
| hcp3   | SRR31337012 | WT_KT2440tel  |        39 |           25 |
| hcp3   | SRR31337013 | ppGpp0_mutant |         7 |            4 |
| hcp3   | SRR31337014 | ppGpp0_mutant |         5 |            4 |
| hcp3   | SRR31337017 | ppGpp0_mutant |         8 |            4 |

Full table: `t6ss_comparison.tsv`; per-gene DE tables: `de/`. Follow-up checks (pipeline/strand_checks.py): `checks/`. Interpretation: `NOTES.md`.

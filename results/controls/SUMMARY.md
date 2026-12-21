# T10: matched controls for the two 'both units up' supports

T9 left that pattern resting on ALE1 (cross-study) and HNS1 (unstranded). Both of João's contrasts are also mis-designed in a way the same BioProjects can fix. Script: `pipeline/controls.py`; samples and contrasts: `config/controls_samples.tsv`, `config/controls_contrasts.tsv`. DESeq2 settings as in T1/T2/T9 (PyDESeq2 0.5.2, design ~group, no shrinkage).

## Contrasts

| pair_id   | study       | contrast                       | question                                                      |
|:----------|:------------|:-------------------------------|:--------------------------------------------------------------|
| H1        | HNS_protein | turA_pCAR1 vs WT_pCAR1         | turA deletion, pCAR1 present in both arms                     |
| H2        | HNS_protein | turA_noplasmid vs WT_noplasmid | turA deletion, no plasmid in either arm                       |
| H3        | HNS_protein | WT_pCAR1 vs WT_noplasmid       | pCAR1 carriage alone, turA intact in both arms                |
| H4        | HNS_protein | turA_pCAR1 vs WT_noplasmid     | Joao's HNS1: both variables change at once                    |
| L1        | ALE         | galETKM_A6 vs galETKM_A5+A8    | is K3 specific to the A6 lineage?                             |
| L2        | ALE         | galETKM vs xylD                | galactose vs xylose evolution background                      |
| L3        | ALE         | galETKM_A6 vs xylD             | A6 against the other engineered background                    |
| L4        | ALE         | galETKM_A5+A8 vs xylD          | does the galETKM background itself carry K3, with A6 removed? |
| L5        | ALE         | galETKM_A5 vs galETKM_A8       | sister-lineage placebo: L1's shape with no A6 in it           |
| L6        | ALE         | xylD_A1 vs xylD_A2+A3          | the same placebo in the other background                      |

## Strandedness and QC, over every sample now counted

| study       | call   |   samples | frac_s2 range   | aligned_%   |
|:------------|:-------|----------:|:----------------|:------------|
| ALE         | -s 2   |        14 | 0.942-0.957     | 97.73-99.43 |
| HNS_protein | -s 0   |         8 | 0.498-0.502     | 91.96-97.50 |

## Verdict per contrast (K3)

A unit counts as 'up' when more than half of the genes DESeq2 could test are significantly up (padj < 0.05). For the unstranded study the counts are over all reads, so 'up' there does not distinguish sense from antisense.

Read the verdict together with the last three columns. `genome padj<0.05 %` is how much of the transcriptome is moving in that contrast at all; where it is large, 'significantly up' is weak on its own. `K3 excess over flank` is the K3 median minus the median of the 25 genes on each side, and `its percentile` ranks that excess against the same statistic for every contiguous block of the same size in the genome - so a K3 rise that its whole neighbourhood shares does not pass for a K3 effect. For a stranded study these three columns are computed on the SENSE table, like the verdict they qualify; `context.tsv` keeps the -s 0 values in its `*_s0` columns. An earlier version used -s 0 for every study.

`K1 up` is the functional cluster PP_3088-3110, which is not part of the K2/K3 question. It is in the table because if all three T6SS clusters move together, 'something acting at the K2/K3 gaps' is the wrong description of the contrast.

| pair_id   | contrast                       | reads            | unitA_up/tested   | unitB_up/tested   | K3 verdict                               | K2 A/B up   | K1 up   |   genome padj<0.05 % |   K3 excess over flank |   its percentile |
|:----------|:-------------------------------|:-----------------|:------------------|:------------------|:-----------------------------------------|:------------|:--------|---------------------:|-----------------------:|-----------------:|
| H1        | turA_pCAR1 vs WT_pCAR1         | all (unstranded) | 2/3               | 9/15              | both units up                            | 2/3, 5/12   | 6/22    |                 43   |                  0.241 |             77.8 |
| H2        | turA_noplasmid vs WT_noplasmid | all (unstranded) | 1/3               | 0/15              | no unit-level rise (1 single gene(s) up) | 1/3, 0/12   | 7/22    |                  9.1 |                  0.356 |             90.6 |
| H3        | WT_pCAR1 vs WT_noplasmid       | all (unstranded) | 3/3               | 2/15              | unit A up, unit B not                    | 1/3, 2/12   | 2/22    |                 20.5 |                  0.239 |             82.3 |
| H4        | turA_pCAR1 vs WT_noplasmid     | all (unstranded) | 3/3               | 12/15             | both units up                            | 2/3, 10/12  | 16/22   |                 61.9 |                  0.624 |             87.4 |
| L1        | galETKM_A6 vs galETKM_A5+A8    | sense            | 3/3               | 15/15             | both units up                            | 3/3, 11/12  | 18/22   |                 23.1 |                  4.927 |             99.9 |
| L2        | galETKM vs xylD                | sense            | 3/3               | 15/15             | both units up                            | 3/3, 10/12  | 1/22    |                 49.4 |                  3.105 |             99.7 |
| L3        | galETKM_A6 vs xylD             | sense            | 3/3               | 15/15             | both units up                            | 3/3, 11/12  | 15/22   |                 52.9 |                  4.702 |             99.8 |
| L4        | galETKM_A5+A8 vs xylD          | sense            | 0/3               | 0/14              | flat                                     | 0/3, 0/11   | 0/22    |                 40.5 |                 -0.128 |             28   |
| L5        | galETKM_A5 vs galETKM_A8       | sense            | 0/3               | 0/12              | flat                                     | 0/3, 0/10   | 2/22    |                 33.2 |                 -0.168 |             21   |
| L6        | xylD_A1 vs xylD_A2+A3          | sense            | 0/3               | 0/13              | flat                                     | 0/3, 0/11   | 13/22   |                 11.6 |                  0.117 |             79.3 |

## The crossed design, fitted as one model

Each pairwise contrast above uses four of the eight samples and leaves two residual degrees of freedom; PyDESeq2 says so in its own log. H4 is also not an independent contrast: in a 2x2 that telescopes through WT_pCAR1, H4 = H1 + H3 by construction. Fitting all eight samples at once with the design below gives each main effect five residual degrees of freedom and separates the two variables. `genome_percentile` places the unit's median in that effect's own genome-wide distribution. The last block is the INTERACTION, `~turA + plasmid + turA:plasmid`: that model is the saturated four-group model and leaves the same residual degrees of freedom, so the interaction is estimable after all. Its coefficient is (turA effect with pCAR1) - (turA effect without), i.e. H1 - H2; the baselines are forced (turA:wt, plasmid:none) so the sign does not depend on the order of rows in the sample sheet. Read `n_padj<0.05` beside the median: an additive main effect averages over this term, so where the interaction is large the main effect is not the effect in either background.

| study       | effect         | design                         | cluster   | unit   |   n_tested |   median_log2fc |   n_up |   n_padj<0.05 |   genome_percentile |
|:------------|:---------------|:-------------------------------|:----------|:-------|-----------:|----------------:|-------:|--------------:|--------------------:|
| HNS_protein | plasmid_main   | ~turA + plasmid                | K3        | A      |          3 |           1.48  |      3 |             3 |                95.5 |
| HNS_protein | plasmid_main   | ~turA + plasmid                | K3        | B      |         15 |           1.071 |     11 |            12 |                90.3 |
| HNS_protein | plasmid_main   | ~turA + plasmid                | K2        | A      |          3 |           0.151 |      1 |             1 |                60.7 |
| HNS_protein | plasmid_main   | ~turA + plasmid                | K2        | B      |         12 |           0.925 |     10 |            11 |                87.3 |
| HNS_protein | plasmid_main   | ~turA + plasmid                | K1        | all    |         22 |           0.203 |      8 |            10 |                62.6 |
| HNS_protein | turA_main      | ~turA + plasmid                | K3        | A      |          3 |           0.72  |      2 |             2 |                91.1 |
| HNS_protein | turA_main      | ~turA + plasmid                | K3        | B      |         15 |           0.457 |      3 |             3 |                82.8 |
| HNS_protein | turA_main      | ~turA + plasmid                | K2        | A      |          3 |           0.864 |      2 |             2 |                93.7 |
| HNS_protein | turA_main      | ~turA + plasmid                | K2        | B      |         12 |           0.251 |      2 |             2 |                69.1 |
| HNS_protein | turA_main      | ~turA + plasmid                | K1        | all    |         22 |           0.48  |     10 |            10 |                83.8 |
| HNS_protein | turA_x_plasmid | ~turA + plasmid + turA:plasmid | K3        | A      |          3 |          -0.027 |      0 |             0 |                51.1 |
| HNS_protein | turA_x_plasmid | ~turA + plasmid + turA:plasmid | K3        | B      |         15 |           0.843 |      1 |             1 |                86.5 |
| HNS_protein | turA_x_plasmid | ~turA + plasmid + turA:plasmid | K2        | A      |          3 |           0.205 |      0 |             0 |                63.1 |
| HNS_protein | turA_x_plasmid | ~turA + plasmid + turA:plasmid | K2        | B      |         12 |           0.799 |      1 |             1 |                85.4 |
| HNS_protein | turA_x_plasmid | ~turA + plasmid + turA:plasmid | K1        | all    |         22 |          -0.333 |      0 |             5 |                35.2 |

## Genotype check

The deletion the study claims, read off the counts themselves (CPM per sample):

|                                                   | WT_noplasmid   | WT_pCAR1     | turA_noplasmid   | turA_pCAR1   |
|:--------------------------------------------------|:---------------|:-------------|:-----------------|:-------------|
| ('HNS_protein', 'turA (PP_1366, mvaT) [PP_1366]') | 468.2, 467.8   | 595.3, 630.7 | 0.2, 0.6         | 9.0, 0.9     |

## How big is the move each contrast sits in

| pair_id   | contrast                       |   genes_tested |   padj<0.05_% |   |log2FC|>1_% |   genome_median_log2FC |   K3_cluster_median_log2FC |   K3_flank_median_log2FC |   K3_excess_over_flank |   K3_excess_percentile |   K2_excess_over_flank |   K2_excess_percentile |
|:----------|:-------------------------------|---------------:|--------------:|---------------:|-----------------------:|---------------------------:|-------------------------:|-----------------------:|-----------------------:|-----------------------:|-----------------------:|
| H1        | turA_pCAR1 vs WT_pCAR1         |           5713 |          43   |           11.9 |                   0.02 |                       0.77 |                     0.52 |                   0.24 |                   77.8 |                   0.6  |                   96.2 |
| H2        | turA_noplasmid vs WT_noplasmid |           5704 |           9.1 |           12.6 |                  -0    |                       0.05 |                    -0.3  |                   0.36 |                   90.6 |                  -0.24 |                   16.3 |
| H3        | WT_pCAR1 vs WT_noplasmid       |           5710 |          20.5 |           11.8 |                  -0.01 |                       0.69 |                     0.45 |                   0.24 |                   82.3 |                   0.16 |                   72.8 |
| H4        | turA_pCAR1 vs WT_noplasmid     |           5713 |          61.9 |           33.4 |                  -0.01 |                       1.6  |                     0.97 |                   0.62 |                   87.4 |                   0.73 |                   89.6 |
| L1        | galETKM_A6 vs galETKM_A5+A8    |           5686 |          23.1 |           15.3 |                  -0.02 |                       5.01 |                     0.08 |                   4.93 |                   99.9 |                   4.5  |                   99.7 |
| L2        | galETKM vs xylD                |           5702 |          49.4 |           16.5 |                   0.02 |                       2.76 |                    -0.34 |                   3.1  |                   99.7 |                   3.32 |                   99.8 |
| L3        | galETKM_A6 vs xylD             |           5698 |          52.9 |           26.7 |                  -0.03 |                       4.24 |                    -0.46 |                   4.7  |                   99.8 |                   4.76 |                   99.8 |
| L4        | galETKM_A5+A8 vs xylD          |           5700 |          40.5 |           12.3 |                   0    |                      -0.4  |                    -0.27 |                  -0.13 |                   28   |                   0.3  |                   90.2 |
| L5        | galETKM_A5 vs galETKM_A8       |           5662 |          33.2 |            8.5 |                   0    |                      -0.08 |                     0.09 |                  -0.17 |                   21   |                  -0.5  |                    2.6 |
| L6        | xylD_A1 vs xylD_A2+A3          |           5676 |          11.6 |            6   |                  -0.02 |                       0.05 |                    -0.06 |                   0.12 |                   79.3 |                  -0.12 |                   18.7 |

## K3 per gene — the six genes João names, plus PP_2628

| pair_id   | gene    |   log2fc_s0 |   padj_s0 |   log2fc_sense |   padj_sense |   sense_reads |   antisense_% |
|:----------|:--------|------------:|----------:|---------------:|-------------:|--------------:|--------------:|
| H1        | vasI3   |        1.41 |      0    |         nan    |       nan    |           nan |         nan   |
| H1        | tssA3   |        0.58 |      0.01 |         nan    |       nan    |           nan |         nan   |
| H1        | tssM3   |        0.24 |      0.13 |         nan    |       nan    |           nan |         nan   |
| H1        | tke5    |        1.14 |      0    |         nan    |       nan    |           nan |         nan   |
| H1        | hcp3    |        0.14 |      0.76 |         nan    |       nan    |           nan |         nan   |
| H1        | tssB3   |        1.07 |      0    |         nan    |       nan    |           nan |         nan   |
| H1        | PP_2628 |       -0.17 |      0.31 |         nan    |       nan    |           nan |         nan   |
| H2        | vasI3   |        1.5  |      0.03 |         nan    |       nan    |           nan |         nan   |
| H2        | tssA3   |        0.88 |      0.22 |         nan    |       nan    |           nan |         nan   |
| H2        | tssM3   |        0.11 |      0.94 |         nan    |       nan    |           nan |         nan   |
| H2        | tke5    |       -0.1  |      0.96 |         nan    |       nan    |           nan |         nan   |
| H2        | hcp3    |        0.44 |      0.69 |         nan    |       nan    |           nan |         nan   |
| H2        | tssB3   |        0.66 |      0.65 |         nan    |       nan    |           nan |         nan   |
| H2        | PP_2628 |        0.29 |      0.75 |         nan    |       nan    |           nan |         nan   |
| H3        | vasI3   |        1.53 |      0.01 |         nan    |       nan    |           nan |         nan   |
| H3        | tssA3   |        2.85 |      0    |         nan    |       nan    |           nan |         nan   |
| H3        | tssM3   |        0.47 |      0.04 |         nan    |       nan    |           nan |         nan   |
| H3        | tke5    |        0.7  |      0.11 |         nan    |       nan    |           nan |         nan   |
| H3        | hcp3    |       -0.44 |      0.44 |         nan    |       nan    |           nan |         nan   |
| H3        | tssB3   |        0.69 |      0.36 |         nan    |       nan    |           nan |         nan   |
| H3        | PP_2628 |       -0.44 |      0.05 |         nan    |       nan    |           nan |         nan   |
| H4        | vasI3   |        2.96 |      0    |         nan    |       nan    |           nan |         nan   |
| H4        | tssA3   |        3.45 |      0    |         nan    |       nan    |           nan |         nan   |
| H4        | tssM3   |        0.74 |      0    |         nan    |       nan    |           nan |         nan   |
| H4        | tke5    |        1.86 |      0    |         nan    |       nan    |           nan |         nan   |
| H4        | hcp3    |       -0.27 |      0.45 |         nan    |       nan    |           nan |         nan   |
| H4        | tssB3   |        1.79 |      0    |         nan    |       nan    |           nan |         nan   |
| H4        | PP_2628 |       -0.58 |      0    |         nan    |       nan    |           nan |         nan   |
| L1        | vasI3   |        5.93 |      0    |           6    |         0    |          3690 |           0.7 |
| L1        | tssA3   |        5.15 |      0    |           5.85 |         0    |          3260 |           2.7 |
| L1        | tssM3   |        2.7  |      0    |           3.18 |         0    |         13131 |          12.4 |
| L1        | tke5    |        3.66 |      0    |           3.78 |         0    |          1281 |          39.8 |
| L1        | hcp3    |        2.32 |      0    |           5.34 |         0    |          2404 |          33.2 |
| L1        | tssB3   |        4.88 |      0    |           6.69 |         0    |           765 |           7   |
| L1        | PP_2628 |        0.54 |      0.01 |          -0.41 |         0.11 |          5066 |          28   |
| L2        | vasI3   |        4.07 |      0    |           4.14 |         0    |          3962 |           1.2 |
| L2        | tssA3   |        3.39 |      0    |           3.86 |         0    |          3556 |           6   |
| L2        | tssM3   |        1.54 |      0    |           1.89 |         0    |         17736 |          19.7 |
| L2        | tke5    |        1.75 |      0.01 |           1.71 |         0.01 |          1796 |          39.9 |
| L2        | hcp3    |        1.1  |      0.02 |           3.11 |         0    |          2770 |          52.7 |
| L2        | tssB3   |        3.22 |      0    |           4.98 |         0    |           796 |          15.6 |
| L2        | PP_2628 |        0.22 |      0.17 |          -0.07 |         0.67 |         12110 |          17   |
| L3        | vasI3   |        5.61 |      0    |           5.67 |         0    |          3854 |           1.1 |
| L3        | tssA3   |        4.89 |      0    |           5.37 |         0    |          3451 |           4.3 |
| L3        | tssM3   |        2.73 |      0    |           3.18 |         0    |         15423 |          16   |
| L3        | tke5    |        3.11 |      0    |           3.08 |         0    |          1636 |          39.4 |
| L3        | hcp3    |        2.19 |      0    |           4.61 |         0    |          2661 |          44.9 |
| L3        | tssB3   |        4.69 |      0    |           6.53 |         0    |           782 |          12.2 |
| L3        | PP_2628 |        0.54 |      0    |          -0.38 |         0.03 |          8459 |          20.4 |
| L4        | vasI3   |       -0.29 |      0.39 |          -0.29 |         0.42 |           380 |           8   |
| L4        | tssA3   |       -0.23 |      0.43 |          -0.44 |         0.23 |           401 |          34.3 |
| L4        | tssM3   |        0.06 |      0.73 |           0.03 |         0.87 |          6918 |          36.2 |
| L4        | tke5    |       -0.52 |      0.01 |          -0.66 |         0.02 |           675 |          41.3 |
| L4        | hcp3    |       -0.1  |      0.67 |          -0.69 |         0.04 |           475 |          85.6 |
| L4        | tssB3   |       -0.15 |      0.77 |          -0.1  |         0.93 |            45 |          73.8 |
| L4        | PP_2628 |        0.03 |      0.85 |           0.07 |         0.71 |         10695 |           7.2 |
| L5        | vasI3   |       -0.27 |    nan    |          -0.31 |       nan    |           108 |           7.7 |
| L5        | tssA3   |        0.05 |    nan    |          -0.01 |       nan    |           105 |          41   |
| L5        | tssM3   |        0.23 |      0.18 |           0.13 |         0.56 |          2313 |          38.1 |
| L5        | tke5    |        0.18 |      0.74 |           0.61 |         0.3  |           160 |          44.8 |
| L5        | hcp3    |        0.56 |      0.01 |          -0.61 |       nan    |           109 |          89.4 |
| L5        | tssB3   |        0.12 |    nan    |          -0.16 |       nan    |            14 |          73.1 |
| L5        | PP_2628 |        0.2  |      0.33 |           0.29 |         0.09 |          3651 |           7.9 |
| L6        | vasI3   |        0.18 |      0.86 |           0.18 |         0.86 |           176 |           8.8 |
| L6        | tssA3   |       -0.18 |      0.84 |          -0.3  |         0.76 |           215 |          31.5 |
| L6        | tssM3   |       -0.34 |      0.14 |          -0.45 |         0.05 |          3462 |          34   |
| L6        | tke5    |        0.1  |      0.89 |           0.05 |         0.95 |           370 |          40   |
| L6        | hcp3    |       -0.29 |      0.51 |           0.1  |         0.93 |           245 |          85.6 |
| L6        | tssB3   |       -0.58 |      0.66 |           0.47 |       nan    |            17 |          77.3 |
| L6        | PP_2628 |       -0.2  |      0.5  |          -0.24 |         0.45 |          5038 |           6.9 |

## hcp2 and hcp3, all reads next to MAPQ >= 10

The two are 99.4 % identical at protein level and 516 bp each, so reads multi-map between them (CLAUDE.md). The Q10 columns are the same contrast counted with `featureCounts -Q 10` at the study's called strandedness.

| pair_id   | gene   |   log2fc_s0 |   padj_s0 |   log2fc_sense |   padj_sense |   log2fc_sense_q10 |   padj_sense_q10 |   log2fc_q10 |   padj_q10 |   sense_reads |   sense_reads_q10 |   reads_q10 |
|:----------|:-------|------------:|----------:|---------------:|-------------:|-------------------:|-----------------:|-------------:|-----------:|--------------:|------------------:|------------:|
| H1        | hcp3   |        0.14 |      0.76 |         nan    |       nan    |             nan    |           nan    |         0.27 |       0.7  |           nan |               nan |         104 |
| H1        | hcp2   |        0.28 |      0.47 |         nan    |       nan    |             nan    |           nan    |         0.14 |       0.83 |           nan |               nan |         134 |
| H2        | hcp3   |        0.44 |      0.69 |         nan    |       nan    |             nan    |           nan    |         0.68 |       0.62 |           nan |               nan |         100 |
| H2        | hcp2   |        0.56 |      0.57 |         nan    |       nan    |             nan    |           nan    |         0.68 |       0.63 |           nan |               nan |         104 |
| H3        | hcp3   |       -0.44 |      0.44 |         nan    |       nan    |             nan    |           nan    |        -0.35 |       0.73 |           nan |               nan |          83 |
| H3        | hcp2   |       -0.17 |      0.79 |         nan    |       nan    |             nan    |           nan    |         0.03 |       0.98 |           nan |               nan |          99 |
| H4        | hcp3   |       -0.27 |      0.45 |         nan    |       nan    |             nan    |           nan    |        -0.06 |       0.92 |           nan |               nan |         109 |
| H4        | hcp2   |        0.13 |      0.73 |         nan    |       nan    |             nan    |           nan    |         0.19 |       0.74 |           nan |               nan |         127 |
| L1        | hcp3   |        2.32 |      0    |           5.34 |         0    |               5.86 |             0    |       nan    |     nan    |          2404 |               781 |         nan |
| L1        | hcp2   |        2.61 |      0    |           5.25 |         0    |               5.06 |             0    |       nan    |     nan    |          2530 |               937 |         nan |
| L2        | hcp3   |        1.1  |      0.02 |           3.11 |         0    |               3.3  |             0    |       nan    |     nan    |          2770 |               883 |         nan |
| L2        | hcp2   |        1.37 |      0.01 |           3.18 |         0    |               3.52 |             0    |       nan    |     nan    |          2894 |              1043 |         nan |
| L3        | hcp3   |        2.19 |      0    |           4.61 |         0    |               4.83 |             0    |       nan    |     nan    |          2661 |               858 |         nan |
| L3        | hcp2   |        2.54 |      0    |           4.68 |         0    |               5.01 |             0    |       nan    |     nan    |          2772 |               992 |         nan |
| L4        | hcp3   |       -0.1  |      0.67 |          -0.69 |         0.04 |              -1    |             0.06 |       nan    |     nan    |           475 |               127 |         nan |
| L4        | hcp2   |       -0.04 |      0.87 |          -0.53 |         0.09 |              -0.02 |             0.98 |       nan    |     nan    |           486 |               157 |         nan |
| L5        | hcp3   |        0.56 |      0.01 |          -0.61 |       nan    |              -0.58 |           nan    |       nan    |     nan    |           109 |                25 |         nan |
| L5        | hcp2   |        0.42 |      0.11 |          -0.09 |         0.92 |              -0.46 |           nan    |       nan    |     nan    |           122 |                51 |         nan |
| L6        | hcp3   |       -0.29 |      0.51 |           0.1  |         0.93 |              -0.66 |             0.63 |       nan    |     nan    |           245 |                75 |         nan |
| L6        | hcp2   |       -0.18 |      0.74 |           0.29 |         0.75 |              -0.09 |             0.95 |       nan    |     nan    |           241 |                72 |         nan |

## Per unit

| pair_id   | cluster   | unit   |   median_log2fc_s0 |   n_up_s0 |   median_log2fc_sense |   n_tested_sense |   n_up_sense |   antisense_% |
|:----------|:----------|:-------|-------------------:|----------:|----------------------:|-----------------:|-------------:|--------------:|
| H1        | K3        | A      |               0.58 |         2 |                nan    |                0 |            0 |         nan   |
| H1        | K3        | B      |               0.79 |         9 |                nan    |                0 |            0 |         nan   |
| H1        | K2        | A      |               0.83 |         2 |                nan    |                0 |            0 |         nan   |
| H1        | K2        | B      |               0.58 |         5 |                nan    |                0 |            0 |         nan   |
| H1        | K1        | all    |               0.36 |         6 |                nan    |                0 |            0 |         nan   |
| H2        | K3        | A      |               0.88 |         1 |                nan    |                0 |            0 |         nan   |
| H2        | K3        | B      |              -0.05 |         0 |                nan    |                0 |            0 |         nan   |
| H2        | K2        | A      |               0.88 |         1 |                nan    |                0 |            0 |         nan   |
| H2        | K2        | B      |              -0.27 |         0 |                nan    |                0 |            0 |         nan   |
| H2        | K1        | all    |               0.52 |         7 |                nan    |                0 |            0 |         nan   |
| H3        | K3        | A      |               1.53 |         3 |                nan    |                0 |            0 |         nan   |
| H3        | K3        | B      |               0.69 |         2 |                nan    |                0 |            0 |         nan   |
| H3        | K2        | A      |               0.06 |         1 |                nan    |                0 |            0 |         nan   |
| H3        | K2        | B      |               0.57 |         2 |                nan    |                0 |            0 |         nan   |
| H3        | K1        | all    |               0.41 |         2 |                nan    |                0 |            0 |         nan   |
| H4        | K3        | A      |               2.96 |         3 |                nan    |                0 |            0 |         nan   |
| H4        | K3        | B      |               1.51 |        12 |                nan    |                0 |            0 |         nan   |
| H4        | K2        | A      |               1.44 |         2 |                nan    |                0 |            0 |         nan   |
| H4        | K2        | B      |               1.21 |        10 |                nan    |                0 |            0 |         nan   |
| H4        | K1        | all    |               0.77 |        16 |                nan    |                0 |            0 |         nan   |
| L1        | K3        | A      |               5.15 |         3 |                  5.85 |                3 |            3 |           8.9 |
| L1        | K3        | B      |               2.76 |        15 |                  4.8  |               15 |           15 |          33.6 |
| L1        | K2        | A      |               4.59 |         3 |                  4.76 |                3 |            3 |           5.8 |
| L1        | K2        | B      |               2.06 |        11 |                  4.83 |               12 |           11 |          32.8 |
| L1        | K1        | all    |               2.78 |        18 |                  3.8  |               22 |           18 |           3.6 |
| L2        | K3        | A      |               3.39 |         3 |                  3.86 |                3 |            3 |          15.5 |
| L2        | K3        | B      |               1.31 |        11 |                  2.76 |               15 |           15 |          50.7 |
| L2        | K2        | A      |               3.18 |         3 |                  3.32 |                3 |            3 |          12.2 |
| L2        | K2        | B      |               1.01 |        10 |                  3.28 |               12 |           10 |          46.2 |
| L2        | K1        | all    |               0.56 |         1 |                  0.71 |               22 |            1 |           4.2 |
| L3        | K3        | A      |               4.89 |         3 |                  5.37 |                3 |            3 |          12.1 |
| L3        | K3        | B      |               2.52 |        15 |                  4.2  |               15 |           15 |          45.1 |
| L3        | K2        | A      |               4.65 |         3 |                  4.8  |                3 |            3 |          10.2 |
| L3        | K2        | B      |               2.01 |        11 |                  4.78 |               12 |           11 |          40.1 |
| L3        | K1        | all    |               1.81 |        16 |                  2.1  |               22 |           15 |           3.8 |
| L4        | K3        | A      |              -0.23 |         0 |                 -0.29 |                3 |            0 |          35.1 |
| L4        | K3        | B      |              -0.25 |         0 |                 -0.4  |               14 |            0 |          80.7 |
| L4        | K2        | A      |               0.09 |         0 |                  0.08 |                3 |            0 |          30.7 |
| L4        | K2        | B      |               0.06 |         1 |                 -0.12 |               11 |            0 |          75.6 |
| L4        | K1        | all    |              -0.99 |         0 |                 -1.35 |               22 |            0 |           5.1 |
| L5        | K3        | A      |               0.05 |         0 |                 -0.01 |                3 |            0 |          37.4 |
| L5        | K3        | B      |               0.11 |         2 |                 -0.11 |               12 |            0 |          82.8 |
| L5        | K2        | A      |              -0.48 |         0 |                 -0.46 |                3 |            0 |          27.3 |
| L5        | K2        | B      |               0.12 |         0 |                 -0.22 |               10 |            0 |          77.6 |
| L5        | K1        | all    |               0.03 |         3 |                 -0.05 |               22 |            2 |           6.2 |
| L6        | K3        | A      |              -0.18 |         0 |                 -0.3  |                3 |            0 |          33   |
| L6        | K3        | B      |              -0.16 |         0 |                  0.06 |               13 |            0 |          80.4 |
| L6        | K2        | A      |               0    |         0 |                 -0.12 |                3 |            0 |          30   |
| L6        | K2        | B      |              -0.16 |         0 |                  0.1  |               11 |            0 |          75.2 |
| L6        | K1        | all    |               1.08 |        12 |                  1.89 |               22 |           13 |           4.8 |

## Notes

- H1: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape/SHAPE.md` and the level bound in `ceiling/CEILING.md`.
- H2: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape/SHAPE.md` and the level bound in `ceiling/CEILING.md`.
- H3: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape/SHAPE.md` and the level bound in `ceiling/CEILING.md`.
- H4: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape/SHAPE.md` and the level bound in `ceiling/CEILING.md`.

Tables: `per_gene.tsv` (all 18 K3 genes, all 15 K2 genes, PP_2628), `per_unit.tsv`, `context.tsv`, `factorial.tsv`, `genotype.tsv`, `qc.tsv`; DESeq2 per contrast and per main effect: `de/`. Strand-blind tests: `shape/SHAPE.md`, `ceiling/CEILING.md` (figure: `ceiling/levels.png`, where each cluster sits per lineage and arm). Interpretation: `NOTES.md`.

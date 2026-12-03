# GSE333645: counts, hcp2 / hcp3 and tssM3 / PP_2628 (task T4)

Strandedness call: **-s 2** (reverse (RF, -s 2)). Conditions: Gluconate, RBDO, R3HB; n = 2 each, so everything below is descriptive (no tests). Pipeline as for GSE281821 (fastp, Bowtie2 --very-sensitive, featureCounts `-p --countReadPairs -B -C -t gene,pseudogene`). DESeq2-normalised counts (size factors over all six samples, sense table): `counts/normalized_s2.tsv`.

## Strandedness (featureCounts assigned pairs)

| sample      |   assigned_s0 |   assigned_s1 |   assigned_s2 |   frac_s1 |   frac_s2 |   call |
|:------------|--------------:|--------------:|--------------:|----------:|----------:|-------:|
| SRR38883650 |       9499866 |        482615 |       9241375 |    0.0496 |    0.9504 |      2 |
| SRR38883649 |      14684429 |        743118 |      14246595 |    0.0496 |    0.9504 |      2 |
| SRR38883648 |      15153883 |        777278 |      14709355 |    0.0502 |    0.9498 |      2 |
| SRR38883647 |      15233046 |        768852 |      14793874 |    0.0494 |    0.9506 |      2 |
| SRR38883646 |      13873119 |        667157 |      13491396 |    0.0471 |    0.9529 |      2 |
| SRR38883645 |      13720083 |        677756 |      13333932 |    0.0484 |    0.9516 |      2 |

## QC

| sample      | group     |   read_pairs_raw |   read_pairs_trimmed |   bowtie2_overall_% |   concordant_1x_% |   assigned_s0_% |   assigned_s2_% |
|:------------|:----------|-----------------:|---------------------:|--------------------:|------------------:|----------------:|----------------:|
| SRR38883650 | Gluconate |         10710323 |             10545454 |               99.44 |             89.4  |           90.08 |           87.63 |
| SRR38883649 | Gluconate |         16224853 |             15981091 |               99.52 |             92    |           91.89 |           89.15 |
| SRR38883648 | RBDO      |         16972791 |             16666724 |               99.56 |             91.13 |           90.92 |           88.26 |
| SRR38883647 | RBDO      |         17090488 |             16812052 |               99.54 |             90.39 |           90.61 |           88    |
| SRR38883646 | R3HB      |         16161637 |             15273264 |               99.46 |             92.41 |           90.83 |           88.33 |
| SRR38883645 | R3HB      |         16057592 |             15151341 |               99.52 |             93.1  |           90.55 |           88    |

## hcp2 (PP_4082) and hcp3 (PP_2615): sense / antisense, all pairs vs MAPQ ≥ 10

featureCounts pairs (`-Q 10`: at least one mate MAPQ ≥ 10). `kept_%` = MAPQ ≥ 10 / all.

| gene   | sample      | group     |   sense_all |   sense_mapq10 |   sense_kept_% |   antisense_all |   antisense_mapq10 |   antisense_kept_% |   antisense_%_all |   antisense_%_mapq10 |   sense_norm |
|:-------|:------------|:----------|------------:|---------------:|---------------:|----------------:|-------------------:|-------------------:|------------------:|---------------------:|-------------:|
| hcp2   | SRR38883650 | Gluconate |           0 |              0 |          nan   |              75 |                 13 |               17.3 |             100   |                100   |          0   |
| hcp2   | SRR38883649 | Gluconate |           3 |              2 |           66.7 |             151 |                 70 |               46.4 |              98.1 |                 97.2 |          2.8 |
| hcp2   | SRR38883648 | RBDO      |           4 |              0 |            0   |             188 |                 80 |               42.6 |              97.9 |                100   |          3.5 |
| hcp2   | SRR38883647 | RBDO      |           4 |              0 |            0   |             155 |                 62 |               40   |              97.5 |                100   |          3.6 |
| hcp2   | SRR38883646 | R3HB      |           7 |              1 |           14.3 |             160 |                 60 |               37.5 |              95.8 |                 98.4 |          6.8 |
| hcp2   | SRR38883645 | R3HB      |           3 |              3 |          100   |             145 |                 46 |               31.7 |              98   |                 93.9 |          2.8 |
| hcp3   | SRR38883650 | Gluconate |           1 |              0 |            0   |              81 |                 28 |               34.6 |              98.8 |                100   |          1.5 |
| hcp3   | SRR38883649 | Gluconate |           4 |              4 |          100   |             131 |                 40 |               30.5 |              97   |                 90.9 |          3.7 |
| hcp3   | SRR38883648 | RBDO      |           5 |              4 |           80   |             208 |                 96 |               46.2 |              97.7 |                 96   |          4.4 |
| hcp3   | SRR38883647 | RBDO      |           5 |              0 |            0   |             208 |                 87 |               41.8 |              97.7 |                100   |          4.4 |
| hcp3   | SRR38883646 | R3HB      |           5 |              0 |            0   |             162 |                 45 |               27.8 |              97   |                100   |          4.8 |
| hcp3   | SRR38883645 | R3HB      |           0 |              0 |          nan   |             163 |                 85 |               52.1 |             100   |                100   |          0   |

- hcp3: 953 antisense vs 20 sense pairs in total (98 % antisense); at MAPQ ≥ 10 381 vs 8.
- hcp2: 874 antisense vs 21 sense pairs; at MAPQ ≥ 10 331 vs 6.
- Sense pairs kept at MAPQ ≥ 10: hcp2 29 %, hcp3 40 %; antisense pairs kept: hcp2 38 %, hcp3 40 %.

### Reproduction of the earlier audit (hcp3; R2 reads, proper pairs, MAPQ ≥ 10)

| sample      | group     |   R2_sense |   R2_antisense |   audit_sense |   audit_antisense |
|:------------|:----------|-----------:|---------------:|--------------:|------------------:|
| SRR38883650 | Gluconate |          1 |             42 |             1 |                42 |
| SRR38883649 | Gluconate |          4 |             59 |             4 |                59 |
| SRR38883648 | RBDO      |          5 |            127 |             5 |               127 |
| SRR38883647 | RBDO      |          4 |            121 |             4 |               121 |
| SRR38883646 | R3HB      |          0 |             56 |             0 |                56 |
| SRR38883645 | R3HB      |          0 |             92 |             0 |                92 |

Identical to the audit in every sample.

hcp2 with the same read definition:

| sample      | group     |   R2_sense |   R2_antisense |
|:------------|:----------|-----------:|---------------:|
| SRR38883650 | Gluconate |          1 |             25 |
| SRR38883649 | Gluconate |          2 |             82 |
| SRR38883648 | RBDO      |          1 |            102 |
| SRR38883647 | RBDO      |          0 |             97 |
| SRR38883646 | R3HB      |          2 |             63 |
| SRR38883645 | R3HB      |          3 |             60 |

## tssM3 (PP_2627) / PP_2628

featureCounts pairs (sense / antisense raw and normalised) and the read-through metrics of `pipeline/readthrough.py` (minus-strand fragments, proper pairs, both mates MAPQ ≥ 10; depth = mean fragment depth / size factor; figure `checks/readthrough_coverage.png`).

| sample      | group     |   size_factor |   tssM3_sense_raw |   tssM3_antisense_raw |   tssM3_sense_norm |   tssM3_antisense_norm |   PP_2628_sense_raw |   PP_2628_antisense_raw |   PP_2628_sense_norm |   PP_2628_antisense_norm |   tssM3_antisense_% |   minus_frag_inside_PP_2628 |   minus_frag_cross_PP_2628_stop |   cross/inside |   minus_depth_PP_2628_last100 |   minus_depth_gap |   minus_depth_tssM3_last100 |   gap/PP_2628_end |
|:------------|:----------|--------------:|------------------:|----------------------:|-------------------:|-----------------------:|--------------------:|------------------------:|---------------------:|-------------------------:|--------------------:|----------------------------:|--------------------------------:|---------------:|------------------------------:|------------------:|----------------------------:|------------------:|
| SRR38883650 | Gluconate |        0.6862 |               673 |                   333 |              980.8 |                  485.3 |                 394 |                      54 |                574.2 |                     78.7 |                33.1 |                         247 |                              74 |          0.3   |                         82.65 |            100.25 |                      101.72 |              1.21 |
| SRR38883649 | Gluconate |        1.0835 |               969 |                   348 |              894.3 |                  321.2 |                 628 |                      84 |                579.6 |                     77.5 |                26.4 |                         458 |                              73 |          0.159 |                         61.46 |             65.77 |                       56.29 |              1.07 |
| SRR38883648 | RBDO      |        1.1345 |              1004 |                   691 |              885   |                  609.1 |                2320 |                      60 |               2044.9 |                     52.9 |                40.8 |                        1611 |                             264 |          0.164 |                        211.42 |            218.64 |                      191.14 |              1.03 |
| SRR38883647 | RBDO      |        1.1258 |               974 |                   709 |              865.1 |                  629.8 |                2350 |                      55 |               2087.4 |                     48.9 |                42.1 |                        1630 |                             256 |          0.157 |                        202.8  |            211.98 |                      184.8  |              1.05 |
| SRR38883646 | R3HB      |        1.0328 |               923 |                   409 |              893.7 |                  396   |                 720 |                      98 |                697.2 |                     94.9 |                30.7 |                         511 |                             155 |          0.303 |                        115.48 |            139.12 |                      107.88 |              1.2  |
| SRR38883645 | R3HB      |        1.0589 |               998 |                   369 |              942.5 |                  348.5 |                 601 |                      52 |                567.6 |                     49.1 |                27   |                         391 |                             161 |          0.412 |                        135.76 |            144.64 |                      110.26 |              1.07 |

- Correlation across the 6 samples between PP_2628 sense and tssM3 antisense (normalised): Spearman ρ = 0.71, Pearson r on log2(x + 1) = 0.87 (descriptive).

Interpretation: `NOTES.md`.

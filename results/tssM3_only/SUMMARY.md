# tssM3-only contrasts (task T2): is PP_2628 up as well?

João's package shows tssM3 (PP_2627) up on its own in these six contrasts. In GSE281821 the tssM3 signal was antisense, next to the convergent PP_2628 (− strand), which was itself up (`results/GSE281821/NOTES.md`). Here each contrast is recounted from the FASTQ files with the same pipeline as T1 (featureCounts `-t gene,pseudogene`; PyDESeq2 0.5.2, `~group`, total count ≥ 10, no shrinkage).

João's log2FC is log2((mean TPM + 1) ratio) minus the genome-median shift: compare direction and rough size, not exact values. Thresholds used for the verdict: tssM3 'up' = our log2FC > 0.5; PP_2628 'up' > 1.0; 'flat' = |log2FC| < 0.5. n.t. = not tested (total count < 10). padj in brackets.

## Per contrast (-s 0, unstranded count)

| pair   | study     | contrast                                                               | n (cond/ctrl)   | layout   | strandedness   |   João tssM3 | tssM3 s0         | PP_2628 s0       | vasI3 s0 (João)       | tssA3 s0 (João)        |
|:-------|:----------|:-----------------------------------------------------------------------|:----------------|:---------|:---------------|-------------:|:-----------------|:-----------------|:----------------------|:-----------------------|
| P016   | GSE149827 | Evolved_glucose_M9 vs WT_glucose_M9_external_reference                 | 2/4             | PAIRED   | reverse (-s 2) |         1.5  | +1.39 (5.1e-15)  | +3.89 (2.2e-130) | -0.35 (0.5) (-0.41)   | -0.22 (0.7) (-0.34)    |
| P020   | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate vs WT_glucose_M9_external_reference | 2/4             | PAIRED   | reverse (-s 2) |         0.74 | +0.66 (0.034)    | +1.92 (2.3e-22)  | -0.86 (0.25) (-0.37)  | -0.34 (0.72) (-0.14)   |
| P021   | GSE214391 | Selenite_1mM_1h vs LB_control                                          | 2/2             | SINGLE   | reverse (-s 2) |         1.8  | +1.83 (6.8e-140) | +2.24 (1.7e-290) | -0.98 (0.012) (-0.79) | -0.88 (0.0024) (-0.70) |
| P025   | GSE287362 | Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control          | 2/2             | SINGLE   | forward (-s 1) |         1.61 | +1.76 (0.00087)  | -0.19 (0.86)     | +0.57 (n.a.) (+0.25)  | -0.63 (0.7) (-0.25)    |
| P026   | GSE287362 | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control          | 2/2             | SINGLE   | forward (-s 1) |         1.36 | +1.70 (2.5e-06)  | -0.10 (0.88)     | -1.00 (n.a.) (-0.85)  | +0.00 (n.a.) (-0.54)   |

## Stranded studies: tssM3 sense vs antisense

Sense: DESeq2 on the count at the called strandedness. Antisense: mean normalised antisense counts (sense-table size factors), log2((cond + 0.5) / (ctrl + 0.5)), no test. Antisense %: share of all tssM3 reads in the contrast's samples.

| pair   | strandedness   | tssM3 sense     |   tssM3 antisense (descriptive) |   tssM3 antisense % | PP_2628 sense    |
|:-------|:---------------|:----------------|--------------------------------:|--------------------:|:-----------------|
| P016   | reverse (-s 2) | -0.44 (0.069)   |                            3.34 |                70.6 | +3.92 (8e-129)   |
| P020   | reverse (-s 2) | +0.25 (0.58)    |                            1.68 |                42.9 | +1.90 (1.6e-19)  |
| P021   | reverse (-s 2) | +0.34 (0.0077)  |                            2.34 |                81.7 | +2.26 (3.3e-279) |
| P025   | forward (-s 1) | +1.97 (0.00017) |                            1.19 |                13.3 | -0.42 (0.64)     |
| P026   | forward (-s 1) | +1.79 (3.7e-06) |                            0.49 |                 8   | -0.02 (0.97)     |

## Read-start stacks inside tssM3

Primary reads, MAPQ ≥ 10, starting inside tssM3 on its sense strand (both strands for unstranded studies). Top read start = most common start among the condition samples. log2FC here is descriptive (reads / DESeq2 size factors, pseudocount 0.5). A contrast is flagged when ≥ 30 % of the condition's tssM3 reads come from one stack: then the 'tssM3 up' signal is a short RNA (or duplicate) species, not tssM3 mRNA.

| pair   |   top read start |   cond reads within ±75 bp (%) |   ctrl reads within ±75 bp (%) |   tssM3 reads log2FC, all |   without the stack |
|:-------|-----------------:|-------------------------------:|-------------------------------:|--------------------------:|--------------------:|
| P016   |        3,004,101 |                           10.8 |                           10.6 |                     -0.45 |               -0.46 |
| P020   |        3,003,774 |                           18.1 |                           16.1 |                      0.24 |                0.21 |
| P021   |        3,004,039 |                           13   |                           14.2 |                      0.35 |                0.36 |
| P025   |        3,005,146 |                           68.2 |                            4.8 |                      1.98 |                0.31 |
| P026   |        3,005,146 |                           66.1 |                           18.2 |                      1.81 |                0.5  |

## Read-through fragment test (paired-end stranded studies)

`pipeline/readthrough.py` (as in T3): minus-strand fragments (PP_2628 sense = tssM3 antisense), proper pairs, both mates MAPQ ≥ 10; group means. cross / inside = fragments crossing the PP_2628 stop per fragment inside PP_2628; depth ratios relative to the last 100 bp of PP_2628. Read-through predicts a similar cross / inside ratio in every group and gap depth close to the PP_2628 end. Figure: `results/<GSE>/checks/readthrough_coverage.png`.

| study     | group                              |   PP_2628 3' end depth |   cross / inside |   gap / PP_2628 end |   tssM3 last 100 bp / PP_2628 end |   plus-strand crossing |
|:----------|:-----------------------------------|-----------------------:|-----------------:|--------------------:|----------------------------------:|-----------------------:|
| GSE149827 | Evolved_glucose_M9                 |                    699 |            0.183 |               0.866 |                             0.761 |                   7.5  |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |                    225 |            0.205 |               0.851 |                             0.693 |                   8    |
| GSE149827 | WT_glucose_M9_external_reference   |                     46 |            0.169 |               0.826 |                             0.71  |                   5.25 |

## Reading, per contrast

- **P016** (GSE149827, Evolved_glucose_M9 vs WT_glucose_M9_external_reference): tssM3 up (+1.39) with PP_2628 up (+3.89): fits read-through; stranded: the rise is antisense (sense -0.44 (0.069), antisense +3.34).
- **P020** (GSE149827, WT_glucose_M9_TEA_hydrogen_sulfate vs WT_glucose_M9_external_reference): tssM3 up (+0.66) with PP_2628 up (+1.92): fits read-through; stranded: the rise is antisense (sense +0.25 (0.58), antisense +1.68).
- **P021** (GSE214391, Selenite_1mM_1h vs LB_control): tssM3 up (+1.83) with PP_2628 up (+2.24): fits read-through; stranded: the rise is antisense (sense +0.34 (0.0077), antisense +2.34).
- **P025** (GSE287362, Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control): tssM3 up (+1.76) while PP_2628 is flat (-0.19): argues against read-through; stranded: tssM3 sense itself is up (+1.97, padj 0.00017); caution: 68 % of the condition's tssM3 reads start within 75 bp of 3,005,146 (one read stack); without them tssM3 changes +0.31 instead of +1.98.
- **P026** (GSE287362, Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control): tssM3 up (+1.70) while PP_2628 is flat (-0.10): argues against read-through; stranded: tssM3 sense itself is up (+1.79, padj 3.7e-06); caution: 66 % of the condition's tssM3 reads start within 75 bp of 3,005,146 (one read stack); without them tssM3 changes +0.50 instead of +1.81.

## Skipped / incomplete

- GSE118554: not counted (see logs/GSE118554.log); its contrasts are skipped.

## Strandedness (featureCounts assigned; frac_s1 = s1 / (s1 + s2))

| sample      | study     |   assigned_s0 |   assigned_s1 |   assigned_s2 |   frac_s1 |   frac_s2 |   call |
|:------------|:----------|--------------:|--------------:|--------------:|----------:|----------:|-------:|
| SRX8245732  | GSE149827 |       8680649 |        329148 |       8598434 |    0.0369 |    0.9631 |      2 |
| SRX8245733  | GSE149827 |       9429616 |        373215 |       9336202 |    0.0384 |    0.9616 |      2 |
| SRX8245724  | GSE149827 |       8005898 |        377412 |       7796735 |    0.0462 |    0.9538 |      2 |
| SRX8245725  | GSE149827 |       7121420 |        329110 |       6944545 |    0.0452 |    0.9548 |      2 |
| SRX8245718  | GSE149827 |       7110316 |        367103 |       6911393 |    0.0504 |    0.9496 |      2 |
| SRX8245719  | GSE149827 |       7189709 |        337214 |       7029873 |    0.0458 |    0.9542 |      2 |
| SRX8245720  | GSE149827 |      10473740 |        414539 |      10368105 |    0.0384 |    0.9616 |      2 |
| SRX8245721  | GSE149827 |       9641982 |        332497 |       9554042 |    0.0336 |    0.9664 |      2 |
| SRX17737873 | GSE214391 |      15006422 |       2199604 |      12877224 |    0.1459 |    0.8541 |      2 |
| SRX17737874 | GSE214391 |      15073947 |       1999904 |      13142521 |    0.1321 |    0.8679 |      2 |
| SRX17737871 | GSE214391 |      15663806 |       2336874 |      13397366 |    0.1485 |    0.8515 |      2 |
| SRX17737872 | GSE214391 |      16079841 |       2166651 |      13979154 |    0.1342 |    0.8658 |      2 |
| SRX27388800 | GSE287362 |       7575237 |       6183258 |       1399043 |    0.8155 |    0.1845 |      1 |
| SRX27388801 | GSE287362 |       9012228 |       8048615 |        973191 |    0.8921 |    0.1079 |      1 |
| SRX27388804 | GSE287362 |       8096001 |       7306541 |        794742 |    0.9019 |    0.0981 |      1 |
| SRX27388805 | GSE287362 |       7263401 |       6271382 |        996229 |    0.8629 |    0.1371 |      1 |
| SRX27388802 | GSE287362 |      10393151 |       9207468 |       1197661 |    0.8849 |    0.1151 |      1 |
| SRX27388803 | GSE287362 |       7648414 |       6154585 |       1498225 |    0.8042 |    0.1958 |      1 |
| SRX27388806 | GSE287362 |       7999517 |       7164273 |        843258 |    0.8947 |    0.1053 |      1 |
| SRX27388807 | GSE287362 |      10611168 |       9055681 |       1568885 |    0.8523 |    0.1477 |      1 |

## QC

| sample      | study     | group                              |   read_pairs_raw |   read_pairs_trimmed |   bowtie2_overall_% |   concordant_1x_% |   assigned_s0_% |   assigned_s2_% |     reads_raw |   reads_trimmed |   aligned_1x_% |   assigned_s1_% |
|:------------|:----------|:-----------------------------------|-----------------:|---------------------:|--------------------:|------------------:|----------------:|----------------:|--------------:|----------------:|---------------:|----------------:|
| SRX8245732  | GSE149827 | Evolved_glucose_M9                 |      1.09455e+07 |          1.05312e+07 |               99.78 |             77.89 |           82.43 |           81.65 | nan           |   nan           |         nan    |          nan    |
| SRX8245733  | GSE149827 | Evolved_glucose_M9                 |      1.2044e+07  |          1.15045e+07 |               99.72 |             78.41 |           81.96 |           81.15 | nan           |   nan           |         nan    |          nan    |
| SRX8245724  | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |      1.00795e+07 |          9.02675e+06 |               99.55 |             87.17 |           88.69 |           86.37 | nan           |   nan           |         nan    |          nan    |
| SRX8245725  | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |      8.96159e+06 |          8.03718e+06 |               99.5  |             89.19 |           88.61 |           86.41 | nan           |   nan           |         nan    |          nan    |
| SRX8245718  | GSE149827 | WT_glucose_M9_external_reference   |      9.04099e+06 |          8.13674e+06 |               99.36 |             88.48 |           87.39 |           84.94 | nan           |   nan           |         nan    |          nan    |
| SRX8245719  | GSE149827 | WT_glucose_M9_external_reference   |      9.04494e+06 |          8.09297e+06 |               99.48 |             88.36 |           88.84 |           86.86 | nan           |   nan           |         nan    |          nan    |
| SRX8245720  | GSE149827 | WT_glucose_M9_external_reference   |      1.30802e+07 |          1.23502e+07 |               99.76 |             79.07 |           84.81 |           83.95 | nan           |   nan           |         nan    |          nan    |
| SRX8245721  | GSE149827 | WT_glucose_M9_external_reference   |      1.19076e+07 |          1.1309e+07  |               99.84 |             75.92 |           85.26 |           84.48 | nan           |   nan           |         nan    |          nan    |
| SRX17737873 | GSE214391 | LB_control                         |    nan           |        nan           |               94.13 |            nan    |           89.26 |           76.59 |   1.68803e+07 |     1.68128e+07 |          91.38 |          nan    |
| SRX17737874 | GSE214391 | LB_control                         |    nan           |        nan           |               92.16 |            nan    |           87.53 |           76.32 |   1.73545e+07 |     1.72209e+07 |          87.49 |          nan    |
| SRX17737871 | GSE214391 | Selenite_1mM_1h                    |    nan           |        nan           |               94.84 |            nan    |           89.98 |           76.96 |   1.84144e+07 |     1.74076e+07 |          88.82 |          nan    |
| SRX17737872 | GSE214391 | Selenite_1mM_1h                    |    nan           |        nan           |               94.67 |            nan    |           90.03 |           78.27 |   1.79331e+07 |     1.78602e+07 |          91.19 |          nan    |
| SRX27388800 | GSE287362 | Liquid_M9_citrate_12h_control      |    nan           |        nan           |               62.99 |            nan    |           51.11 |          nan    |   1.49621e+07 |     1.48205e+07 |          42.41 |           41.72 |
| SRX27388801 | GSE287362 | Liquid_M9_citrate_12h_control      |    nan           |        nan           |               75.17 |            nan    |           62.47 |          nan    |   1.44886e+07 |     1.44275e+07 |          64.55 |           55.79 |
| SRX27388804 | GSE287362 | Liquid_M9_citrate_24h_control      |    nan           |        nan           |               79.32 |            nan    |           65.28 |          nan    |   1.24682e+07 |     1.24018e+07 |          67.7  |           58.92 |
| SRX27388805 | GSE287362 | Liquid_M9_citrate_24h_control      |    nan           |        nan           |               73.72 |            nan    |           58.1  |          nan    |   1.25791e+07 |     1.25025e+07 |          51.62 |           50.16 |
| SRX27388802 | GSE287362 | Solid_surface_M9_citrate_12h       |    nan           |        nan           |               76.32 |            nan    |           66.45 |          nan    |   1.5652e+07  |     1.5641e+07  |          59.46 |           58.87 |
| SRX27388803 | GSE287362 | Solid_surface_M9_citrate_12h       |    nan           |        nan           |               55.66 |            nan    |           48.86 |          nan    |   1.56595e+07 |     1.5654e+07  |          24.73 |           39.32 |
| SRX27388806 | GSE287362 | Solid_surface_M9_citrate_24h       |    nan           |        nan           |               76.9  |            nan    |           67.14 |          nan    |   1.20012e+07 |     1.19142e+07 |          62.17 |           60.13 |
| SRX27388807 | GSE287362 | Solid_surface_M9_citrate_24h       |    nan           |        nan           |               69.9  |            nan    |           61.82 |          nan    |   1.71745e+07 |     1.71641e+07 |          48.37 |           52.76 |

GSE287362 is known to contain non-KT2440 reads; a low alignment rate there is expected.

## PP_2627 (tssM3) and PP_2628 per sample

Raw -s 0 counts (read pairs for paired-end, reads for single-end) and counts divided by study-wide DESeq2-style size factors; for stranded studies also sense and antisense raw counts.

| study     | sample      | group                              |   size_factor_s0 |   PP_2627_raw_s0 |   PP_2627_norm_s0 |   PP_2627_sense_raw |   PP_2627_antisense_raw |   PP_2628_raw_s0 |   PP_2628_norm_s0 |   PP_2628_sense_raw |   PP_2628_antisense_raw |
|:----------|:------------|:-----------------------------------|-----------------:|-----------------:|------------------:|--------------------:|------------------------:|-----------------:|------------------:|--------------------:|------------------------:|
| GSE149827 | SRX8245732  | Evolved_glucose_M9                 |         1.13664  |             1058 |             930.8 |                 240 |                    1510 |             5769 |            5075.5 |                7177 |                      77 |
| GSE149827 | SRX8245733  | Evolved_glucose_M9                 |         1.30026  |             1203 |             925.2 |                 262 |                    1755 |             6238 |            4797.5 |                7926 |                      73 |
| GSE149827 | SRX8245724  | WT_glucose_M9_TEA_hydrogen_sulfate |         0.88062  |              426 |             483.8 |                 256 |                     282 |             1051 |            1193.5 |                1192 |                      48 |
| GSE149827 | SRX8245725  | WT_glucose_M9_TEA_hydrogen_sulfate |         0.859027 |              545 |             634.4 |                 300 |                     422 |             1133 |            1318.9 |                1355 |                      53 |
| GSE149827 | SRX8245718  | WT_glucose_M9_external_reference   |         0.826877 |              286 |             345.9 |                 228 |                      90 |              255 |             308.4 |                 286 |                      30 |
| GSE149827 | SRX8245719  | WT_glucose_M9_external_reference   |         0.841462 |              325 |             386.2 |                 252 |                     107 |              260 |             309   |                 313 |                      18 |
| GSE149827 | SRX8245720  | WT_glucose_M9_external_reference   |         1.25024  |              462 |             369.5 |                 343 |                     178 |              456 |             364.7 |                 542 |                      40 |
| GSE149827 | SRX8245721  | WT_glucose_M9_external_reference   |         1.10892  |              342 |             308.4 |                 246 |                     141 |              381 |             343.6 |                 456 |                      21 |
| GSE214391 | SRX17737873 | LB_control                         |         0.904074 |             1559 |            1724.4 |                 612 |                     947 |             4097 |            4531.7 |                3524 |                     661 |
| GSE214391 | SRX17737874 | LB_control                         |         0.866346 |             1417 |            1635.6 |                 549 |                     868 |             4068 |            4695.6 |                3586 |                     564 |
| GSE214391 | SRX17737871 | Selenite_1mM_1h                    |         1.14894  |             6885 |            5992.5 |                 991 |                    5894 |            24975 |           21737.5 |               21595 |                    3869 |
| GSE214391 | SRX17737872 | Selenite_1mM_1h                    |         1.11801  |             6642 |            5940.9 |                 875 |                    5767 |            24542 |           21951.5 |               21533 |                    3450 |
| GSE287362 | SRX27388800 | Liquid_M9_citrate_12h_control      |         0.853049 |              157 |             184   |                 129 |                      28 |               89 |             104.3 |                  81 |                       8 |
| GSE287362 | SRX27388801 | Liquid_M9_citrate_12h_control      |         1.12318  |              164 |             146   |                 130 |                      34 |              137 |             122   |                 124 |                      13 |
| GSE287362 | SRX27388804 | Liquid_M9_citrate_24h_control      |         0.796166 |              218 |             273.8 |                 184 |                      34 |               87 |             109.3 |                  73 |                      14 |
| GSE287362 | SRX27388805 | Liquid_M9_citrate_24h_control      |         0.613972 |              129 |             210.1 |                 111 |                      18 |               68 |             110.8 |                  49 |                      19 |
| GSE287362 | SRX27388802 | Solid_surface_M9_citrate_12h       |         1.45577  |              821 |             564   |                 731 |                      90 |              151 |             103.7 |                 130 |                      21 |
| GSE287362 | SRX27388803 | Solid_surface_M9_citrate_12h       |         0.759308 |              428 |             563.7 |                 371 |                      57 |               73 |              96.1 |                  43 |                      30 |
| GSE287362 | SRX27388806 | Solid_surface_M9_citrate_24h       |         1.1029   |             1004 |             910.3 |                 946 |                      58 |              109 |              98.8 |                  88 |                      23 |
| GSE287362 | SRX27388807 | Solid_surface_M9_citrate_24h       |         1.69384  |             1141 |             673.6 |                1052 |                      89 |              182 |             107.4 |                 161 |                      23 |

Tables: `contrasts.tsv`, `per_sample_counts.tsv`, `qc.tsv`; DESeq2 per contrast: `results/<GSE>/de/de_<pair>_s<k>.tsv`.

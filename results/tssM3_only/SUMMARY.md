# tssM3-only contrasts (task T2): is PP_2628 up as well?

João's package shows tssM3 (PP_2627) up on its own in these six contrasts. In GSE281821 the tssM3 signal was antisense, next to the convergent PP_2628 (− strand), which was itself up (`results/GSE281821/NOTES.md`). Here each contrast is recounted from the FASTQ files with the same pipeline as T1 (featureCounts `-t gene,pseudogene`; PyDESeq2 0.5.2, `~group`, total count ≥ 10, no shrinkage).

João's log2FC is log2((mean TPM + 1) ratio) minus the genome-median shift: compare direction and rough size, not exact values. Thresholds used for the verdict: tssM3 'up' = our log2FC > 0.5; PP_2628 'up' > 1.0; 'flat' = |log2FC| < 0.5. n.t. = not tested (total count < 10). padj in brackets.

## Per contrast (-s 0, unstranded count)

| pair   | study     | contrast                                                      | n (cond/ctrl)   | layout   | strandedness   |   João tssM3 | tssM3 s0         | PP_2628 s0       | vasI3 s0 (João)       | tssA3 s0 (João)        |
|:-------|:----------|:--------------------------------------------------------------|:----------------|:---------|:---------------|-------------:|:-----------------|:-----------------|:----------------------|:-----------------------|
| P021   | GSE214391 | Selenite_1mM_1h vs LB_control                                 | 2/2             | SINGLE   | reverse (-s 2) |         1.8  | +1.83 (6.8e-140) | +2.24 (1.7e-290) | -0.98 (0.012) (-0.79) | -0.88 (0.0024) (-0.70) |
| P025   | GSE287362 | Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control | 2/2             | SINGLE   | forward (-s 1) |         1.61 | +1.76 (0.00087)  | -0.19 (0.86)     | +0.57 (n.a.) (+0.25)  | -0.63 (0.7) (-0.25)    |
| P026   | GSE287362 | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control | 2/2             | SINGLE   | forward (-s 1) |         1.36 | +1.70 (2.5e-06)  | -0.10 (0.88)     | -1.00 (n.a.) (-0.85)  | +0.00 (n.a.) (-0.54)   |

## Stranded studies: tssM3 sense vs antisense

Sense: DESeq2 on the count at the called strandedness. Antisense: mean normalised antisense counts (sense-table size factors), log2((cond + 0.5) / (ctrl + 0.5)), no test. Antisense %: share of all tssM3 reads in the contrast's samples.

| pair   | strandedness   | tssM3 sense     |   tssM3 antisense (descriptive) |   tssM3 antisense % | PP_2628 sense    |
|:-------|:---------------|:----------------|--------------------------------:|--------------------:|:-----------------|
| P021   | reverse (-s 2) | +0.34 (0.0077)  |                            2.34 |                81.7 | +2.26 (3.3e-279) |
| P025   | forward (-s 1) | +1.97 (0.00017) |                            1.19 |                13.3 | -0.42 (0.64)     |
| P026   | forward (-s 1) | +1.79 (3.7e-06) |                            0.49 |                 8   | -0.02 (0.97)     |

## Read-start stacks inside tssM3

Primary reads, MAPQ ≥ 10, starting inside tssM3 on its sense strand (both strands for unstranded studies). Top read start = most common start among the condition samples. log2FC here is descriptive (reads / DESeq2 size factors, pseudocount 0.5). A contrast is flagged when ≥ 30 % of the condition's tssM3 reads come from one stack: then the 'tssM3 up' signal is a short RNA (or duplicate) species, not tssM3 mRNA.

| pair   |   top read start |   cond reads within ±75 bp (%) |   ctrl reads within ±75 bp (%) |   tssM3 reads log2FC, all |   without the stack |
|:-------|-----------------:|-------------------------------:|-------------------------------:|--------------------------:|--------------------:|
| P021   |        3,004,039 |                           13   |                           14.2 |                      0.35 |                0.36 |
| P025   |        3,005,146 |                           68.2 |                            4.8 |                      1.98 |                0.31 |
| P026   |        3,005,146 |                           66.1 |                           18.2 |                      1.81 |                0.5  |

## Reading, per contrast

- **P021** (GSE214391, Selenite_1mM_1h vs LB_control): tssM3 up (+1.83) with PP_2628 up (+2.24): fits read-through; stranded: the rise is antisense (sense +0.34 (0.0077), antisense +2.34).
- **P025** (GSE287362, Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control): tssM3 up (+1.76) while PP_2628 is flat (-0.19): argues against read-through; stranded: tssM3 sense itself is up (+1.97, padj 0.00017); caution: 68 % of the condition's tssM3 reads start within 75 bp of 3,005,146 (one read stack); without them tssM3 changes +0.31 instead of +1.98.
- **P026** (GSE287362, Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control): tssM3 up (+1.70) while PP_2628 is flat (-0.10): argues against read-through; stranded: tssM3 sense itself is up (+1.79, padj 3.7e-06); caution: 66 % of the condition's tssM3 reads start within 75 bp of 3,005,146 (one read stack); without them tssM3 changes +0.50 instead of +1.81.

## Skipped / incomplete

- GSE118554: not counted (see logs/GSE118554.log); its contrasts are skipped.
- GSE149827: not counted (see logs/GSE149827.log); its contrasts are skipped.

## Strandedness (featureCounts assigned; frac_s1 = s1 / (s1 + s2))

| sample      | study     |   assigned_s0 |   assigned_s1 |   assigned_s2 |   frac_s1 |   frac_s2 |   call |
|:------------|:----------|--------------:|--------------:|--------------:|----------:|----------:|-------:|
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

| sample      | study     | group                         |   reads_raw |   reads_trimmed |   bowtie2_overall_% |   aligned_1x_% |   assigned_s0_% |   assigned_s2_% |   assigned_s1_% |
|:------------|:----------|:------------------------------|------------:|----------------:|--------------------:|---------------:|----------------:|----------------:|----------------:|
| SRX17737873 | GSE214391 | LB_control                    |    16880349 |        16812758 |               94.13 |          91.38 |           89.26 |           76.59 |          nan    |
| SRX17737874 | GSE214391 | LB_control                    |    17354534 |        17220898 |               92.16 |          87.49 |           87.53 |           76.32 |          nan    |
| SRX17737871 | GSE214391 | Selenite_1mM_1h               |    18414429 |        17407614 |               94.84 |          88.82 |           89.98 |           76.96 |          nan    |
| SRX17737872 | GSE214391 | Selenite_1mM_1h               |    17933130 |        17860207 |               94.67 |          91.19 |           90.03 |           78.27 |          nan    |
| SRX27388800 | GSE287362 | Liquid_M9_citrate_12h_control |    14962091 |        14820501 |               62.99 |          42.41 |           51.11 |          nan    |           41.72 |
| SRX27388801 | GSE287362 | Liquid_M9_citrate_12h_control |    14488551 |        14427497 |               75.17 |          64.55 |           62.47 |          nan    |           55.79 |
| SRX27388804 | GSE287362 | Liquid_M9_citrate_24h_control |    12468214 |        12401804 |               79.32 |          67.7  |           65.28 |          nan    |           58.92 |
| SRX27388805 | GSE287362 | Liquid_M9_citrate_24h_control |    12579146 |        12502467 |               73.72 |          51.62 |           58.1  |          nan    |           50.16 |
| SRX27388802 | GSE287362 | Solid_surface_M9_citrate_12h  |    15652042 |        15641024 |               76.32 |          59.46 |           66.45 |          nan    |           58.87 |
| SRX27388803 | GSE287362 | Solid_surface_M9_citrate_12h  |    15659539 |        15654004 |               55.66 |          24.73 |           48.86 |          nan    |           39.32 |
| SRX27388806 | GSE287362 | Solid_surface_M9_citrate_24h  |    12001190 |        11914158 |               76.9  |          62.17 |           67.14 |          nan    |           60.13 |
| SRX27388807 | GSE287362 | Solid_surface_M9_citrate_24h  |    17174482 |        17164075 |               69.9  |          48.37 |           61.82 |          nan    |           52.76 |

GSE287362 is known to contain non-KT2440 reads; a low alignment rate there is expected.

## PP_2627 (tssM3) and PP_2628 per sample

Raw -s 0 counts (read pairs for paired-end, reads for single-end) and counts divided by study-wide DESeq2-style size factors; for stranded studies also sense and antisense raw counts.

| study     | sample      | group                         |   size_factor_s0 |   PP_2627_raw_s0 |   PP_2627_norm_s0 |   PP_2627_sense_raw |   PP_2627_antisense_raw |   PP_2628_raw_s0 |   PP_2628_norm_s0 |   PP_2628_sense_raw |   PP_2628_antisense_raw |
|:----------|:------------|:------------------------------|-----------------:|-----------------:|------------------:|--------------------:|------------------------:|-----------------:|------------------:|--------------------:|------------------------:|
| GSE214391 | SRX17737873 | LB_control                    |         0.904074 |             1559 |            1724.4 |                 612 |                     947 |             4097 |            4531.7 |                3524 |                     661 |
| GSE214391 | SRX17737874 | LB_control                    |         0.866346 |             1417 |            1635.6 |                 549 |                     868 |             4068 |            4695.6 |                3586 |                     564 |
| GSE214391 | SRX17737871 | Selenite_1mM_1h               |         1.14894  |             6885 |            5992.5 |                 991 |                    5894 |            24975 |           21737.5 |               21595 |                    3869 |
| GSE214391 | SRX17737872 | Selenite_1mM_1h               |         1.11801  |             6642 |            5940.9 |                 875 |                    5767 |            24542 |           21951.5 |               21533 |                    3450 |
| GSE287362 | SRX27388800 | Liquid_M9_citrate_12h_control |         0.853049 |              157 |             184   |                 129 |                      28 |               89 |             104.3 |                  81 |                       8 |
| GSE287362 | SRX27388801 | Liquid_M9_citrate_12h_control |         1.12318  |              164 |             146   |                 130 |                      34 |              137 |             122   |                 124 |                      13 |
| GSE287362 | SRX27388804 | Liquid_M9_citrate_24h_control |         0.796166 |              218 |             273.8 |                 184 |                      34 |               87 |             109.3 |                  73 |                      14 |
| GSE287362 | SRX27388805 | Liquid_M9_citrate_24h_control |         0.613972 |              129 |             210.1 |                 111 |                      18 |               68 |             110.8 |                  49 |                      19 |
| GSE287362 | SRX27388802 | Solid_surface_M9_citrate_12h  |         1.45577  |              821 |             564   |                 731 |                      90 |              151 |             103.7 |                 130 |                      21 |
| GSE287362 | SRX27388803 | Solid_surface_M9_citrate_12h  |         0.759308 |              428 |             563.7 |                 371 |                      57 |               73 |              96.1 |                  43 |                      30 |
| GSE287362 | SRX27388806 | Solid_surface_M9_citrate_24h  |         1.1029   |             1004 |             910.3 |                 946 |                      58 |              109 |              98.8 |                  88 |                      23 |
| GSE287362 | SRX27388807 | Solid_surface_M9_citrate_24h  |         1.69384  |             1141 |             673.6 |                1052 |                      89 |              182 |             107.4 |                 161 |                      23 |

Tables: `contrasts.tsv`, `per_sample_counts.tsv`, `qc.tsv`; DESeq2 per contrast: `results/<GSE>/de/de_<pair>_s<k>.tsv`.

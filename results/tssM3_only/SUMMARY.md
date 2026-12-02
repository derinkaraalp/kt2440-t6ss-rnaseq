# tssM3-only contrasts (task T2): is PP_2628 up as well?

João's package shows tssM3 (PP_2627) up on its own in these six contrasts. In GSE281821 the tssM3 signal was antisense, next to the convergent PP_2628 (− strand), which was itself up (`results/GSE281821/NOTES.md`). Here each contrast is recounted from the FASTQ files with the same pipeline as T1 (featureCounts `-t gene,pseudogene`; PyDESeq2 0.5.2, `~group`, total count ≥ 10, no shrinkage).

João's log2FC is log2((mean TPM + 1) ratio) minus the genome-median shift: compare direction and rough size, not exact values. Thresholds used for the verdict: tssM3 'up' = our log2FC > 0.5; PP_2628 'up' > 1.0; 'flat' = |log2FC| < 0.5. n.t. = not tested (total count < 10). padj in brackets.

## Per contrast (-s 0, unstranded count)

| pair   | study     | contrast                      | n (cond/ctrl)   | layout   | strandedness   |   João tssM3 | tssM3 s0         | PP_2628 s0       | vasI3 s0 (João)       | tssA3 s0 (João)        |
|:-------|:----------|:------------------------------|:----------------|:---------|:---------------|-------------:|:-----------------|:-----------------|:----------------------|:-----------------------|
| P021   | GSE214391 | Selenite_1mM_1h vs LB_control | 2/2             | SINGLE   | reverse (-s 2) |          1.8 | +1.83 (6.8e-140) | +2.24 (1.7e-290) | -0.98 (0.012) (-0.79) | -0.88 (0.0024) (-0.70) |

## Stranded studies: tssM3 sense vs antisense

Sense: DESeq2 on the count at the called strandedness. Antisense: mean normalised antisense counts (sense-table size factors), log2((cond + 0.5) / (ctrl + 0.5)), no test. Antisense %: share of all tssM3 reads in the contrast's samples.

| pair   | strandedness   | tssM3 sense    |   tssM3 antisense (descriptive) |   tssM3 antisense % | PP_2628 sense    |
|:-------|:---------------|:---------------|--------------------------------:|--------------------:|:-----------------|
| P021   | reverse (-s 2) | +0.34 (0.0077) |                            2.34 |                81.7 | +2.26 (3.3e-279) |

## Reading, per contrast

- **P021** (GSE214391, Selenite_1mM_1h vs LB_control): tssM3 up (+1.83) with PP_2628 up (+2.24): fits read-through; stranded: the rise is antisense (sense +0.34 (0.0077), antisense +2.34).

## Skipped / incomplete

- GSE118554: not counted (see logs/GSE118554.log); its contrasts are skipped.
- GSE149827: not counted (see logs/GSE149827.log); its contrasts are skipped.
- GSE287362: not counted (see logs/GSE287362.log); its contrasts are skipped.

## Strandedness (featureCounts assigned; frac_s1 = s1 / (s1 + s2))

| sample      | study     |   assigned_s0 |   assigned_s1 |   assigned_s2 |   frac_s1 |   frac_s2 |   call |
|:------------|:----------|--------------:|--------------:|--------------:|----------:|----------:|-------:|
| SRX17737873 | GSE214391 |      15006422 |       2199604 |      12877224 |    0.1459 |    0.8541 |      2 |
| SRX17737874 | GSE214391 |      15073947 |       1999904 |      13142521 |    0.1321 |    0.8679 |      2 |
| SRX17737871 | GSE214391 |      15663806 |       2336874 |      13397366 |    0.1485 |    0.8515 |      2 |
| SRX17737872 | GSE214391 |      16079841 |       2166651 |      13979154 |    0.1342 |    0.8658 |      2 |

## QC

| sample      | study     | group           |   reads_raw |   reads_trimmed |   bowtie2_overall_% |   aligned_1x_% |   assigned_s0_% |   assigned_s2_% |
|:------------|:----------|:----------------|------------:|----------------:|--------------------:|---------------:|----------------:|----------------:|
| SRX17737873 | GSE214391 | LB_control      |    16880349 |        16812758 |               94.13 |          91.38 |           89.26 |           76.59 |
| SRX17737874 | GSE214391 | LB_control      |    17354534 |        17220898 |               92.16 |          87.49 |           87.53 |           76.32 |
| SRX17737871 | GSE214391 | Selenite_1mM_1h |    18414429 |        17407614 |               94.84 |          88.82 |           89.98 |           76.96 |
| SRX17737872 | GSE214391 | Selenite_1mM_1h |    17933130 |        17860207 |               94.67 |          91.19 |           90.03 |           78.27 |

GSE287362 is known to contain non-KT2440 reads; a low alignment rate there is expected.

## PP_2627 (tssM3) and PP_2628 per sample

Raw -s 0 counts (read pairs for paired-end, reads for single-end) and counts divided by study-wide DESeq2-style size factors; for stranded studies also sense and antisense raw counts.

| study     | sample      | group           |   size_factor_s0 |   PP_2627_raw_s0 |   PP_2627_norm_s0 |   PP_2627_sense_raw |   PP_2627_antisense_raw |   PP_2628_raw_s0 |   PP_2628_norm_s0 |   PP_2628_sense_raw |   PP_2628_antisense_raw |
|:----------|:------------|:----------------|-----------------:|-----------------:|------------------:|--------------------:|------------------------:|-----------------:|------------------:|--------------------:|------------------------:|
| GSE214391 | SRX17737873 | LB_control      |         0.904074 |             1559 |            1724.4 |                 612 |                     947 |             4097 |            4531.7 |                3524 |                     661 |
| GSE214391 | SRX17737874 | LB_control      |         0.866346 |             1417 |            1635.6 |                 549 |                     868 |             4068 |            4695.6 |                3586 |                     564 |
| GSE214391 | SRX17737871 | Selenite_1mM_1h |         1.14894  |             6885 |            5992.5 |                 991 |                    5894 |            24975 |           21737.5 |               21595 |                    3869 |
| GSE214391 | SRX17737872 | Selenite_1mM_1h |         1.11801  |             6642 |            5940.9 |                 875 |                    5767 |            24542 |           21951.5 |               21533 |                    3450 |

Tables: `contrasts.tsv`, `per_sample_counts.tsv`, `qc.tsv`; DESeq2 per contrast: `results/<GSE>/de/de_<pair>_s<k>.tsv`.

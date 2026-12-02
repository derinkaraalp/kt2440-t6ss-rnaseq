# tssM3-only contrasts (task T2): is PP_2628 up as well?

João's package shows tssM3 (PP_2627) up on its own in these six contrasts. In GSE281821 the tssM3 signal was antisense, next to the convergent PP_2628 (− strand), which was itself up (`results/GSE281821/NOTES.md`). Here each contrast is recounted from the FASTQ files with the same pipeline as T1 (featureCounts `-t gene,pseudogene`; PyDESeq2 0.5.2, `~group`, total count ≥ 10, no shrinkage).

João's log2FC is log2((mean TPM + 1) ratio) minus the genome-median shift: compare direction and rough size, not exact values. Thresholds used for the verdict: tssM3 'up' = our log2FC > 0.5; PP_2628 'up' > 1.0; 'flat' = |log2FC| < 0.5. n.t. = not tested (total count < 10). padj in brackets.

## Per contrast (-s 0, unstranded count)

| pair   | study     | contrast                                                               | n (cond/ctrl)   | layout   | strandedness   |   João tssM3 | tssM3 s0         | PP_2628 s0       | vasI3 s0 (João)       | tssA3 s0 (João)        |
|:-------|:----------|:-----------------------------------------------------------------------|:----------------|:---------|:---------------|-------------:|:-----------------|:-----------------|:----------------------|:-----------------------|
| P013   | GSE118554 | Citrate_sole_carbon vs Glucose_sole_carbon_control                     | 3/3             | SINGLE   | reverse (-s 2) |         0.66 | +0.83 (0.00018)  | +1.41 (1.1e-12)  | +0.59 (0.71) (-0.08)  | +0.15 (0.87) (-0.12)   |
| P016   | GSE149827 | Evolved_glucose_M9 vs WT_glucose_M9_external_reference                 | 2/4             | PAIRED   | reverse (-s 2) |         1.5  | +1.39 (5.1e-15)  | +3.89 (2.2e-130) | -0.35 (0.5) (-0.41)   | -0.22 (0.7) (-0.34)    |
| P020   | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate vs WT_glucose_M9_external_reference | 2/4             | PAIRED   | reverse (-s 2) |         0.74 | +0.66 (0.034)    | +1.92 (2.3e-22)  | -0.86 (0.25) (-0.37)  | -0.34 (0.72) (-0.14)   |
| P021   | GSE214391 | Selenite_1mM_1h vs LB_control                                          | 2/2             | SINGLE   | reverse (-s 2) |         1.8  | +1.83 (6.8e-140) | +2.24 (1.7e-290) | -0.98 (0.012) (-0.79) | -0.88 (0.0024) (-0.70) |
| P025   | GSE287362 | Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control          | 2/2             | SINGLE   | forward (-s 1) |         1.61 | +1.76 (0.00087)  | -0.19 (0.86)     | +0.57 (n.a.) (+0.25)  | -0.63 (0.7) (-0.25)    |
| P026   | GSE287362 | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control          | 2/2             | SINGLE   | forward (-s 1) |         1.36 | +1.70 (2.5e-06)  | -0.10 (0.88)     | -1.00 (n.a.) (-0.85)  | +0.00 (n.a.) (-0.54)   |

## Stranded studies: tssM3 sense vs antisense

Sense: DESeq2 on the count at the called strandedness. Antisense: mean normalised antisense counts (sense-table size factors), log2((cond + 0.5) / (ctrl + 0.5)), no test. Antisense %: share of all tssM3 reads in the contrast's samples.

| pair   | strandedness   | tssM3 sense     |   tssM3 antisense (descriptive) |   tssM3 antisense % | PP_2628 sense    |
|:-------|:---------------|:----------------|--------------------------------:|--------------------:|:-----------------|
| P013   | reverse (-s 2) | +0.25 (0.48)    |                            1.24 |                63   | +1.54 (1.5e-14)  |
| P016   | reverse (-s 2) | -0.44 (0.069)   |                            3.34 |                70.6 | +3.92 (8e-129)   |
| P020   | reverse (-s 2) | +0.25 (0.58)    |                            1.68 |                42.9 | +1.90 (1.6e-19)  |
| P021   | reverse (-s 2) | +0.34 (0.0077)  |                            2.34 |                81.7 | +2.26 (3.3e-279) |
| P025   | forward (-s 1) | +1.97 (0.00017) |                            1.19 |                13.3 | -0.42 (0.64)     |
| P026   | forward (-s 1) | +1.79 (3.7e-06) |                            0.49 |                 8   | -0.02 (0.97)     |

## Read-start stacks inside tssM3

Primary reads, MAPQ ≥ 10, starting inside tssM3 on its sense strand (both strands for unstranded studies). Top read start = most common start among the condition samples. log2FC here is descriptive (reads / DESeq2 size factors, pseudocount 0.5). A contrast is flagged when ≥ 30 % of the condition's tssM3 reads come from one stack: then the 'tssM3 up' signal is a short RNA (or duplicate) species, not tssM3 mRNA.

| pair   |   top read start |   cond reads within ±75 bp (%) |   ctrl reads within ±75 bp (%) |   tssM3 reads log2FC, all |   without the stack |
|:-------|-----------------:|-------------------------------:|-------------------------------:|--------------------------:|--------------------:|
| P013   |        3,003,834 |                           23.6 |                           19.3 |                      0.22 |                0.16 |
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

- **P013** (GSE118554, Citrate_sole_carbon vs Glucose_sole_carbon_control): tssM3 up (+0.83) with PP_2628 up (+1.41): fits read-through; stranded: the rise is antisense (sense +0.25 (0.48), antisense +1.24).
- **P016** (GSE149827, Evolved_glucose_M9 vs WT_glucose_M9_external_reference): tssM3 up (+1.39) with PP_2628 up (+3.89): fits read-through; stranded: the rise is antisense (sense -0.44 (0.069), antisense +3.34).
- **P020** (GSE149827, WT_glucose_M9_TEA_hydrogen_sulfate vs WT_glucose_M9_external_reference): tssM3 up (+0.66) with PP_2628 up (+1.92): fits read-through; stranded: the rise is antisense (sense +0.25 (0.58), antisense +1.68).
- **P021** (GSE214391, Selenite_1mM_1h vs LB_control): tssM3 up (+1.83) with PP_2628 up (+2.24): fits read-through; stranded: the rise is antisense (sense +0.34 (0.0077), antisense +2.34).
- **P025** (GSE287362, Solid_surface_M9_citrate_12h vs Liquid_M9_citrate_12h_control): tssM3 up (+1.76) while PP_2628 is flat (-0.19): argues against read-through; stranded: tssM3 sense itself is up (+1.97, padj 0.00017); caution: 68 % of the condition's tssM3 reads start within 75 bp of 3,005,146 (one read stack); without them tssM3 changes +0.31 instead of +1.98.
- **P026** (GSE287362, Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control): tssM3 up (+1.70) while PP_2628 is flat (-0.10): argues against read-through; stranded: tssM3 sense itself is up (+1.79, padj 3.7e-06); caution: 66 % of the condition's tssM3 reads start within 75 bp of 3,005,146 (one read stack); without them tssM3 changes +0.50 instead of +1.81.

## Strandedness (featureCounts assigned; frac_s1 = s1 / (s1 + s2))

| sample      | study     |   assigned_s0 |   assigned_s1 |   assigned_s2 |   frac_s1 |   frac_s2 |   call |
|:------------|:----------|--------------:|--------------:|--------------:|----------:|----------:|-------:|
| SRX4552613  | GSE118554 |      55572783 |        346291 |      55246080 |    0.0062 |    0.9938 |      2 |
| SRX4552614  | GSE118554 |      56551512 |        401109 |      56166873 |    0.0071 |    0.9929 |      2 |
| SRX4552615  | GSE118554 |      68376220 |        383220 |      68023582 |    0.0056 |    0.9944 |      2 |
| SRX4552619  | GSE118554 |      67760508 |        339761 |      67439227 |    0.005  |    0.995  |      2 |
| SRX4552620  | GSE118554 |      20536042 |       1762091 |      18779199 |    0.0858 |    0.9142 |      2 |
| SRX4552621  | GSE118554 |      21500427 |        961303 |      20543304 |    0.0447 |    0.9553 |      2 |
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

Paired-end: read pairs, `aligned_once_%` = concordantly exactly once; single-end: reads, aligned exactly once. `assigned_called_s_%` = featureCounts at the called strandedness. GSE287362 is known to contain non-KT2440 reads, so a low alignment rate there is expected. A high rRNA share (GSE118554: > 90 %) leaves few mRNA reads and many multi-mapped reads (rRNA operons), hence the low `aligned_once_%`.

| sample      | study     | group                              | layout   |   input (pairs / reads) |   after fastp |   runs |   aligned_% |   aligned_once_% |   assigned_s0_% |   assigned_called_s_% |   rRNA_%_of_assigned_s0 |
|:------------|:----------|:-----------------------------------|:---------|------------------------:|--------------:|-------:|------------:|-----------------:|----------------:|----------------------:|------------------------:|
| SRX4552613  | GSE118554 | Citrate_sole_carbon                | SINGLE   |                57982776 |      57764047 |      2 |       99.66 |             9.21 |           96.21 |                 95.64 |                    93.1 |
| SRX4552614  | GSE118554 | Citrate_sole_carbon                | SINGLE   |                58705659 |      58496297 |      2 |       99.73 |             7.9  |           96.68 |                 96.02 |                    94.2 |
| SRX4552615  | GSE118554 | Citrate_sole_carbon                | SINGLE   |                71184603 |      71006421 |      2 |       99.71 |             9.92 |           96.3  |                 95.8  |                    92.4 |
| SRX4552619  | GSE118554 | Glucose_sole_carbon_control        | SINGLE   |                70657144 |      70349530 |      2 |       99.78 |             9.17 |           96.32 |                 95.86 |                    93.5 |
| SRX4552620  | GSE118554 | Glucose_sole_carbon_control        | SINGLE   |                21089297 |      21044953 |      2 |       99.77 |             8    |           97.58 |                 89.23 |                    93.2 |
| SRX4552621  | GSE118554 | Glucose_sole_carbon_control        | SINGLE   |                21996209 |      21957374 |      2 |       99.76 |             6.44 |           97.92 |                 93.56 |                    94.6 |
| SRX8245732  | GSE149827 | Evolved_glucose_M9                 | PAIRED   |                10945503 |      10531199 |      1 |       99.78 |            77.89 |           82.43 |                 81.65 |                     8.5 |
| SRX8245733  | GSE149827 | Evolved_glucose_M9                 | PAIRED   |                12043970 |      11504469 |      1 |       99.72 |            78.41 |           81.96 |                 81.15 |                     7.4 |
| SRX8245724  | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | PAIRED   |                10079456 |       9026748 |      1 |       99.55 |            87.17 |           88.69 |                 86.37 |                     2   |
| SRX8245725  | GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate | PAIRED   |                 8961587 |       8037175 |      1 |       99.5  |            89.19 |           88.61 |                 86.41 |                     1   |
| SRX8245718  | GSE149827 | WT_glucose_M9_external_reference   | PAIRED   |                 9040990 |       8136737 |      1 |       99.36 |            88.48 |           87.39 |                 84.94 |                     1.4 |
| SRX8245719  | GSE149827 | WT_glucose_M9_external_reference   | PAIRED   |                 9044936 |       8092970 |      1 |       99.48 |            88.36 |           88.84 |                 86.86 |                     2.4 |
| SRX8245720  | GSE149827 | WT_glucose_M9_external_reference   | PAIRED   |                13080210 |      12350205 |      1 |       99.76 |            79.07 |           84.81 |                 83.95 |                     7.1 |
| SRX8245721  | GSE149827 | WT_glucose_M9_external_reference   | PAIRED   |                11907587 |      11309023 |      1 |       99.84 |            75.92 |           85.26 |                 84.48 |                    13   |
| SRX17737873 | GSE214391 | LB_control                         | SINGLE   |                16880349 |      16812758 |      1 |       94.13 |            91.38 |           89.26 |                 76.59 |                     0.3 |
| SRX17737874 | GSE214391 | LB_control                         | SINGLE   |                17354534 |      17220898 |      1 |       92.16 |            87.49 |           87.53 |                 76.32 |                     2.6 |
| SRX17737871 | GSE214391 | Selenite_1mM_1h                    | SINGLE   |                18414429 |      17407614 |      1 |       94.84 |            88.82 |           89.98 |                 76.96 |                     4.8 |
| SRX17737872 | GSE214391 | Selenite_1mM_1h                    | SINGLE   |                17933130 |      17860207 |      1 |       94.67 |            91.19 |           90.03 |                 78.27 |                     2   |
| SRX27388800 | GSE287362 | Liquid_M9_citrate_12h_control      | SINGLE   |                14962091 |      14820501 |      1 |       62.99 |            42.41 |           51.11 |                 41.72 |                    39.4 |
| SRX27388801 | GSE287362 | Liquid_M9_citrate_12h_control      | SINGLE   |                14488551 |      14427497 |      1 |       75.17 |            64.55 |           62.47 |                 55.79 |                    16   |
| SRX27388804 | GSE287362 | Liquid_M9_citrate_24h_control      | SINGLE   |                12468214 |      12401804 |      1 |       79.32 |            67.7  |           65.28 |                 58.92 |                    17.2 |
| SRX27388805 | GSE287362 | Liquid_M9_citrate_24h_control      | SINGLE   |                12579146 |      12502467 |      1 |       73.72 |            51.62 |           58.1  |                 50.16 |                    37.6 |
| SRX27388802 | GSE287362 | Solid_surface_M9_citrate_12h       | SINGLE   |                15652042 |      15641024 |      1 |       76.32 |            59.46 |           66.45 |                 58.87 |                    24.7 |
| SRX27388803 | GSE287362 | Solid_surface_M9_citrate_12h       | SINGLE   |                15659539 |      15654004 |      1 |       55.66 |            24.73 |           48.86 |                 39.32 |                    62.9 |
| SRX27388806 | GSE287362 | Solid_surface_M9_citrate_24h       | SINGLE   |                12001190 |      11914158 |      1 |       76.9  |            62.17 |           67.14 |                 60.13 |                    21.1 |
| SRX27388807 | GSE287362 | Solid_surface_M9_citrate_24h       | SINGLE   |                17174482 |      17164075 |      1 |       69.9  |            48.37 |           61.82 |                 52.76 |                    33.9 |

## PP_2627 (tssM3) and PP_2628 per sample

Raw -s 0 counts (read pairs for paired-end, reads for single-end) and counts divided by study-wide DESeq2-style size factors; for stranded studies also sense and antisense raw counts.

| study     | sample      | group                              |   size_factor_s0 |   PP_2627_raw_s0 |   PP_2627_norm_s0 |   PP_2627_sense_raw |   PP_2627_antisense_raw |   PP_2628_raw_s0 |   PP_2628_norm_s0 |   PP_2628_sense_raw |   PP_2628_antisense_raw |
|:----------|:------------|:-----------------------------------|-----------------:|-----------------:|------------------:|--------------------:|------------------------:|-----------------:|------------------:|--------------------:|------------------------:|
| GSE118554 | SRX4552613  | Citrate_sole_carbon                |         1.48836  |              503 |             338   |                 182 |                     322 |             1263 |             848.6 |                1413 |                      29 |
| GSE118554 | SRX4552614  | Citrate_sole_carbon                |         1.45907  |              534 |             366   |                 190 |                     345 |             1499 |            1027.4 |                1717 |                      29 |
| GSE118554 | SRX4552615  | Citrate_sole_carbon                |         1.823    |              711 |             390   |                 219 |                     496 |             2012 |            1103.7 |                2270 |                      35 |
| GSE118554 | SRX4552619  | Glucose_sole_carbon_control        |         1.33282  |              247 |             185.3 |                 121 |                     128 |              472 |             354.1 |                 514 |                      38 |
| GSE118554 | SRX4552620  | Glucose_sole_carbon_control        |         0.453353 |              107 |             236   |                  63 |                      46 |              175 |             386   |                 175 |                      20 |
| GSE118554 | SRX4552621  | Glucose_sole_carbon_control        |         0.433477 |               87 |             200.7 |                  39 |                      48 |              167 |             385.3 |                 171 |                      15 |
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

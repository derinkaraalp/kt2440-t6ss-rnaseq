# T10 — reading the unstranded HNS library by coverage shape

Strand cannot be recovered from an unstranded library, but position can. Over tssM3 the two known antisense sources sit at fixed places — PP_2628 read-through on the 3′ end (T3) and the ~200 nt antisense RNA at 3,005,230-3,005,455 (T7) — and neither reaches the 5′ half. **r53** = log2(mean depth over the tssM3 5′ window / mean depth over its 3′ kb), measured **without using strand** in every study, so the stranded ones calibrate it.

Windows (1-based, inclusive): `w5_tssM3_5prime` 3,003,420-3,005,100, `stack_3005146` 3,005,101-3,005,229, `asRNA` 3,005,230-3,005,455, `w_mid` 3,005,456-3,006,099, `w3_tssM3_3prime` 3,006,100-3,007,040. Fragments are proper pairs (or single reads) with MAPQ >= 10; depth is divided by each sample's median-of-ratios size factor, so values compare within a study, not between studies. `r53` is a ratio of two windows in the same sample and does compare between studies.

## Calibration, and the validation it doubles as

Over 19 groups from 8 independent studies, spanning sense shares 0.13-0.96: **Spearman +0.93**, R² 0.91, residual sd 0.082 (sense share = 0.146 x r53 + 0.660). The groups whose answer is already known from the strand — GSE281821 ppGpp0, GSE149827 evolved, GSE214391 selenite at one end; GSE287362 and ALE at the other — are separated by the statistic alone, which is what makes it usable on the unstranded study.

| study     | group                              |   n |   tssM3_sense_share |     r53 |   sense_share_from_shape |     f5 |
|:----------|:-----------------------------------|----:|--------------------:|--------:|-------------------------:|-------:|
| GSE149827 | Evolved_glucose_M9                 |   2 |              0.1335 | -3.5484 |                    0.143 | 0.1227 |
| GSE214391 | Selenite_1mM_1h                    |   2 |              0.1378 | -4.2612 |                    0.039 | 0.0784 |
| GSE281821 | ppGpp0_mutant                      |   3 |              0.1925 | -2.8496 |                    0.245 | 0.178  |
| GSE118554 | Citrate_sole_carbon                |   3 |              0.3408 | -1.7815 |                    0.401 | 0.2995 |
| GSE214391 | LB_control                         |   2 |              0.39   | -1.843  |                    0.392 | 0.2859 |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |   2 |              0.4456 | -1.3055 |                    0.47  | 0.3577 |
| GSE118554 | Glucose_sole_carbon_control        |   3 |              0.5041 | -0.6436 |                    0.567 | 0.4523 |
| GSE281821 | WT_KT2440tel                       |   3 |              0.5705 | -0.3757 |                    0.606 | 0.4622 |
| GSE333645 | RBDO                               |   2 |              0.5855 | -0.1138 |                    0.644 | 0.5186 |
| GSE149827 | WT_glucose_M9_external_reference   |   4 |              0.6782 |  0.1918 |                    0.688 | 0.5377 |
| GSE322955 | M9_glucose                         |   2 |              0.6926 |  0.0042 |                    0.661 | 0.5332 |
| GSE333645 | Gluconate                          |   2 |              0.7024 |  0.5836 |                    0.745 | 0.5844 |
| GSE333645 | R3HB                               |   2 |              0.7115 |  0.7244 |                    0.766 | 0.62   |
| GSE322955 | M9_glucose_NaCl                    |   2 |              0.7156 |  0.6162 |                    0.75  | 0.6176 |
| GSE287362 | Liquid_M9_citrate_12h_control      |   2 |              0.8072 |  1.3981 |                    0.864 | 0.6738 |
| GSE287362 | Liquid_M9_citrate_24h_control      |   2 |              0.8522 |  1.7064 |                    0.909 | 0.5889 |
| GSE287362 | Solid_surface_M9_citrate_12h       |   2 |              0.8786 |  0.9186 |                    0.794 | 0.1705 |
| GSE287362 | Solid_surface_M9_citrate_24h       |   2 |              0.9321 |  1.1525 |                    0.828 | 0.1172 |
| ALE       | galETKM_A6                         |   2 |              0.9613 |  0.412  |                    0.72  | 0.4938 |

### The unstranded groups, placed on it

| study       | group          |   n |     r53 |   sense_share_from_shape |
|:------------|:---------------|----:|--------:|-------------------------:|
| HNS_protein | WT_noplasmid   |   2 | -1.9553 |                    0.375 |
| HNS_protein | WT_pCAR1       |   2 | -1.7965 |                    0.399 |
| HNS_protein | turA_noplasmid |   2 | -2.8136 |                    0.25  |
| HNS_protein | turA_pCAR1     |   2 | -1.6185 |                    0.424 |

Read with the residual sd, that is an estimated sense share of roughly ±0.16.

## Where the coverage gain sits, per contrast

`gain_*` are log2 ratios of mean normalised depth, condition over control. A gain confined to the 3′ kb or to the antisense RNA is read-through-like; one that lifts the 5′ window as well is sense-like.

| study       | contrast                                                      | known_tssM3                                |   gain_w5_tssM3_5prime |   gain_asRNA |   gain_w3_tssM3_3prime |   gain_PP_2628 |   gain_3prime_minus_5prime |
|:------------|:--------------------------------------------------------------|:-------------------------------------------|-----------------------:|-------------:|-----------------------:|---------------:|---------------------------:|
| GSE281821   | ppGpp0_mutant vs WT_KT2440tel                                 | antisense (T3 read-through)                |                  0.055 |        0.052 |                  2.529 |          2.503 |                      2.474 |
| GSE149827   | Evolved_glucose_M9 vs WT_glucose_M9_external_reference        | antisense (T2 P016)                        |                 -0.459 |       -0.269 |                  3.281 |          3.935 |                      3.74  |
| GSE214391   | Selenite_1mM_1h vs LB_control                                 | antisense (T2 P021)                        |                 -0.045 |        0.654 |                  2.374 |          2.258 |                      2.419 |
| GSE118554   | Citrate_sole_carbon vs Glucose_sole_carbon_control            | antisense (T2 P013)                        |                  0.165 |       -0.059 |                  1.302 |          1.403 |                      1.137 |
| GSE333645   | RBDO vs Gluconate                                             | antisense (T4)                             |                 -0.079 |       -0.522 |                  0.618 |          1.752 |                      0.697 |
| GSE322955   | M9_glucose_NaCl vs M9_glucose                                 | sense (T9 P031, +1.32)                     |                  1.56  |        1.732 |                  0.948 |          0.342 |                     -0.612 |
| GSE287362   | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control | sense, but a 51 nt stack (T2 P026)         |                 -0.624 |        2.698 |                 -0.07  |         -0.181 |                      0.554 |
| HNS_protein | turA_pCAR1 vs WT_pCAR1                                        | unknown, unstranded (T10 H1)               |                  0.242 |        0.471 |                  0.064 |         -0.193 |                     -0.178 |
| HNS_protein | turA_noplasmid vs WT_noplasmid                                | unknown, unstranded (T10 H2)               |                 -0.391 |       -0.343 |                  0.467 |          0.374 |                      0.858 |
| HNS_protein | WT_pCAR1 vs WT_noplasmid                                      | unknown, unstranded (T10 H3)               |                  0.431 |        2.027 |                  0.272 |         -0.43  |                     -0.159 |
| HNS_protein | turA_pCAR1 vs WT_noplasmid                                    | unknown, unstranded (T10 H4 = João's HNS1) |                  0.673 |        2.498 |                  0.336 |         -0.622 |                     -0.337 |

## How far the statistic carries: every K3 gene

The same test was run on thirds of every K3 gene, and correlated against that gene's own sense share across the stranded groups. It is a genuine test only where the antisense has a known position. tssM3 is the gene it was designed for, and it is also the only one that works; for the rest, a strand-blind estimate of the sense share is not available and the DESeq2 contrasts in `../SUMMARY.md` carry that part. tssM3 (PP_2627) scores lower here than above because this check splits every gene into equal thirds, while `r53` uses the windows chosen from where the read-through and the antisense RNA actually sit.

| gene    | strand   |   n_groups |   spearman |   sense_share_min |   sense_share_max |
|:--------|:---------|-----------:|-----------:|------------------:|------------------:|
| PP_2627 | +        |         19 |       0.85 |              0.13 |              0.96 |
| PP_2619 | -        |         19 |       0.72 |              0    |              0.85 |
| PP_2617 | -        |         19 |       0.63 |              0.07 |              0.92 |
| PP_2622 | -        |         17 |       0.54 |              0    |              1    |
| PP_2623 | -        |         19 |       0.46 |              0.1  |              0.96 |
| PP_2626 | +        |         19 |       0.38 |              0.39 |              0.99 |
| PP_2624 | -        |         19 |       0.37 |              0.14 |              1    |
| PP_2611 | -        |         19 |       0.32 |              0.04 |              0.56 |
| PP_2620 | -        |         19 |       0.32 |              0.1  |              0.96 |
| PP_2616 | -        |         19 |       0.28 |              0.01 |              0.59 |
| PP_2612 | -        |         19 |       0.07 |              0.21 |              0.78 |
| PP_2628 | -        |         19 |       0.07 |              0.46 |              0.99 |
| PP_2621 | -        |         19 |      -0.03 |              0    |              0.75 |
| PP_2615 | -        |         19 |      -0.12 |              0.01 |              0.89 |
| PP_2625 | +        |         19 |      -0.15 |              0.5  |              1    |
| PP_2614 | -        |         19 |      -0.49 |              0.16 |              0.91 |
| PP_2613 | -        |         19 |      -0.6  |              0.02 |              0.84 |
| PP_2618 | -        |         19 |      -0.71 |              0.02 |              0.82 |

## Caveats

- The calibration is for **tssM3 only**, for the reason the table above gives.

- It assumes HNS_protein's antisense comes from the same two sources as everywhere else. PP_2628 is the highest-covered feature of the region there, so read-through is at least plausible, but this is an inference from position, not a measurement of strand.

- `f5` (the share of tssM3 coverage in the 5′ window) is reported too and should **not** be read: the GSE287362 solid-surface groups are ~90 % sense yet score low on it, because their coverage is one 51 nt stack (T7). A localised sense feature looks antisense-like to `f5`; `r53` avoids that window entirely.

## Is the antisense RNA in this window the one T7 described?

T7 gave the RNA its ends: 5′ (the higher coordinate, it is on the − strand) 3,005,438 and 3,005,451–456; 3′ 3,005,229–233 and 3,005,270–273. This test takes paired-end fragments lying wholly inside 3,005,150–3,005,520 and 100–350 bp long, and asks how often their ends land on those positions (±2 bp). Single-end libraries are left out: there a read end is where the read stops, not where the RNA does. Chance level, from the share of the window the end sets cover: 4.0 % high end, 4.6 % low end, 0.19 % both.

| study       |   n_fragments |   hi_end_T7_% |   lo_end_T7_% |   both_ends_T7_% |
|:------------|--------------:|--------------:|--------------:|-----------------:|
| ALE         |           267 |          18.3 |          15.4 |              5.3 |
| GSE149827   |            65 |          36.9 |          35.4 |             15.4 |
| GSE281821   |            66 |          27.3 |          31.8 |             15.2 |
| GSE322955   |            44 |          40.9 |          29.5 |             11.4 |
| GSE333645   |           409 |          52.6 |          30.6 |             20.8 |
| HNS_protein |           705 |          12.5 |          12.6 |              1.6 |

Per sample: `asrna_ends.tsv`.

Tables: `per_sample.tsv`, `per_group.tsv`, `per_contrast.tsv`, `asrna_ends.tsv`. Figure: `calibration.png`.

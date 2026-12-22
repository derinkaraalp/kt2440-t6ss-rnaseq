# T10 — reading the unstranded HNS library by coverage shape

Strand cannot be recovered from an unstranded library, but position can. Over tssM3 the two known antisense sources sit at fixed places — PP_2628 read-through on the 3′ end (T3) and the ~200 nt antisense RNA at 3,005,230-3,005,455 (T7) — and neither reaches the 5′ half. **r53** = log2(mean depth over the tssM3 5′ window / mean depth over its 3′ kb), measured **without using strand** in every study, so the stranded ones calibrate it.

Windows (1-based, inclusive): `w5_tssM3_5prime` 3,003,420-3,005,100, `stack_3005146` 3,005,101-3,005,229, `asRNA` 3,005,230-3,005,455, `w_mid` 3,005,456-3,006,099, `w3_tssM3_3prime` 3,006,100-3,007,040. Fragments are proper pairs (or single reads) with MAPQ >= 10; depth is divided by each sample's median-of-ratios size factor, so values compare within a study, not between studies. `r53` is a ratio of two windows in the same sample and does compare between studies.

## Calibration, and what it is worth out of sample

Over 32 groups from 9 independent studies, spanning sense shares 0.13-0.96: **Spearman +0.97**, R² 0.90, residual sd 0.067 (sense share = 0.146 x r53 + 0.644).

That fit is in-sample. Holding out one whole study at a time and predicting its groups from the other 8 gives mean |error| 0.048 and RMSE 0.071 over 32 groups (`calibration_loso.tsv`). That is the figure to read for a new study.

Where it works and where it does not: the statistic separates the antisense-dominated end cleanly (GSE281821 ppGpp0, GSE149827 evolved, GSE214391 selenite all sit below r53 = -2.8) and then saturates. Above about r53 = 0.2 it carries little information: the largest residual in the table is **ALE galETKM_A6**, truly 0.96 sense but predicted 0.70, sitting in the same r53 band as groups that really are about 0.70. So it is usable over roughly 0.1-0.7, which is the range the unstranded groups fall in, and it should not be used to call anything above that.

| study     | group                              |   n |   tssM3_sense_share |     r53 |   sense_share_from_shape |     f5 |
|:----------|:-----------------------------------|----:|--------------------:|--------:|-------------------------:|-------:|
| GSE149827 | Evolved_glucose_M9                 |   2 |              0.1335 | -3.5484 |                    0.126 | 0.1227 |
| GSE214391 | Selenite_1mM_1h                    |   2 |              0.1378 | -4.2612 |                    0.022 | 0.0784 |
| GSE281821 | ppGpp0_mutant                      |   3 |              0.1925 | -2.8496 |                    0.228 | 0.178  |
| GSE118554 | Citrate_sole_carbon                |   3 |              0.3408 | -1.7815 |                    0.384 | 0.2995 |
| GSE85475  | WT_control_0min                    |   3 |              0.3505 | -1.7035 |                    0.395 | 0.3145 |
| GSE214391 | LB_control                         |   2 |              0.39   | -1.843  |                    0.375 | 0.2859 |
| GSE85475  | IP_7min                            |   3 |              0.4078 | -1.3729 |                    0.444 | 0.3511 |
| GSE85475  | NaCl_7min                          |   3 |              0.4115 | -1.1102 |                    0.482 | 0.3654 |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |   2 |              0.4456 | -1.3055 |                    0.454 | 0.3577 |
| GSE85475  | H2O2_7min                          |   3 |              0.4614 | -1.0783 |                    0.487 | 0.412  |
| GSE85475  | NaCl_60min                         |   3 |              0.47   | -1.3909 |                    0.441 | 0.308  |
| GSE118554 | Glucose_sole_carbon_control        |   3 |              0.5041 | -0.6436 |                    0.55  | 0.4523 |
| GSE281821 | WT_KT2440tel                       |   3 |              0.5705 | -0.3757 |                    0.589 | 0.4622 |
| GSE85475  | IP_60min                           |   3 |              0.5805 | -0.5258 |                    0.567 | 0.4721 |
| GSE333645 | RBDO                               |   2 |              0.5855 | -0.1138 |                    0.628 | 0.5186 |
| ALE       | galETKM_A5                         |   2 |              0.59   | -0.0668 |                    0.634 | 0.5129 |
| ALE       | xylD_A4                            |   2 |              0.6117 | -0.0301 |                    0.64  | 0.5047 |
| ALE       | xylD_A1                            |   2 |              0.6278 |  0.1151 |                    0.661 | 0.4996 |
| ALE       | xylD_A3                            |   2 |              0.6578 |  0.2494 |                    0.681 | 0.549  |
| ALE       | galETKM_A8                         |   2 |              0.6578 |  0.3719 |                    0.698 | 0.5762 |
| GSE149827 | WT_glucose_M9_external_reference   |   4 |              0.6782 |  0.1918 |                    0.672 | 0.5377 |
| ALE       | xylD_A2                            |   2 |              0.6802 |  0.2618 |                    0.682 | 0.5467 |
| GSE322955 | M9_glucose                         |   2 |              0.6926 |  0.0042 |                    0.645 | 0.5332 |
| GSE333645 | Gluconate                          |   2 |              0.7024 |  0.5836 |                    0.729 | 0.5844 |
| GSE333645 | R3HB                               |   2 |              0.7115 |  0.7244 |                    0.75  | 0.62   |
| GSE322955 | M9_glucose_NaCl                    |   2 |              0.7156 |  0.6162 |                    0.734 | 0.6176 |
| GSE85475  | H2O2_60min                         |   3 |              0.725  |  0.5802 |                    0.729 | 0.6238 |
| GSE287362 | Liquid_M9_citrate_12h_control      |   2 |              0.8072 |  1.3981 |                    0.848 | 0.6738 |
| GSE287362 | Liquid_M9_citrate_24h_control      |   2 |              0.8522 |  1.7064 |                    0.893 | 0.5889 |
| GSE287362 | Solid_surface_M9_citrate_12h       |   2 |              0.8786 |  0.9186 |                    0.778 | 0.1705 |
| GSE287362 | Solid_surface_M9_citrate_24h       |   2 |              0.9321 |  1.1525 |                    0.812 | 0.1172 |
| ALE       | galETKM_A6                         |   2 |              0.9613 |  0.4119 |                    0.704 | 0.4938 |

### The unstranded groups, placed on it

| study       | group          |   n |     r53 |   sense_share_from_shape |
|:------------|:---------------|----:|--------:|-------------------------:|
| HNS_protein | WT_noplasmid   |   2 | -1.9553 |                    0.359 |
| HNS_protein | WT_pCAR1       |   2 | -1.7965 |                    0.382 |
| HNS_protein | turA_noplasmid |   2 | -2.8136 |                    0.233 |
| HNS_protein | turA_pCAR1     |   2 | -1.6185 |                    0.408 |

Read with the residual sd, that is an estimated sense share of roughly ±0.13, and with the leave-one-study-out error ±0.14 — wide enough that these groups cannot be ordered against each other. What survives the band is that all of them are well under half sense.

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
| ALE         | galETKM_A6 vs xylD_A1+xylD_A2+xylD_A3+xylD_A4                 | unknown (T10 L3)                           |                  2.531 |        3.269 |                  2.276 |          0.554 |                     -0.255 |
| ALE         | galETKM_A6 vs galETKM_A5+galETKM_A8                           | unknown (T10 L1)                           |                  2.428 |        3.388 |                  2.146 |          0.502 |                     -0.282 |
| HNS_protein | turA_pCAR1 vs WT_pCAR1                                        | unknown, unstranded (T10 H1)               |                  0.242 |        0.471 |                  0.064 |         -0.193 |                     -0.178 |
| HNS_protein | turA_noplasmid vs WT_noplasmid                                | unknown, unstranded (T10 H2)               |                 -0.391 |       -0.343 |                  0.467 |          0.374 |                      0.858 |
| HNS_protein | WT_pCAR1 vs WT_noplasmid                                      | unknown, unstranded (T10 H3)               |                  0.431 |        2.027 |                  0.272 |         -0.43  |                     -0.159 |
| HNS_protein | turA_pCAR1 vs WT_noplasmid                                    | unknown, unstranded (T10 H4 = João's HNS1) |                  0.673 |        2.498 |                  0.336 |         -0.622 |                     -0.337 |

### The divergent gap and unit B

The windows above are all inside tssM3. The internal-promoter idea is about the 326 bp gap between the two units (3,000,996-3,001,321) and about unit B as a whole, so those are measured too. Unit B is sliced from its 3′ end (PP_2610) to its 5′ end (PP_2624): a promoter change lifts the slices together, read-through from the convergent neighbour decays along them. **These gains are strand-blind, and the gap is exactly where they are misleading: the window holds the 3′ end of one transcript and the 5′ end of the other, so a single number over it mixes the two. The same-size window moved into either neighbouring gene gains as much. For the gap, read `../gap/GAP.md`, which splits it by strand; the column here is kept only as the strand-blind view.**

| study       | contrast                                                      |   gain_K3_gap_326bp |   gain_K3_unitA |   gain_K3_unitB |   gain_K3_unitB_1of5 |   gain_K3_unitB_2of5 |   gain_K3_unitB_3of5 |   gain_K3_unitB_4of5 |   gain_K3_unitB_5of5 |
|:------------|:--------------------------------------------------------------|--------------------:|----------------:|----------------:|---------------------:|---------------------:|---------------------:|---------------------:|---------------------:|
| GSE281821   | ppGpp0_mutant vs WT_KT2440tel                                 |               1.383 |           1.325 |          -0.313 |                0.278 |               -0.306 |               -0.431 |               -0.539 |               -0.51  |
| GSE149827   | Evolved_glucose_M9 vs WT_glucose_M9_external_reference        |               0.061 |           1.492 |          -0.221 |               -0.102 |                0.101 |               -0.575 |               -0.264 |                0.116 |
| GSE214391   | Selenite_1mM_1h vs LB_control                                 |              -0.798 |           1.674 |          -0.119 |                0.623 |               -0.045 |               -0.135 |               -0.086 |               -0.775 |
| GSE118554   | Citrate_sole_carbon vs Glucose_sole_carbon_control            |               2.587 |           0.719 |           0.527 |                0.163 |                0.091 |                0.654 |                0.643 |                1.28  |
| GSE333645   | RBDO vs Gluconate                                             |              -0.642 |           0.106 |           0.488 |               -0.813 |                0.715 |                0.569 |                0.658 |                0.596 |
| GSE322955   | M9_glucose_NaCl vs M9_glucose                                 |               2.6   |           1.276 |           0.988 |                0.495 |                0.888 |                0.678 |                1.138 |                1.841 |
| GSE287362   | Solid_surface_M9_citrate_24h vs Liquid_M9_citrate_24h_control |              -0.263 |           1.557 |          -0.251 |                0.35  |               -0.257 |                0.001 |               -0.293 |               -0.983 |
| ALE         | galETKM_A6 vs xylD_A1+xylD_A2+xylD_A3+xylD_A4                 |               4.876 |           3.231 |           2.485 |                3.256 |                2.495 |                1.415 |                1.84  |                3.433 |
| ALE         | galETKM_A6 vs galETKM_A5+galETKM_A8                           |               6.186 |           3.215 |           2.794 |                3.455 |                2.363 |                1.707 |                2.426 |                4.033 |
| HNS_protein | turA_pCAR1 vs WT_pCAR1                                        |               0.717 |           0.277 |           0.772 |                0.801 |                0.743 |                0.737 |                0.84  |                0.743 |
| HNS_protein | turA_noplasmid vs WT_noplasmid                                |               2.364 |           0.248 |           0.217 |               -0.159 |               -0.031 |                0.375 |               -0.117 |                0.608 |
| HNS_protein | WT_pCAR1 vs WT_noplasmid                                      |               3.427 |           0.629 |           0.714 |                0.343 |                0.576 |                0.39  |                0.721 |                1.274 |
| HNS_protein | turA_pCAR1 vs WT_noplasmid                                    |               4.144 |           0.907 |           1.486 |                1.144 |                1.319 |                1.127 |                1.561 |                2.017 |

## How far the statistic carries: every K3 gene

The same test was run on thirds of every K3 gene, and correlated against that gene's own sense share across the stranded groups. It is a genuine test only where the antisense has a known position. tssM3 is the gene it was designed for, and it is also the only one that works; for the rest, a strand-blind estimate of the sense share is not available and the DESeq2 contrasts in `../SUMMARY.md` carry that part. tssM3 (PP_2627) scores lower here than above because this check splits every gene into equal thirds, while `r53` uses the windows chosen from where the read-through and the antisense RNA actually sit.

| gene    | strand   |   n_groups |   spearman |   sense_share_min |   sense_share_max |
|:--------|:---------|-----------:|-----------:|------------------:|------------------:|
| PP_2627 | +        |         32 |       0.92 |              0.13 |              0.96 |
| PP_2617 | -        |         32 |       0.65 |              0.07 |              0.92 |
| PP_2624 | -        |         32 |       0.58 |              0.14 |              1    |
| PP_2623 | -        |         32 |       0.58 |              0.1  |              0.96 |
| PP_2622 | -        |         30 |       0.5  |              0    |              1    |
| PP_2619 | -        |         32 |       0.48 |              0    |              0.85 |
| PP_2616 | -        |         32 |       0.39 |              0.01 |              0.8  |
| PP_2611 | -        |         32 |       0.19 |              0.04 |              0.75 |
| PP_2626 | +        |         32 |       0.18 |              0.39 |              0.99 |
| PP_2612 | -        |         32 |       0.09 |              0.21 |              0.79 |
| PP_2620 | -        |         32 |       0.01 |              0.1  |              0.96 |
| PP_2621 | -        |         32 |      -0    |              0    |              0.75 |
| PP_2628 | -        |         32 |      -0.14 |              0.46 |              0.99 |
| PP_2625 | +        |         32 |      -0.2  |              0.4  |              1    |
| PP_2618 | -        |         32 |      -0.29 |              0.02 |              0.82 |
| PP_2613 | -        |         32 |      -0.31 |              0.02 |              0.88 |
| PP_2615 | -        |         32 |      -0.42 |              0.01 |              0.92 |
| PP_2614 | -        |         32 |      -0.48 |              0.16 |              0.94 |

## Caveats

- The calibration is for **tssM3 only**, for the reason the table above gives.

- It assumes HNS_protein's antisense comes from the same two sources as everywhere else. PP_2628 is the highest-covered feature of the region there, so read-through is at least plausible, but this is an inference from position, not a measurement of strand.

- `f5` (the share of tssM3 coverage in the 5′ window) is reported too and should **not** be read: the GSE287362 solid-surface groups are ~90 % sense yet score low on it, because their coverage is one 51 nt stack (T7). A localised sense feature looks antisense-like to `f5`; `r53` avoids that window entirely.

## How much of this window is the antisense RNA T7 described?

T7 gave the RNA its ends: 5′ (the higher coordinate, it is on the − strand) 3,005,438 and 3,005,451–456; 3′ 3,005,229–233 and 3,005,270–273. This test takes paired-end fragments lying wholly inside 3,005,150–3,005,520 and 100–350 bp long, and asks how often their ends land on those positions (±2 bp). Single-end libraries are left out: there a read end is where the read stops, not where the RNA does.

The reference rates come from the stranded libraries, where each fragment's strand is known, so both ends of the mixture are measured rather than assumed: a −-strand (antisense) fragment hits both ends 30.0 % of the time (n = 506), a +-strand (tssM3 mRNA) fragment 1.1 % (n = 531). Scattering ends uniformly over the window would give 0.19 %, but that is not the question - the question is how much of the window is small RNA rather than mRNA passing through, and `antisense_share_of_window` solves the two-component mixture.

**What the solved number actually is.** It is the ANTISENSE share of the window, not the share that is T7's RNA. The two would be the same only if every minus-strand fragment there were that RNA, and the stranded studies say they are not: against the minus share their own strand gives directly, the solve is off by a mean of 0.07 (max 0.21, n = 5). The minus-strand reference pool is itself a mixture of intact antisense RNA and other antisense, so the number is an upper bound on how much of the window is T7's molecule.

**Read the interval, not the point.** The unstranded study rests on a handful of both-end hits, so a 95 % binomial interval on that count is carried through the mixture into `share_ci95`.

| study       |   n_fragments |   hi_end_T7_% |   lo_end_T7_% |   both_ends_T7_% |   n_minus |   minus_both_% |   n_plus |   plus_both_% |   antisense_share_of_window |   measured_minus_share |   both_ends_n | share_ci95   |
|:------------|--------------:|--------------:|--------------:|-----------------:|----------:|---------------:|---------:|--------------:|----------------------------:|-----------------------:|--------------:|:-------------|
| ALE         |           453 |          36   |          19.9 |             10.6 |       151 |           31.1 |      302 |           0.3 |                        0.33 |                   0.33 |            48 | 0.23 - 0.43  |
| GSE149827   |            65 |          36.9 |          35.4 |             15.4 |        29 |           24.1 |       36 |           8.3 |                        0.49 |                   0.45 |            10 | 0.19 - 0.79  |
| GSE281821   |            66 |          27.3 |          31.8 |             15.2 |        26 |           38.5 |       40 |           0   |                        0.49 |                   0.39 |            10 | 0.19 - 0.79  |
| GSE322955   |            44 |          40.9 |          29.5 |             11.4 |        25 |           20   |       19 |           0   |                        0.36 |                   0.57 |             5 | 0.04 - 0.68  |
| GSE333645   |           409 |          52.6 |          30.6 |             20.8 |       275 |           30.2 |      134 |           1.5 |                        0.68 |                   0.67 |            85 | 0.54 - 0.82  |
| HNS_protein |           705 |          12.5 |          12.6 |              1.6 |         0 |          nan   |        0 |         nan   |                        0.02 |                 nan    |            11 | 0.00 - 0.05  |

Per sample: `asrna_ends.tsv`; per group: `asrna_ends_per_group.tsv`.

**`asrna_ends_per_group.tsv` should not be read as an estimate.** Per group the same solve has RMSE 0.25 against the directly measured minus share over the 17 stranded groups, and 5 of 21 rows are clipped at 0 or 1. Only the per-study table above carries enough fragments.

Tables: `per_sample.tsv`, `per_group.tsv`, `per_contrast.tsv`, `asrna_ends.tsv`. Figure: `calibration.png`.

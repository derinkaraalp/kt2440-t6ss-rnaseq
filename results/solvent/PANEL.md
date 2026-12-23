# T14 - is the toluene induction of K3 unit B a solvent response?

`pipeline/solvent_panel.py`, applying `docs/T14_prereg.md` with no threshold changed.

## Verdict: **not a solvent response - the toluene arm is something else again**

- rule A (toluene arm mounts a solvent response): does not - ttgABC mean 0.183, 0 member(s) clear the cut.
- rule B (salt arms mount the same response): fires in 0 of 3 - S01 mean -0.680, 0 member(s) clear the cut; S02 mean -0.870, 0 member(s) clear the cut; S11 mean 0.800, 0 member(s) clear the cut.
- rule C (unit B tracks the efflux regulon): does not - rho 0.384 over 95 stranded libraries, against the pre-registered null's 95th percentile of 0.272 (400 level-matched genes, seed 2026); it clears that null but not the absolute cut of 0.4, and the rule needs both. The number is not stable: leave-one-study-out gives 0.322 to 0.508 (-ALE 0.322; -GSE214391 0.347; -GSE287362 0.356; -GSE281821 0.367; -GSE118554 0.372; -GSE149827 0.373; -GSE333645 0.382; -GSE322955 0.439; -GSE85475 0.508), and Pearson on the raw levels gives 0.038. The pre-registered null is also the wrong size - it draws one gene per draw against a three-gene mean - so its percentile of 99.25 flatters the result; a size-matched null of 3-gene means puts it at 98.65 and the whole band, which needs no seed, at 98.79 (p95 0.29).
- rule D (a carbon shift alone is enough): does not - tssB3's level in citrate is 0.076 on 16 sense reads - exactly the 16-read floor - against a 0.3 cut (glucose 0.0183 on 1 reads). Its log2FC of 2.552 is a large point estimate but NOT significant: lfcSE 1.579, baseMean 2.02, 95 % CI [-0.54, 5.65] spanning zero, and DESeq2 assigned no padj. The contrast itself is well powered (1,813 genes at padj<0.05), so the missing padj is independent filtering on a baseMean of 2.02, not a weak experiment.

## Rules A and B

| pair_id   | arm                                           |   mean_lfc |   n_members_over_cut | members_over_cut   | fires   |   tssB3 lfc |   ttgR lfc |   RND set mean_lfc |   RND genes over cut |
|:----------|:----------------------------------------------|-----------:|---------------------:|:-------------------|:--------|------------:|-----------:|-------------------:|---------------------:|
| S18       | mixed carbon = succinate + fructose + toluene |      0.183 |                    0 |                    | False   |       4.438 |      0.051 |             -0.11  |                    0 |
| S01       | NaCl 7 min (GSE85475)                         |     -0.68  |                    0 |                    | False   |       4.865 |      0.6   |             -0.15  |                    0 |
| S02       | NaCl 60 min (GSE85475)                        |     -0.87  |                    0 |                    | False   |       5.992 |      1.445 |              0.539 |                   10 |
| S11       | 0.35 M NaCl (GSE322955)                       |      0.8   |                    0 |                    | False   |       4.492 |      1.903 |             -0.607 |                    4 |

`mean_lfc` is ttgABC's mean log2FC: PP_1386 (ttgA), PP_1385 (ttgB) and PP_1384, the OprM-family outer membrane subunit, whose annotated products name this operon the toluene efflux pump. `RND set` is every chromosomal gene whose product names an RND efflux permease or adaptor subunit, enumerated from the GFF at run time. `ttgR` is the operon's own divergent repressor and is reported beside it, not inside it: a repressor's transcript need not rise when its operon is de-repressed.

## Rule C - does unit B track the efflux regulon across libraries?

|   rho |   null_n |   null_p95 |   percentile_in_null |   null_whole_band_n |   null_whole_band_p95 |   percentile_whole_band |   null_3gene_n |   null_3gene_p95 |   percentile_3gene |   rho_leave_one_study_out_min |   rho_leave_one_study_out_max |   rho_pearson |   n_libraries | fires   | loso                                                                                                                                                      |
|------:|---------:|-----------:|---------------------:|--------------------:|----------------------:|------------------------:|---------------:|-----------------:|-------------------:|------------------------------:|------------------------------:|--------------:|--------------:|:--------|:----------------------------------------------------------------------------------------------------------------------------------------------------------|
| 0.384 |      400 |      0.272 |                99.25 |                1659 |                  0.29 |                   98.79 |           2000 |              0.3 |              98.65 |                         0.322 |                         0.508 |         0.038 |            95 | False   | -ALE 0.322; -GSE214391 0.347; -GSE287362 0.356; -GSE281821 0.367; -GSE118554 0.372; -GSE149827 0.373; -GSE333645 0.382; -GSE322955 0.439; -GSE85475 0.508 |

## Rule D - the carbon control (GSE118554, citrate against glucose, no solvent)

|   citrate level |   glucose level |   citrate raw_total |   glucose raw_total |   tssB3 lfc (citrate vs glucose) |   lfcSE |   baseMean | lfc 95% CI    | padj          | fires   |
|----------------:|----------------:|--------------------:|--------------------:|---------------------------------:|--------:|-----------:|:--------------|:--------------|:--------|
|           0.076 |          0.0183 |                  16 |                   1 |                            2.552 |   1.579 |       2.02 | [-0.54, 5.65] | none assigned | False   |

## Per-subunit detail

| pair_id   |   PP_1386 lfc |   PP_1386 padj |   PP_1386 lower95 |   PP_1385 lfc |   PP_1385 padj |   PP_1385 lower95 |   PP_1384 lfc |   PP_1384 padj |   PP_1384 lower95 |
|:----------|--------------:|---------------:|------------------:|--------------:|---------------:|------------------:|--------------:|---------------:|------------------:|
| S18       |         0.1   |         0.9983 |            -0.389 |         0.17  |         0.9983 |            -0.3   |         0.28  |         0.9983 |            -0.202 |
| S01       |        -0.791 |         0.0005 |            -1.165 |        -0.701 |         0.0005 |            -1.034 |        -0.548 |         0.0257 |            -0.921 |
| S02       |        -0.974 |         0      |            -1.352 |        -0.704 |         0.0002 |            -1.059 |        -0.932 |         0      |            -1.332 |
| S11       |         0.711 |         0.0221 |             0.195 |         0.994 |         0.0006 |             0.492 |         0.694 |         0.0365 |             0.148 |

## Membrane adaptation genes

| pair_id   |   cti lfc |   cfaB lfc |   cls lfc |   clsB lfc |
|:----------|----------:|-----------:|----------:|-----------:|
| S18       |    -0.35  |     -0.357 |     0.35  |     -0.076 |
| S01       |     0.044 |      0.3   |     0.417 |      0.813 |
| S02       |     0.653 |      1.785 |    -0.528 |      7.155 |
| S11       |     0.794 |     -1.928 |     0.004 |      2.714 |

## What the toluene arm actually did

A gene set that does not move can mean the stimulus was absent or that the assay could not see it. These columns let a reader tell those apart rather than taking rule A's word for it.

| pair_id   |   genes_tested |   padj<0.05_% |   |lfc|>1 |   ribosomal_median_lfc |   n_ribosomal |
|:----------|---------------:|--------------:|----------:|-----------------------:|--------------:|
| S18       |           4627 |           3.2 |       289 |                  0.159 |            57 |
| S01       |           5165 |          18.7 |       486 |                 -0.178 |            57 |
| S02       |           5659 |          62.8 |      2747 |                  0.454 |            57 |
| S11       |           5388 |          36.9 |      1788 |                  0.7   |            57 |

Largest movers:

- **S18**: PP_5453 PP_RS03490 +4.68 [hypothetical protein]; PP_2624 tssB +4.44 [type VI secretion system contractile s]; PP_2633 bcsR +3.95 [cellulose biosynthesis protein BcsR]; PP_0793 ptsP +3.31 [phosphoenolpyruvate--protein phosphotr]; PP_0794 pfkB +3.25 [1-phosphofructokinase]; PP_0795 PP_RS04220 +3.22 [PTS fructose-like transporter subunit ]
- **S01**: PP_1116 PP_RS05805 +5.50 [recombinase family protein]; PP_2624 tssB +4.86 [type VI secretion system contractile s]; PP_2101 PP_RS10910 +4.40 [response regulator transcription facto]; PP_3704 PP_RS19270 +4.16 [hypothetical protein]; PP_4074 tssB +4.10 [type VI secretion system contractile s]; PP_2611 PP_RS13615 +3.90 [DUF6708 domain-containing protein]
- **S02**: PP_1748 PP_RS08985 +9.87 [osmoprotectant NAGGN system M42 family]; PP_4707 PP_RS24540 +9.69 [BON domain-containing protein]; PP_1750 PP_RS08995 +9.63 [N-acetylglutaminylglutamine amidotrans]; PP_1749 ngg +9.28 [N-acetylglutaminylglutamine synthetase]; PP_3266 PP_RS17035 +9.09 [DUF72 domain-containing protein]; PP_1503 PP_RS07745 +8.91 [DUF4398 domain-containing protein]
- **S11**: PP_1149 ccoM +6.83 [cytochrome c oxidase subunit CcoM]; PP_5452 PP_RS03440 +6.23 [hypothetical protein]; PP_2052 mtlD +6.21 [bifunctional mannitol-1-phosphate dehy]; PP_5592 PP_RS16895 +6.11 [hypothetical protein]; PP_1185 PP_RS06135 +5.98 [outer membrane beta-barrel protein]; PP_3241 PP_RS16900 +5.82 [DUF4142 domain-containing protein]

## Where every condition on disk sits

The level of tssB3 in every group of every stranded study, so the four scored arms can be read against the rest rather than on their own. `ttgABC_level` is beside it because a pump that is already expressed everywhere cannot be said to have failed to respond for want of expression.

| study     | group                              |   n |   tssB3_level |   tssB3_raw_total |   ttgABC_level | over_T13_cut   |
|:----------|:-----------------------------------|----:|--------------:|------------------:|---------------:|:---------------|
| GSE322955 | M9_glucose_Cu                      |   2 |        0.0069 |                 1 |          2.46  | False          |
| GSE333645 | Gluconate                          |   2 |        0.0082 |                 5 |          2.236 | False          |
| ALE       | xylD_A3                            |   2 |        0.0089 |                 4 |          1.514 | False          |
| GSE333645 | R3HB                               |   2 |        0.009  |                 6 |          1.762 | False          |
| GSE322955 | M9_glucose                         |   2 |        0.0091 |                 1 |          2.133 | False          |
| GSE85475  | IP_60min                           |   3 |        0.01   |                 1 |          2.996 | False          |
| GSE85475  | IP_7min                            |   3 |        0.0101 |                 2 |          4.981 | False          |
| GSE287362 | Solid_surface_M9_citrate_24h       |   2 |        0.0104 |                 2 |          0.522 | False          |
| ALE       | xylD_A2                            |   2 |        0.0111 |                 6 |          1.386 | False          |
| GSE287362 | Liquid_M9_citrate_24h_control      |   2 |        0.0123 |                 1 |          0.384 | False          |
| ALE       | xylD_A1                            |   2 |        0.0132 |                 7 |          1.34  | False          |
| GSE322955 | CAMHB_ceftazidime                  |   2 |        0.0138 |                 3 |          3.369 | False          |
| GSE85475  | H2O2_60min                         |   3 |        0.0142 |                 5 |          2.118 | False          |
| ALE       | galETKM_A5                         |   2 |        0.0146 |                 7 |          1.613 | False          |
| ALE       | galETKM_A8                         |   2 |        0.0175 |                 7 |          2.623 | False          |
| GSE118554 | Glucose_sole_carbon_control        |   3 |        0.0183 |                 1 |          2.502 | False          |
| GSE322955 | M9_glucose_woTE                    |   2 |        0.021  |                 5 |          1.522 | False          |
| GSE287362 | Liquid_M9_citrate_12h_control      |   2 |        0.021  |                 2 |          0.227 | False          |
| GSE322955 | M9_glucose_DPD                     |   2 |        0.0215 |                 3 |          2.16  | False          |
| GSE333645 | RBDO                               |   2 |        0.0227 |                17 |          2.918 | False          |
| ALE       | xylD_A4                            |   2 |        0.0276 |                14 |          1.619 | False          |
| GSE85475  | H2O2_7min                          |   3 |        0.0355 |                 5 |          2.947 | False          |
| GSE85475  | WT_control_0min                    |   3 |        0.0375 |                 9 |          6.007 | False          |
| GSE287362 | Solid_surface_M9_citrate_12h       |   2 |        0.0448 |                 5 |          0.5   | False          |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |   2 |        0.0457 |                12 |          2.958 | False          |
| GSE149827 | WT_glucose_M9_external_reference   |   4 |        0.0465 |                28 |          1.946 | False          |
| GSE322955 | CAMHB                              |   2 |        0.0499 |                 7 |          5.359 | False          |
| GSE149827 | Evolved_glucose_M9                 |   2 |        0.0632 |                21 |          7.769 | False          |
| GSE322955 | M9_glucose_H2O2                    |   2 |        0.0693 |                 7 |          1.386 | False          |
| GSE322955 | M9_glucose_Zn                      |   2 |        0.0733 |                 7 |          2.401 | False          |
| GSE118554 | Citrate_sole_carbon                |   3 |        0.076  |                16 |          3.478 | False          |
| GSE214391 | Selenite_1mM_1h                    |   2 |        0.0891 |                68 |          9.237 | False          |
| GSE281821 | WT_KT2440tel                       |   3 |        0.0938 |                25 |          2.237 | False          |
| GSE281821 | ppGpp0_mutant                      |   3 |        0.1148 |                25 |         11.143 | False          |
| GSE322955 | NF_M9_glucose                      |   2 |        0.1246 |                11 |          2.599 | False          |
| GSE322955 | M9_mixed_carbon                    |   2 |        0.1522 |                43 |          2.508 | False          |
| GSE214391 | LB_control                         |   2 |        0.2897 |               163 |          3.46  | False          |
| GSE322955 | M9_glucose_NaCl                    |   2 |        0.4766 |                64 |          2.614 | True           |
| GSE85475  | NaCl_7min                          |   3 |        1.044  |               185 |          3.671 | True           |
| ALE       | GalactoseA6                        |   2 |        1.5641 |               751 |          3.1   | True           |
| GSE85475  | NaCl_60min                         |   3 |        1.9588 |               456 |          2.772 | True           |

## How much of S18's fold change is its baseline?

GSE322955 has two unchallenged glucose groups. T13 matched each arm to the one of the same trace-element status, which is right - but S18's baseline holds 0 and 1 tssB3 sense reads while the nitrogen-source arm's holds 5. Refitting both arms against both baselines, with the pipeline's unchanged parameters:

| contrast                           |   tssB3 log2FC |   lfcSE | padj          |   rank by log2FC |   of genes |
|:-----------------------------------|---------------:|--------:|:--------------|-----------------:|-----------:|
| M9_mixed_carbon vs M9_glucose      |          4.485 |   1.467 | 0.05399       |                2 |       5707 |
| M9_mixed_carbon vs M9_glucose_woTE |          2.661 |   0.734 | 0.00095       |               94 |       5707 |
| NF_M9_glucose vs M9_glucose        |          3.847 |   1.514 | none assigned |               18 |       5707 |
| NF_M9_glucose vs M9_glucose_woTE   |          2.023 |   0.825 | 0.0298        |              276 |       5707 |

Gene sets, thresholds and the verdict table are fixed in `docs/T14_prereg.md`.

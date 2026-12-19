# T10: matched controls for the two 'both units up' supports

T9 left that pattern resting on ALE1 (cross-study) and HNS1 (unstranded). Both of João's contrasts are also mis-designed in a way the same BioProjects can fix. Script: `pipeline/controls.py`; samples and contrasts: `config/controls_samples.tsv`, `config/controls_contrasts.tsv`. DESeq2 settings as in T1/T2/T9 (PyDESeq2 0.5.2, design ~group, no shrinkage).

## Contrasts

| pair_id   | study       | contrast                       | question                                       |
|:----------|:------------|:-------------------------------|:-----------------------------------------------|
| H1        | HNS_protein | turA_pCAR1 vs WT_pCAR1         | turA deletion, pCAR1 present in both arms      |
| H2        | HNS_protein | turA_noplasmid vs WT_noplasmid | turA deletion, no plasmid in either arm        |
| H3        | HNS_protein | WT_pCAR1 vs WT_noplasmid       | pCAR1 carriage alone, turA intact in both arms |
| H4        | HNS_protein | turA_pCAR1 vs WT_noplasmid     | Joao's HNS1: both variables change at once     |
| L1        | ALE         | galETKM_A6 vs galETKM_A5+A8    | is K3 specific to the A6 lineage?              |
| L2        | ALE         | galETKM vs xylD                | galactose vs xylose evolution background       |
| L3        | ALE         | galETKM_A6 vs xylD             | A6 against the other engineered background     |

## Strandedness and QC, with the new samples included

| study       | call   |   samples | frac_s2 range   | aligned_%   |
|:------------|:-------|----------:|:----------------|:------------|
| ALE         | -s 2   |         2 | 0.951-0.952     | 98.93-99.43 |
| HNS_protein | -s 0   |         8 | 0.498-0.502     | 91.96-97.50 |

## Verdict per contrast (K3)

A unit counts as 'up' when more than half of the genes DESeq2 could test are significantly up (padj < 0.05). For the unstranded study the counts are over all reads, so 'up' there does not distinguish sense from antisense.

| pair_id   | contrast                       | reads            | unitA_up/tested   | unitB_up/tested   | K3 verdict                               |
|:----------|:-------------------------------|:-----------------|:------------------|:------------------|:-----------------------------------------|
| H1        | turA_pCAR1 vs WT_pCAR1         | all (unstranded) | 2/3               | 9/15              | both units up                            |
| H2        | turA_noplasmid vs WT_noplasmid | all (unstranded) | 1/3               | 0/15              | no unit-level rise (1 single gene(s) up) |
| H3        | WT_pCAR1 vs WT_noplasmid       | all (unstranded) | 3/3               | 2/15              | unit A up, unit B not                    |
| H4        | turA_pCAR1 vs WT_noplasmid     | all (unstranded) | 3/3               | 12/15             | both units up                            |

## K3 per gene — the six genes João names, plus PP_2628

| pair_id   | gene    |   log2fc_s0 |   padj_s0 |   log2fc_sense |   padj_sense |   sense_reads |   antisense_% |
|:----------|:--------|------------:|----------:|---------------:|-------------:|--------------:|--------------:|
| H1        | vasI3   |        1.41 |      0    |            nan |          nan |           nan |           nan |
| H1        | tssA3   |        0.58 |      0.01 |            nan |          nan |           nan |           nan |
| H1        | tssM3   |        0.24 |      0.13 |            nan |          nan |           nan |           nan |
| H1        | tke5    |        1.14 |      0    |            nan |          nan |           nan |           nan |
| H1        | hcp3    |        0.14 |      0.76 |            nan |          nan |           nan |           nan |
| H1        | tssB3   |        1.07 |      0    |            nan |          nan |           nan |           nan |
| H1        | PP_2628 |       -0.17 |      0.31 |            nan |          nan |           nan |           nan |
| H2        | vasI3   |        1.5  |      0.03 |            nan |          nan |           nan |           nan |
| H2        | tssA3   |        0.88 |      0.22 |            nan |          nan |           nan |           nan |
| H2        | tssM3   |        0.11 |      0.94 |            nan |          nan |           nan |           nan |
| H2        | tke5    |       -0.1  |      0.96 |            nan |          nan |           nan |           nan |
| H2        | hcp3    |        0.44 |      0.69 |            nan |          nan |           nan |           nan |
| H2        | tssB3   |        0.66 |      0.65 |            nan |          nan |           nan |           nan |
| H2        | PP_2628 |        0.29 |      0.75 |            nan |          nan |           nan |           nan |
| H3        | vasI3   |        1.53 |      0.01 |            nan |          nan |           nan |           nan |
| H3        | tssA3   |        2.85 |      0    |            nan |          nan |           nan |           nan |
| H3        | tssM3   |        0.47 |      0.04 |            nan |          nan |           nan |           nan |
| H3        | tke5    |        0.7  |      0.11 |            nan |          nan |           nan |           nan |
| H3        | hcp3    |       -0.44 |      0.44 |            nan |          nan |           nan |           nan |
| H3        | tssB3   |        0.69 |      0.36 |            nan |          nan |           nan |           nan |
| H3        | PP_2628 |       -0.44 |      0.05 |            nan |          nan |           nan |           nan |
| H4        | vasI3   |        2.96 |      0    |            nan |          nan |           nan |           nan |
| H4        | tssA3   |        3.45 |      0    |            nan |          nan |           nan |           nan |
| H4        | tssM3   |        0.74 |      0    |            nan |          nan |           nan |           nan |
| H4        | tke5    |        1.86 |      0    |            nan |          nan |           nan |           nan |
| H4        | hcp3    |       -0.27 |      0.45 |            nan |          nan |           nan |           nan |
| H4        | tssB3   |        1.79 |      0    |            nan |          nan |           nan |           nan |
| H4        | PP_2628 |       -0.58 |      0    |            nan |          nan |           nan |           nan |

## Per unit

| pair_id   | cluster   | unit   |   median_log2fc_s0 |   n_up_s0 |   median_log2fc_sense |   n_tested_sense |   n_up_sense |   antisense_% |
|:----------|:----------|:-------|-------------------:|----------:|----------------------:|-----------------:|-------------:|--------------:|
| H1        | K3        | A      |               0.58 |         2 |                   nan |                0 |            0 |           nan |
| H1        | K3        | B      |               0.79 |         9 |                   nan |                0 |            0 |           nan |
| H1        | K2        | A      |               0.83 |         2 |                   nan |                0 |            0 |           nan |
| H1        | K2        | B      |               0.58 |         5 |                   nan |                0 |            0 |           nan |
| H2        | K3        | A      |               0.88 |         1 |                   nan |                0 |            0 |           nan |
| H2        | K3        | B      |              -0.05 |         0 |                   nan |                0 |            0 |           nan |
| H2        | K2        | A      |               0.88 |         1 |                   nan |                0 |            0 |           nan |
| H2        | K2        | B      |              -0.27 |         0 |                   nan |                0 |            0 |           nan |
| H3        | K3        | A      |               1.53 |         3 |                   nan |                0 |            0 |           nan |
| H3        | K3        | B      |               0.69 |         2 |                   nan |                0 |            0 |           nan |
| H3        | K2        | A      |               0.06 |         1 |                   nan |                0 |            0 |           nan |
| H3        | K2        | B      |               0.57 |         2 |                   nan |                0 |            0 |           nan |
| H4        | K3        | A      |               2.96 |         3 |                   nan |                0 |            0 |           nan |
| H4        | K3        | B      |               1.51 |        12 |                   nan |                0 |            0 |           nan |
| H4        | K2        | A      |               1.44 |         2 |                   nan |                0 |            0 |           nan |
| H4        | K2        | B      |               1.21 |        10 |                   nan |                0 |            0 |           nan |

## Notes

- H1: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape.md`.
- H2: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape.md`.
- H3: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape.md`.
- H4: HNS_protein is unstranded (-s 0); the -s 0 column is all reads on both strands. See the coverage-shape test in `shape.md`.
- L1: not counted yet (SRX8894563, SRX8894564, SRX8894567, SRX8894568); skipped.
- L2: not counted yet (SRX8894563, SRX8894564, SRX8894567, SRX8894568, SRX8894553, SRX8894554, SRX8894555, SRX8894556, SRX8894557, SRX8894558, SRX8894559, SRX8894560); skipped.
- L3: not counted yet (SRX8894553, SRX8894554, SRX8894555, SRX8894556, SRX8894557, SRX8894558, SRX8894559, SRX8894560); skipped.

Tables: `per_gene.tsv` (all 18 K3 genes, all 15 K2 genes, PP_2628), `per_unit.tsv`, `qc.tsv`; DESeq2 per contrast: `de/`. Interpretation: `NOTES.md`.

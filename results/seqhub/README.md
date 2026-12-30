# SeqHub tracks — the three regions proposed to Joao

Three regions, four windows: hcp2 and hcp3 were one bullet in the mail and are two
windows here, because they sit 1.6 Mb apart.

Built by `pipeline/seqhub_tracks.py`. Every number here is computed in the run that
writes this file.

Each of these regions is a claim about **which strand a signal is on**, so a combined-
coverage view cannot show any of them. Load the `.plus.` and `.minus.` tracks of a
group together, or the figures below.

## What is in each file

- `tracks/<study>/<group>.plus.bedgraph`, `…minus.bedgraph` — plain bedGraph, four
  regions per file, loadable in any genome browser. Column 4 is normalised fragment
  depth. bedGraph is 0-based half-open, so a base at 1-based position *p* is written
  as `p-1  p`.
- `perbase/<region>.tsv` — the same values as a table: one row per base, one column
  per `study|group|strand`, for reading without a browser.
- `figures/<region>.png` — the overview: one panel per study, plus strand plotted
  above the axis and minus strand below it. Each panel is ONE line, the median over
  that study's groups, with a grey band from the lowest group to the highest. It
  answers *is the feature in every study*; it deliberately does not resolve which
  group, because a panel of eleven cycled hues resolves nothing.
- `figures/<region>__focus.png` — one study, one colour per group, for the study whose
  condition is the claim. Group identity is also in every bedGraph and in the per-base
  table, so nothing the overview folds away is lost.
- `strand_check.tsv` — see below.

## How a fragment got its strand

From `pipeline/cache_locus.py`, unchanged: for a paired library the mate lying on the
transcript's strand (read 2 for RF / `-s 2`, read 1 for FR / `-s 1`); for a single-end
library the read's own strand for FR and its opposite for RF. The study's own called
strandedness (`results/<study>/strandedness_call.txt`) and layout
(`results/<study>/counts/layout.txt`) decide which rule applies.

`strand_check.tsv` tests that chain on real data rather than restating it: for each
study it takes the busiest gene lying wholly inside a cached window and reports what
fraction of its depth falls on its own annotated strand. A correct assignment puts
most of it there.

| study     | sample      | busiest gene in a cached window   | annotated strand   |   depth on its own strand |   depth on the other |   sense fraction |
|:----------|:------------|:----------------------------------|:-------------------|--------------------------:|---------------------:|-----------------:|
| GSE281821 | SRR31337012 | PP_3089                           | -                  |                   1246866 |                 7091 |           0.9943 |
| GSE333645 | SRR38883645 | PP_3089                           | -                  |                   8384671 |                68581 |           0.9919 |
| GSE149827 | SRX8245718  | PP_5576                           | +                  |                   3149738 |                43744 |           0.9863 |
| GSE214391 | SRX17737871 | PP_2628                           | -                  |                   1067154 |               174025 |           0.8598 |
| GSE118554 | SRX4552613  | PP_5576                           | +                  |                    293976 |                  800 |           0.9973 |
| GSE287362 | SRX27388800 | PP_3099                           | -                  |                     66038 |                 1736 |           0.9744 |
| ALE       | SRX8894553  | PP_5576                           | +                  |                   3674683 |                 1482 |           0.9996 |
| GSE322955 | SRX32368478 | PP_3108                           | +                  |                   1071439 |                 3823 |           0.9964 |
| GSE85475  | SRX2012748  | PP_3089                           | -                  |                    142505 |                  583 |           0.9959 |

## Normalisation

Each sample's per-base depth is divided by its median-of-ratios size factor, computed
from that study's committed count table at its own called strandedness
(`results/<study>/counts/fc_s<call>.txt`) — the same normalisation this project's
DESeq2 runs use. Group values are the mean over the group's samples. Depths are
therefore comparable **within** a study and only roughly between studies.

## The four regions, and what to look for

### R1 — NC_002947.4:3,006,400–3,009,000
tssM3 (PP_2627) ends at 3,007,040 on the plus strand; PP_2628 runs 3,007,118–3,008,971
on the minus strand; the gap between them is 77 bp (checked against
`data/reference/annotation.gff` in this run).

*Look for:* minus-strand depth continuing across the gap into tssM3 without dropping at
the PP_2628 boundary. *Refuted if:* it stops sharply there — then the antisense over
tssM3's 3' end comes from something other than read-through.

### R2 — NC_002947.4:3,005,100–3,005,600
Two separate things inside tssM3. On the minus strand, a discrete antisense RNA of
about 185–225 nt. On the plus strand, a read stack starting at 3,005,146 reported only
in GSE287362. The window runs to 3,005,600 because whether the raised plus-strand
coverage continues past 3,005,500 is what separates a real transcript from a stack of
duplicates.

*Look for:* sharp, reproducible ends on the minus strand; and for the plus strand,
whether GSE287362's panel differs from the other eight studies' at 3,005,146.

### R3a / R3b — hcp3 (PP_2615, 2,991,554–2,992,069, minus) and hcp2 (PP_4082,
4,610,523–4,611,038, plus)
Both are exactly 516 bp and 99.4 % identical at protein level, so reads multi-map
between them.

*Look for:* how much of each gene's depth sits on the strand **opposite** to the gene.
If the antisense trace is the taller one, a combined-coverage view of that gene is
measuring antisense transcription.

## Limits

- **These tracks are MAPQ >= 10 only.** The cache was written with that filter, so the
  unfiltered view — the other half of the hcp2/hcp3 point — is not in them. At gene
  level both views are committed: `results/<study>/counts/fc_s<call>.txt` against
  `…_Q10.txt`. Recovering an unfiltered *track* would need the BAMs back.
- Paired libraries contribute proper pairs only; both mates must reach MAPQ >= 10.
- Depth is **fragment** depth, not read depth: a pair counts once across its whole span,
  including the unsequenced middle.
- Unstranded studies are absent by construction. HNS_protein and NAPs are `-s 0`; a
  strand-split track cannot be made from them, and the T10/T11 reports price those
  studies against the antisense ceiling instead.
- A coverage shape is not a transcription start. A boundary here is equally consistent
  with processing; 5' mapping (RACE, dRNA-seq, Cappable-seq) is what would settle it.

## Groups in these tracks

| study     | group                              |   n | layout   | strandedness   |
|:----------|:-----------------------------------|----:|:---------|:---------------|
| GSE281821 | WT_KT2440tel                       |   3 | paired   | -s 2           |
| GSE281821 | ppGpp0_mutant                      |   3 | paired   | -s 2           |
| GSE333645 | Gluconate                          |   2 | paired   | -s 2           |
| GSE333645 | R3HB                               |   2 | paired   | -s 2           |
| GSE333645 | RBDO                               |   2 | paired   | -s 2           |
| GSE149827 | Evolved_glucose_M9                 |   2 | paired   | -s 2           |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |   2 | paired   | -s 2           |
| GSE149827 | WT_glucose_M9_external_reference   |   4 | paired   | -s 2           |
| GSE214391 | LB_control                         |   2 | single   | -s 2           |
| GSE214391 | Selenite_1mM_1h                    |   2 | single   | -s 2           |
| GSE118554 | Citrate_sole_carbon                |   3 | single   | -s 2           |
| GSE118554 | Glucose_sole_carbon_control        |   3 | single   | -s 2           |
| GSE287362 | Liquid_M9_citrate_12h_control      |   2 | single   | -s 1           |
| GSE287362 | Liquid_M9_citrate_24h_control      |   2 | single   | -s 1           |
| GSE287362 | Solid_surface_M9_citrate_12h       |   2 | single   | -s 1           |
| GSE287362 | Solid_surface_M9_citrate_24h       |   2 | single   | -s 1           |
| ALE       | galETKM_A5                         |   2 | paired   | -s 2           |
| ALE       | galETKM_A6                         |   2 | paired   | -s 2           |
| ALE       | galETKM_A8                         |   2 | paired   | -s 2           |
| ALE       | xylD_A1                            |   2 | paired   | -s 2           |
| ALE       | xylD_A2                            |   2 | paired   | -s 2           |
| ALE       | xylD_A3                            |   2 | paired   | -s 2           |
| ALE       | xylD_A4                            |   2 | paired   | -s 2           |
| GSE322955 | CAMHB                              |   2 | paired   | -s 2           |
| GSE322955 | CAMHB_ceftazidime                  |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose                         |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose_Cu                      |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose_DPD                     |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose_H2O2                    |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose_NaCl                    |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose_Zn                      |   2 | paired   | -s 2           |
| GSE322955 | M9_glucose_woTE                    |   2 | paired   | -s 2           |
| GSE322955 | M9_mixed_carbon                    |   2 | paired   | -s 2           |
| GSE322955 | NF_M9_glucose                      |   2 | paired   | -s 2           |
| GSE85475  | H2O2_60min                         |   3 | single   | -s 2           |
| GSE85475  | H2O2_7min                          |   3 | single   | -s 2           |
| GSE85475  | IP_60min                           |   3 | single   | -s 2           |
| GSE85475  | IP_7min                            |   3 | single   | -s 2           |
| GSE85475  | NaCl_60min                         |   3 | single   | -s 2           |
| GSE85475  | NaCl_7min                          |   3 | single   | -s 2           |
| GSE85475  | WT_control_0min                    |   3 | single   | -s 2           |

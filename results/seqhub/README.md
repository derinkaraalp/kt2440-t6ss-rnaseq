# SeqHub tracks — the three regions proposed to Joao

Three regions, four windows: hcp2 and hcp3 were one bullet in the mail and are two
windows here, because they sit 1.6 Mb apart.

Built by `pipeline/seqhub_tracks.py`. Every number in the tables below, and every gene
coordinate in the prose, is computed in the run that writes this file — the coordinates
from `data/reference/annotation.gff`, the rest from `data/cache/`. Four figures quoted
from elsewhere are marked where they appear.

Each of these windows is a claim about **which strand a signal is on**, so a combined-
coverage view cannot show any of them. Load the `.plus.` and `.minus.` tracks of a
group together, or read the figures.

## What is in each file

- `tracks/<study>/<group>.plus.bedgraph`, `…minus.bedgraph` — plain bedGraph, four
  windows per file, sorted by coordinate. Column 4 is normalised fragment depth.
  bedGraph is 0-based half-open, so a base at 1-based position *p* is written `p-1 p`.
  **Minus-strand depth is written positive**, in its own file; the figures are what
  plots it below the axis. There is no `track` line: a UCSC custom track needs
  `track type=bedGraph name=…` prepended, and bigWig conversion needs
  `bedGraphToBigWig` against a chrom.sizes file.
- `perbase/<window>.tsv` — one row per base, one column per `study|group|strand`,
  rounded to 3 decimals, the same rounding the bedGraph uses.
- `figures/<window>.png` — the overview: one panel per study, plus strand plotted
  above the axis and minus strand below it. Each panel is ONE line, the median over
  that study's groups, with a grey band from the lowest group to the highest.
- `figures/<window>__focus.png` — one study, one colour per group, for the study whose
  condition is the claim.
- `groups.tsv` — every group, its samples, and **how many MAPQ >= 10 fragments sit
  under each window**. Read it before believing a flat panel: a flat trace can be an
  empty library rather than an absent transcript.
- `strand_audit.tsv`, `hcp_mappability.tsv`, `r1_boundary.tsv`, `r3_antisense.tsv` —
  the checks below.

## How a fragment got its strand, and whether that is right

From `pipeline/cache_locus.py`, unchanged: for a paired library the mate lying on the
transcript's strand (read 2 for RF / `-s 2`, read 1 for FR / `-s 1`); for a single-end
library the read's own strand for FR and its opposite for RF. The study's own called
strandedness and layout decide which rule applies.

**Only three of those four rules are exercised here.** No study in this set is paired
FR (0 groups), so that limb of `strand_of` has no data behind it in this
repository. The single-end FR limb rests on GSE287362, and the single-end RF limb on 3 studies.

`strand_audit.tsv` tests the chain on real data: for every sample of every study, every
gene lying wholly inside a cached window, split by the gene's annotated strand. An
inverted assignment reads below 0.5; a swapped one would read ~0.01.

| study     |   samples | genes in a cached window   |   worst sense fraction, + strand genes |   worst sense fraction, - strand genes | worst sample   | inverted anywhere   |
|:----------|----------:|:---------------------------|---------------------------------------:|---------------------------------------:|:---------------|:--------------------|
| GSE281821 |         6 | 47 on +, 47 on -           |                                 0.8594 |                                 0.9448 | SRR31337017    | no                  |
| GSE333645 |         6 | 47 on +, 47 on -           |                                 0.7874 |                                 0.9322 | SRR38883647    | no                  |
| GSE149827 |         8 | 47 on +, 47 on -           |                                 0.9455 |                                 0.859  | SRX8245720     | no                  |
| GSE214391 |         4 | 47 on +, 47 on -           |                                 0.7273 |                                 0.8136 | SRX17737871    | no                  |
| GSE118554 |         6 | 47 on +, 47 on -           |                                 0.8416 |                                 0.8589 | SRX4552620     | no                  |
| GSE287362 |         8 | 47 on +, 47 on -           |                                 0.8326 |                                 0.7348 | SRX27388804    | no                  |
| ALE       |        14 | 47 on +, 47 on -           |                                 0.9268 |                                 0.6687 | SRX8894558     | no                  |
| GSE322955 |        22 | 47 on +, 47 on -           |                                 0.9065 |                                 0.8249 | SRX32368489    | no                  |
| GSE85475  |        21 | 47 on +, 47 on -           |                                 0.7897 |                                 0.7763 | SRX2012768     | no                  |

**What this does not say.** It is a figure for ordinary genes, most of them well
expressed. It is not a quality figure for the four windows plotted here — in the very
samples above, hcp3 and hcp2 run at a *sense* fraction near zero. That is the finding,
not a fault, but the two numbers must not be read as one.

## Normalisation, and what may not be compared

Each sample's per-base depth is divided by its median-of-ratios size factor from that
study's committed count table at its own called strandedness
(`results/<study>/counts/fc_s<call>.txt`) — the normalisation this project's DESeq2 runs
use. Group values are the mean over the group's samples.

**Depths are comparable within a study and not between studies.** The size factor is a
within-study statistic with geometric mean 1 by construction, so it applies no
cross-study correction at all, and a second uncorrected term rides on top: depth is
FRAGMENT depth, so a study with long fragments reads deeper everywhere than one with
short fragments at the same molar level. The figures give every panel its own y axis
for that reason.

Two things about the overview's band. With two groups the median line is their midpoint
and matches no real group, and the band's edges are simply the two groups. And band
width grows with the number of groups, so **band widths are not comparable between
panels** either.

## The four windows

### R1 — NC_002947.4:3,006,400–3,009,000
tssM3 (PP_2627) ends at 3,007,040 on the + strand;
PP_2628 runs 3,007,118–3,008,971 on the -
strand; the gap between them is 77 bp.

*Look for:* minus-strand depth continuing across the gap into tssM3 rather than stopping
at 3,007,118. *Refuted if:* the 77 bp gap is empty, or the trace steps
down at the boundary and stays down.

**The studies do not agree, and the disagreement follows the protocol.** Largest
single-base relative drop within 50 bp of the boundary, on the minus strand:

| study     |   largest single-base drop near the boundary |   median over groups of mean normalised depth in the 77 bp gap |
|:----------|---------------------------------------------:|------------------------------:|
| GSE287362 |                                        0.429 |                         3.325 |
| GSE85475  |                                        0.273 |                        26.44  |
| GSE214391 |                                        0.25  |                       259.995 |
| GSE118554 |                                        0.212 |                        11.69  |
| GSE322955 |                                        0.204 |                        14.84  |
| GSE333645 |                                        0.055 |                       141.88  |
| ALE       |                                        0.044 |                        90.03  |
| GSE281821 |                                        0.039 |                       132.06  |
| GSE149827 |                                        0.021 |                       194.33  |

The split is exactly by layout: the 4 sharpest are the 4 single-end studies (GSE287362, GSE85475, GSE214391, GSE118554) and the 5 smoothest are the 5 paired ones. A single-end
library's footprint is one read; fragment depth cannot resolve a 77 bp feature at
all in a paired library with a long unsequenced middle, so a smooth crossing there is
partly the measurement rather than the biology. Read the single-end panels for the
shape and the paired ones for the level — and read the second column first: the sharpest drop of all, GSE287362, carries only 3.3 normalised depth across the gap (a depth, not a fragment count — its R1 fragment counts are 168–314 in `groups.tsv`), so its
number rests on almost nothing.

### R2 — NC_002947.4:3,005,060–3,005,620
Two separate things inside tssM3. On the minus strand, a discrete antisense RNA
(185–225 nt *quoted from* `results/t7_signals/`). On the plus strand, a read stack
starting at 3,005,146 reported only in GSE287362. The window is wider than the one in
the mail so that the flanking windows T7 measured against are on screen.

*Look for:* a sharp, reproducible minus-strand edge at the two marked clusters, in
studies that can show it. *Refuted if:* the edge sits at a different base in each study,
or the plus-strand block appears in studies other than GSE287362.

**A protocol caveat this window cannot escape:** a single-end RF library shows fragment
3' ends only and a single-end FR library 5' ends only, so "sharp ends" is not equally
checkable in every panel. And nothing in this pipeline marks duplicates — GSE287362 is
single-end with no UMIs, so for a block one read wide a duplicate origin cannot be
excluded from coverage alone.

### R3a / R3b — hcp3 (PP_2615, 2,991,554–2,992,069,
-) and hcp2 (PP_4082, 4,610,523–4,611,038,
+)
Both are 516 bp. Aligned against each other they are
511/516 identical at nucleotide level, with a run of
**259 nt that is identical base for base**
(hcp2 4,610,523–4,610,781, hcp3 2,991,811–2,992,069).

*Look for:* how much of each gene's depth sits on the strand opposite to the gene.
*Refuted if:* the sense trace is the taller one — then a combined view of that gene is
measuring the gene, not its antisense.

**It is not refuted everywhere, and the answer is study-specific.** Antisense fraction
over each gene, lowest and highest group per study:

| gene   | study     |   antisense fraction, lowest group |   antisense fraction, highest group |
|:-------|:----------|-----------------------------------:|------------------------------------:|
| hcp2   | ALE       |                              0.074 |                               0.922 |
| hcp2   | GSE118554 |                              0.695 |                               0.883 |
| hcp2   | GSE149827 |                              0.511 |                               0.593 |
| hcp2   | GSE214391 |                              0.261 |                               0.334 |
| hcp2   | GSE281821 |                              0.12  |                               0.497 |
| hcp2   | GSE287362 |                              0.719 |                               0.956 |
| hcp2   | GSE322955 |                              0.171 |                               0.732 |
| hcp2   | GSE333645 |                              0.958 |                               0.996 |
| hcp2   | GSE85475  |                              0.282 |                               0.789 |
| hcp3   | ALE       |                              0.13  |                               0.962 |
| hcp3   | GSE118554 |                              0.756 |                               0.949 |
| hcp3   | GSE149827 |                              0.537 |                               0.76  |
| hcp3   | GSE214391 |                              0.297 |                               0.35  |
| hcp3   | GSE281821 |                              0.292 |                               0.605 |
| hcp3   | GSE287362 |                              0.487 |                               0.944 |
| hcp3   | GSE322955 |                              0.249 |                               0.786 |
| hcp3   | GSE333645 |                              0.966 |                               1     |
| hcp3   | GSE85475  |                              0.048 |                               0.814 |

GSE333645 — the study both focus figures use — is the most extreme of the nine
(0.966–1.000 over hcp3). At the other end GSE214391 is sense-dominant over hcp3 in every one of its groups, and the range across the nine studies is 0.350 to 1.000. The warning in CLAUDE.md is
about the studies where it applies. **Do not read the focus figure as the general case.**

**A flat run in the middle of both hcp panels is the filter, not the transcript.**
MAPQ >= 10 cannot place a read inside the 259 nt the two
genes share, so depth there collapses. The longest run of exactly-zero depth inside that
stretch, worst group per study:

| gene   | study     |   longest zero run (nt), worst group |   share of the shared stretch |
|:-------|:----------|-------------------------------------:|------------------------------:|
| hcp2   | ALE       |                                    0 |                         0     |
| hcp2   | GSE118554 |                                  199 |                         0.768 |
| hcp2   | GSE149827 |                                    0 |                         0     |
| hcp2   | GSE214391 |                                  216 |                         0.834 |
| hcp2   | GSE281821 |                                   44 |                         0.17  |
| hcp2   | GSE287362 |                                  210 |                         0.811 |
| hcp2   | GSE322955 |                                   18 |                         0.069 |
| hcp2   | GSE333645 |                                    0 |                         0     |
| hcp2   | GSE85475  |                                  189 |                         0.73  |
| hcp3   | ALE       |                                    0 |                         0     |
| hcp3   | GSE118554 |                                  186 |                         0.718 |
| hcp3   | GSE149827 |                                    0 |                         0     |
| hcp3   | GSE214391 |                                  217 |                         0.838 |
| hcp3   | GSE281821 |                                    0 |                         0     |
| hcp3   | GSE287362 |                                  227 |                         0.876 |
| hcp3   | GSE322955 |                                   66 |                         0.255 |
| hcp3   | GSE333645 |                                    0 |                         0     |
| hcp3   | GSE85475  |                                  201 |                         0.776 |

## Limits

- **These tracks are MAPQ >= 10 only**, which is the whole of the point above and also
  the other half of the hcp argument: the unfiltered view is not in them. At gene level
  both views are committed (`fc_s<call>.txt` against `…_Q10.txt`). An unfiltered *track*
  can still be built on this VM for the studies whose BAMs survive — GSE322955, GSE85475
  and part of ALE — but not for the six the hcp and read-through claims come from,
  GSE333645 among them.
- **No deduplication anywhere in this pipeline**, and no UMIs in any of these libraries.
- Paired libraries contribute proper pairs only; both mates must reach MAPQ >= 10.
- Depth is fragment depth: a pair counts across its unsequenced middle.
- Libraries differ enormously in usable depth, and rRNA share differs by orders of
  magnitude between studies. `groups.tsv` carries the fragment count under each window
  for exactly this reason.
- Unstranded studies are absent by construction (HNS_protein and NAPs are `-s 0`); a
  strand-split track cannot be made from them.
- A coverage shape is not a transcription start. A boundary here is equally consistent
  with processing; 5' mapping (RACE, dRNA-seq, Cappable-seq) is what would settle it.

## Groups in these tracks

| study     | group                              |   n | layout   | strandedness   |   R1_tssM3_3prime_PP_2628 fragments |   R2_tssM3_internal fragments |   R3a_hcp3 fragments |   R3b_hcp2 fragments |
|:----------|:-----------------------------------|----:|:---------|:---------------|------------------------------------:|------------------------------:|---------------------:|---------------------:|
| GSE281821 | WT_KT2440tel                       |   3 | paired   | -s 2           |                                1699 |                            94 |                  107 |                   75 |
| GSE281821 | ppGpp0_mutant                      |   3 | paired   | -s 2           |                               10424 |                            96 |                   35 |                   30 |
| GSE333645 | Gluconate                          |   2 | paired   | -s 2           |                                1438 |                           388 |                  110 |                  111 |
| GSE333645 | R3HB                               |   2 | paired   | -s 2           |                                1820 |                           368 |                  174 |                  132 |
| GSE333645 | RBDO                               |   2 | paired   | -s 2           |                                5112 |                           341 |                  278 |                  213 |
| GSE149827 | Evolved_glucose_M9                 |   2 | paired   | -s 2           |                               14493 |                           120 |                  185 |                  175 |
| GSE149827 | WT_glucose_M9_TEA_hydrogen_sulfate |   2 | paired   | -s 2           |                                2838 |                           124 |                  193 |                  135 |
| GSE149827 | WT_glucose_M9_external_reference   |   4 | paired   | -s 2           |                                1805 |                           234 |                  520 |                  351 |
| GSE214391 | LB_control                         |   2 | single   | -s 2           |                               10014 |                           209 |                  171 |                  215 |
| GSE214391 | Selenite_1mM_1h                    |   2 | single   | -s 2           |                               61449 |                           342 |                  157 |                  190 |
| GSE118554 | Citrate_sole_carbon                |   3 | single   | -s 2           |                                6400 |                           130 |                  136 |                  104 |
| GSE118554 | Glucose_sole_carbon_control        |   3 | single   | -s 2           |                                1099 |                            58 |                   39 |                   43 |
| GSE287362 | Liquid_M9_citrate_12h_control      |   2 | single   | -s 1           |                                 245 |                            48 |                   20 |                   22 |
| GSE287362 | Liquid_M9_citrate_24h_control      |   2 | single   | -s 1           |                                 168 |                            90 |                   11 |                   11 |
| GSE287362 | Solid_surface_M9_citrate_12h       |   2 | single   | -s 1           |                                 252 |                           931 |                   17 |                   31 |
| GSE287362 | Solid_surface_M9_citrate_24h       |   2 | single   | -s 1           |                                 314 |                          1763 |                   28 |                   19 |
| ALE       | galETKM_A5                         |   2 | paired   | -s 2           |                                2389 |                           272 |                  394 |                  308 |
| ALE       | galETKM_A6                         |   2 | paired   | -s 2           |                                4060 |                          2596 |                 1042 |                 1054 |
| ALE       | galETKM_A8                         |   2 | paired   | -s 2           |                                1686 |                           226 |                  238 |                  217 |
| ALE       | xylD_A1                            |   2 | paired   | -s 2           |                                1636 |                           284 |                  343 |                  189 |
| ALE       | xylD_A2                            |   2 | paired   | -s 2           |                                2136 |                           311 |                  489 |                  297 |
| ALE       | xylD_A3                            |   2 | paired   | -s 2           |                                1949 |                           230 |                  405 |                  262 |
| ALE       | xylD_A4                            |   2 | paired   | -s 2           |                                2264 |                           276 |                  390 |                  221 |
| GSE322955 | CAMHB                              |   2 | paired   | -s 2           |                                 620 |                            53 |                  117 |                   99 |
| GSE322955 | CAMHB_ceftazidime                  |   2 | paired   | -s 2           |                                1201 |                            84 |                   71 |                   85 |
| GSE322955 | M9_glucose                         |   2 | paired   | -s 2           |                                 508 |                            57 |                   78 |                   95 |
| GSE322955 | M9_glucose_Cu                      |   2 | paired   | -s 2           |                                 285 |                            39 |                   67 |                   90 |
| GSE322955 | M9_glucose_DPD                     |   2 | paired   | -s 2           |                                 728 |                            79 |                  131 |                  115 |
| GSE322955 | M9_glucose_H2O2                    |   2 | paired   | -s 2           |                                 364 |                            57 |                   83 |                   77 |
| GSE322955 | M9_glucose_NaCl                    |   2 | paired   | -s 2           |                                 597 |                           123 |                  102 |                  117 |
| GSE322955 | M9_glucose_Zn                      |   2 | paired   | -s 2           |                                 286 |                            33 |                   57 |                   68 |
| GSE322955 | M9_glucose_woTE                    |   2 | paired   | -s 2           |                                 902 |                           105 |                  200 |                  182 |
| GSE322955 | M9_mixed_carbon                    |   2 | paired   | -s 2           |                                 867 |                           106 |                  178 |                  195 |
| GSE322955 | NF_M9_glucose                      |   2 | paired   | -s 2           |                                 383 |                            39 |                   64 |                   77 |
| GSE85475  | H2O2_60min                         |   3 | single   | -s 2           |                                2219 |                           192 |                   90 |                   88 |
| GSE85475  | H2O2_7min                          |   3 | single   | -s 2           |                                2103 |                            91 |                   53 |                   62 |
| GSE85475  | IP_60min                           |   3 | single   | -s 2           |                                 664 |                            26 |                   25 |                   25 |
| GSE85475  | IP_7min                            |   3 | single   | -s 2           |                                3341 |                            95 |                   40 |                   50 |
| GSE85475  | NaCl_60min                         |   3 | single   | -s 2           |                                4469 |                           375 |                  169 |                   50 |
| GSE85475  | NaCl_7min                          |   3 | single   | -s 2           |                                2726 |                           114 |                   54 |                   60 |
| GSE85475  | WT_control_0min                    |   3 | single   | -s 2           |                                7444 |                           112 |                   75 |                   77 |

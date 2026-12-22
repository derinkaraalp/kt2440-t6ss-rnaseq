# T13 — what counts as "induced", decided before the data exists

Written 2026-12-22, while the 12 imipenem/H2O2 runs of GSE85475 and the 18 runs of the
GSE322955 stress panel were still downloading. Nothing below was chosen after seeing a single
read of them. Every threshold is derived from data already processed and committed, and the
table of null values it rests on is reproduced at the end so the choice can be checked.

The point of writing this first: the loci under test sit near zero in unchallenged cells, the
arms have n = 2 or 3, and we are about to look at fourteen new conditions. With fourteen
chances and a near-zero baseline, something will look induced. Fixing the rule in advance is
the only way the answer means anything.

## The question

T10 ended with "K3 unit B is a salt-inducible promoter in wild-type KT2440; what distinguishes
the evolved lineage A6 is unit A." T13 asks whether that is specific to **osmotic** stress or
is a general stress response — and, a third possibility that has to be named in advance,
whether it tracks **medium richness / osmolarity** rather than stress at all.

## The primary readout is one gene, not the unit

**tssB3 (PP_2624) sense level, as a multiple of the sample's own median detected gene.**

Not the 15-gene unit median, which is what the project has used so far. The unit median
demonstrably fails on two of the three inductions we already have: at NaCl 7 min the unit's
excess over its flanks is +0.35 (91.9th genome percentile, i.e. nothing), and in GSE322955 it
is +0.05 (55th percentile), while tssB3 itself is +4.87 and +6.29 at the 100.0th and 99.9th
percentiles. The induction is promoter-proximal; a median over fifteen genes is dominated by
the thirteen that have not been transcribed yet.

Level is preferred to log2FC as the primary scale because the control arms carry 0.3-3 raw
sense reads, so a fold change there is a ratio against noise (DESeq2 lfcSE for PP_2624 is 1.54
at n = 2, i.e. a 95 % interval eight-fold wide either way). The level's numerator and
denominator shrink together, which is why it is steady across libraries whose rRNA share runs
from 26 % to 75 %.

## The rule

A condition is **INDUCED** when all three hold against its own matched control:

1. tssB3 sense level >= **0.30** x the sample's median detected gene (group mean), and
2. DESeq2 log2FC lower 95 % bound (log2FC - 1.96 x lfcSE) > **1**, and
3. tssB3's log2FC is at or above the **99th percentile** of all genes tested in that contrast.

Rules 2 and 3 are what stop a contrast that moves half the transcriptome from scoring. Rule 3
is deliberately a single-gene percentile rather than the project's block statistic, because the
block statistic is the one that collapses when the induction is promoter-proximal.

The 0.30 cut is 2.6x the top of the null band below and equals what rich medium alone already
reaches, so it is if anything generous to the "general" hypothesis.

**Unit A** is defined for T13 as **PP_2625 + PP_2626 (vasI3, tssA3)**, with **tssM3 (PP_2627)
reported in its own column, never inside unit A.** tssM3 carries antisense and read-through
from PP_2628 (T3) and the 51 nt stack at 3,005,146 (T7); including it has been masking unit A's
real behaviour. "Unit A moves" = level >= 0.20 and lower 95 % bound > 1.

## What each outcome would mean, stated now

**The denominator, by pair_id, so it cannot be chosen later.** The first version of this section
said "eight non-osmotic stress arms", then listed ten, and omitted GSE322955's own H2O2 arm. That
is exactly the latitude a pre-registration exists to remove, so every arm is now named and the
classification lives in `config/stress_panel_contrasts.tsv` as the column **`arm_class`**, which
`pipeline/stress_panel.py` counts from. Corrected 2026-12-22, before any of the thirteen pending
arms was counted.

| class | n | arms |
|---|---|---|
| `osmotic` | 3 | S01 NaCl 7 min, S02 NaCl 60 min, S11 GSE322955 NaCl |
| `non_osmotic_stress` | 11 | S03/S04 imipenem 7/60, S05/S06 H2O2 7/60, S12 H2O2 (GSE322955), S13 Cu, S14 Zn, S15 DPD, S16 nitrogen-free, S17 without trace elements, S20 ceftazidime |
| `medium` | 2 | S18 mixed carbon, S19 CAMHB |

- **CONFIRMED osmotic-specific** — all three osmotic arms meet the rule and all eleven
  `non_osmotic_stress` arms stay below 0.15.
- **FALSIFIED as osmotic-specific** — any one `non_osmotic_stress` arm meets the rule.
- **GENERAL stress response** — **four or more of the eleven** do. (The first version said
  "three or more of the eight". Three of eight is 37.5 %; four of eleven is 36.4 %, the nearest
  integer count at the same proportion, so the bar is not being lowered to fit a result that
  does not exist yet.)
- **MEDIUM / OSMOLARITY, not stress** — S19 CAMHB meets the rule while H2O2, Cu, Zn and DPD all
  stay below 0.15. This one has to be named now because the single non-osmotic group already
  above the null band is GSE214391's **LB control at 0.290** — a rich medium with no stressor,
  and LB carries roughly 170 mM NaCl. An osmolarity dose-response explains that reading as
  naturally as "general stress" does.

If the result is mixed — say one arm meets rule 1 but not rules 2-3 — it is reported as mixed.
No arm will be reclassified after the fact.

### Where the protocol quotations come from

Everything this document quotes about doses, timings and media is in
`config/geo/GSE85475_protocol.txt` and `config/geo/GSE322955_protocol.txt`, extracted on
2026-12-22 from the submitters' own series matrices at
`ftp.ncbi.nlm.nih.gov/geo/series/<GSEnnn>/<GSE>/matrix/`. Both are the submitters' verbatim
fields; only the expression matrix and the platform block were dropped. They are committed so
that the quotations can be checked against the record rather than taken on trust - an audit of
this document noted, rightly, that nothing in the repository backed them.

The claims they support:

- GSE85475, `!Sample_treatment_protocol_ch1`: "At mid-exponential growth phase (OD600~0.6)
  different compounds were added at different concentrations. For RNA-seq experiments, the
  following compound concentrations were used: **3 % NaCl, 0.05 mM H2O2 and 0.1 ug/mL of
  imipenem**." Harvests at 7 and 60 min; the control "harvested just prior to compound
  addition".
- GSE322955, `!Sample_characteristics_ch1`, per sample: "glucose (2 g/L) **and trace element
  solution**" for `PP_M9gluc`, against "glucose (2 g/L) and **NaCl (0.35 M)**", "glucose (2 g/L)
  and **H2O2 (5 mM)**" and "**ceftazidime (1 ug/mL)**" - none of which name the trace element
  solution. This per-sample difference is what the control change below rests on.
- GSE322955 timings: "**30 min** (osmotic and oxidative)", "**1 h** (metal...)".

So the two oxidative arms differ in dose by a factor of 100 (5 mM against 0.05 mM). An arm that
responds in one and not the other cannot be told apart from a dose effect by this panel.

### Two groups are both an arm and a control, so the order of evaluation is fixed now

`M9_glucose_woTE` is the condition of S17 and the control of S11, S12 and S16. `CAMHB` is the
condition of S19 and the control of S20. **S17 and S19 are scored first.** If either meets the
rule, the arms controlled by it are reported as **uninterpretable** — not as evidence for or
against — because a treatment measured against an already-induced baseline can only fail rules 2
and 3. Said now, so that it cannot look like a way of discarding an inconvenient arm later.

### The 0.30 cut against the one unchallenged group that approaches it

The sentence above - "the 0.30 cut is 2.6x the top of the null band" - was **wrong**, and the
error is in the safe direction for the "general stress" hypothesis but not for a claim of
induction. 2.6x is 0.30 / 0.115, which is the top of the band only after GSE214391's LB control
is quietly set aside. Measured properly (`results/controls/ceiling/per_sample.tsv`, raw sense
counts 84 and 79 for PP_2624):

> LB control level **0.2897**, exact Poisson 95 % interval on its 163 counts **[0.2469, 0.3377]**.

So 0.30 is **1.036x** the highest unchallenged group's point estimate and sits *inside* its own
confidence interval. The threshold is **not** being changed - moving a pre-registered cut after
three arms have scored is the thing this document exists to prevent. Instead, a reporting rule is
added, and it can only make a claim of induction harder:

> **Any arm whose tssB3 level lands between 0.30 and 0.3377 is reported as "not separable from
> the LB control group", whatever rules 2 and 3 say.** It may still be listed as meeting the
> pre-registered rule; it may not be described in the summary as induced on the strength of its
> level.

### A minimum count, also added before the data

The level is a ratio, and 0.30 is a different number of reads in every library: from 5.5 reads
(GSE118554 SRX4552621) to 115.9 (GSE214391 SRX17737871), a 21-fold spread, and 8.2 to 39.0 within
GSE85475 alone. **Rule 1 may only fire when the condition group carries at least 16 sense reads
on PP_2624 in total.** Sixteen is where the Poisson coefficient of variation of a group total
falls to 25 %, which is what it takes to separate 0.30 from the 0.15 null top at 95 %. The three
scored arms carry 185, 456 and 64 and are unaffected. The raw group total is printed beside every
level so the guard can be checked by hand.

### What rules 2 and 3 do and do not do

Rule 3 is a within-contrast percentile, so **it admits about 1 % of tested genes in every arm, no
matter how much of the transcriptome moved** - roughly 56 genes in a 5,700-gene contrast whether
9 % or 48 % of genes are differentially expressed. It therefore does *not* tighten against a
global response the way the first version of this document implied; what it does is stop tssB3
being called induced when it is merely moving with everything else. One pre-specified gene has
about a 1 % null chance per arm, so across eleven non-osmotic arms the chance that at least one
clears rules 2 and 3 by position alone is of order 10 %. That is why FALSIFIED requires one arm
and GENERAL requires four, and why the margin by which rule 3 is cleared (tssB3's log2FC minus
the arm's own 99th percentile) is reported as a column rather than left as a pass/fail.

## Reported beside every condition, whatever the verdict

Because "tssB3 went up" alone is not a finding when a contrast moves most of the genome:

| column | why |
|---|---|
| tssB3 level, and raw sense counts on both arms | the primary readout, and the counts behind it |
| unit B body level (PP_2610-2622) | did the operon follow, or only its first gene |
| polarity index = proximal (PP_2623-24) / distal (PP_2610-22) | 4.6 at 7 min, 1.9 at 60 min, 0.7 in the control: this is the shape of the thing |
| unit A (PP_2625-26) level and tssM3 level, separately | T10's "unit A stays off" needs re-testing with tssM3 removed |
| tssB2 (PP_4074) level | K2's paralogue of tssB3; a free replicate at a second locus |
| K1 (PP_3088-3110) level | if the functional cluster moves too, this is not a K2/K3 story |
| % genes padj < 0.05 and % with abs(log2FC) > 1 | how much of the transcriptome is moving at all |
| minus-strand depth over the gap's left third, and fragment count | the promoter-proximal measurement from T10 |
| all unit levels also at MAPQ >= 10 | CLAUDE.md's rule; hcp3 loses about two thirds of its reads there |

## The null band this rests on

tssB3 sense level, group means, over every stranded group already processed
(`/opt/t6ss-venv/bin/python`, from `results/<study>/counts/fc_s0.txt` and `fc_s{call}.txt`;
the same scale `pipeline/antisense_ceiling.py` uses):

| group | level | mean raw sense reads |
|---|---|---|
| GSE85475 NaCl 60 min | 1.959 | 152.0 |
| ALE galETKM_A6 | 1.564 | 375.5 |
| GSE85475 NaCl 7 min | 1.044 | 61.7 |
| GSE322955 M9 glucose + NaCl | 0.477 | 32.0 |
| **GSE214391 LB control** | **0.290** | 81.5 |
| GSE281821 ppGpp0 | 0.115 | 8.3 |
| GSE281821 WT | 0.094 | 8.3 |
| GSE214391 selenite 1 mM 1 h | 0.089 | 34.0 |
| GSE118554 citrate | 0.076 | 5.3 |
| GSE149827 evolved glucose M9 | 0.063 | 10.5 |
| ... 18 further groups | 0.047 down to 0.008 | 7.0 down to 0.3 |
| GSE85475 WT control 0 min | 0.038 | 3.0 |

So: 23 groups with no osmotic challenge span 0.008-0.115; the three salt arms are 0.477-1.959;
A6 is 1.564; and the one group in between is a rich medium.

## Known limits of this design, also stated now

- **GSE322955 carries the same culture-age confound as GSE85475's 60-minute arms**, and the
  first version of this document recorded it only for GSE85475. Its controls were harvested at
  OD600 ~0.5 - the moment of addition - while NaCl and H2O2 were harvested 30 min later, Cu and
  Zn 1 h later, and ceftazidime 1 h after its own addition at OD600 ~0.2. So S11-S14 and S20 are
  "treatment plus 30-60 min of extra culture" against "no treatment, no extra time", which is
  the structure this document already criticises in S02. GSE322955 is therefore **not** an
  independent check on that confound. The arms whose control sits at the same culture age are
  **S15, S16, S17, S18, S19** (all harvested at mid-log), together with the three 7-minute
  GSE85475 arms S01, S03, S05 where the extra time is seven minutes. The column
  `time_matched` in `config/stress_panel_contrasts.tsv` carries this, and it is the first thing
  to read beside any arm that scores.
- **Both H2O2 arms align worse than the rest of the study**, the 7-minute arm much worse.
  Measured from `results/GSE85475/qc/` once all 21 libraries were aligned and before any of
  them was counted or scored (mean overall alignment, min-max over three replicates):

  | arm | mean | range |
  |---|---|---|
  | H2O2 7 min | **78.59 %** | 69.47 - 91.69 |
  | H2O2 60 min | **90.98 %** | 83.87 - 98.94 |
  | NaCl 7 min | 89.75 % | 89.26 - 90.68 |
  | imipenem 60 min | 96.72 % | 94.88 - 98.34 |
  | NaCl 60 min | 98.08 % | 96.60 - 98.94 |
  | imipenem 7 min | 99.13 % | 98.95 - 99.26 |
  | 0-min control | 81.83 % | 48.07 - 98.91 |

  The control arm's mean is low only because of SRX2012748 at 48.07 %; its other two
  libraries are at 98.5 % and 98.9 %. The H2O2 arms are low across every replicate, so this
  is a property of those libraries, not of one bad run. An interim note here (2026-12-22,
  since corrected) said the problem was confined to the 7-minute arm; that was written from a
  single 60-minute library at 98.94 % and the second came in at 83.87 %, so the claim was
  withdrawn. The reading that the data supports: roughly a fifth of the 7-minute arm's
  sequencing and a tenth of the 60-minute arm's is not genomic.

  The level statistic is not biased by this - it divides by each sample's own median detected
  gene - but the number of reads any conclusion rests on is smaller. So if either H2O2 arm
  scores below the cut, that result must be reported with its raw sense totals and the
  minimum-count rule beside it, because at this depth low coverage and genuine silence look
  alike. Q30 is also marginally lower in the H2O2 libraries (0.918-0.937) than elsewhere
  (0.924-0.939), which points the same way.
- Two time points cannot locate a peak. We will be able to say the gap-proximal signal is
  already maximal at 7 min and the body fills in by 60 min; not whether it declines after that,
  and not transcription rate versus message stability.
- GSE85475 has **no 60-min unchallenged control**, so "60 min of salt" is confounded with
  "60 more minutes of culture". The imipenem and H2O2 60-min arms are the only available
  stand-in, and that is one more reason they matter.
- ~~The NaCl concentration of each medium has not been read from the papers.~~ **Closed
  2026-12-22, before any new arm was counted**, from the two GEO deposits themselves
  (`ftp.ncbi.nlm.nih.gov/geo/series/.../*_series_matrix.txt.gz`, the allowed NCBI host). The
  numbers are in the section below. The osmolarity reading of LB still rests on general
  knowledge rather than this project's data - but it no longer has to carry anything, because
  S19 (CAMHB vs M9 glucose) is a designed test of exactly that question and S17 separates
  "poorer medium" from it.
- ~~GSE322955's NaCl arm has no stated time point.~~ **Closed: 30 minutes** after adding
  0.35 M NaCl at OD600 ~0.5 - between GSE85475's 7 and 60 min, which is better than it sounds.
- Nothing here is a transcription start site. Coverage transitions are not TSSs, and
  GSE85475 is single-end, so positions carry a read length (~92 bp) of slack.

## What the two deposits say, read 2026-12-22 before any new arm was counted

From the GEO series matrices, which are the submitters' own protocol text.

**GSE85475** (Bojanovic, van Bakel, Long 2017, Appl Environ Microbiol 83:e03236-16). M9 minimal
medium + glucose. "At mid-exponential growth phase (OD600~0.6) different compounds were added…
the following compound concentrations were used: **3% NaCl, 0.05 mM H2O2 and 0.1 μg/mL of
imipenem**. The cultures… were harvested 7 and 60 minutes after the addition of the stress
compounds and **the control was a sample harvested just prior to compound addition**. All
experiments were carried out in 3 biological replicates."

3 % NaCl is about **513 mM** - a severe shock. The quoted sentence also settles, from the
submitters rather than by inference, the limitation above: there is no 60-minute unchallenged
arm, and there was never meant to be one.

**GSE322955** (no associated paper found; deposited 2025, Element AVITI, n = 2). M9 + glucose
2 g/L, 30 °C, inoculated at OD600 0.05, harvested at mid-log OD600 ~0.5. Stresses added at
OD600 ~0.5 and incubated **30 min** (NaCl, H2O2) or **1 h** (Cu, Zn): **NaCl 0.35 M**,
**H2O2 5 mM**, **CuSO4 0.2 mM**, **ZnSO4 0.7 mM**. Iron starvation is 2,2'-dipyridyl 0.2 mM with
FeCl3 left out of the trace element solution; nitrogen starvation is M9 without NH4Cl plus 18
amino acids at 0.05 g/L. Ceftazidime is 1 µg/mL (¼ MIC) added at OD600 ~0.2 for 1 h in CAMHB.

Two consequences, both recorded before the arms were counted:

1. **The oxidative arms are not comparable.** GSE322955 uses 5 mM H2O2; GSE85475 uses 0.05 mM -
   a hundredfold difference. If H2O2 scores in one and not the other, dose is the first
   explanation and the panel cannot separate it from a genuine difference in response.
2. **Three GSE322955 arms had the wrong control, and it is fixed now rather than later.** GEO's
   per-sample treatment field shows that **NaCl, H2O2 and nitrogen-free M9 were grown without
   the trace element solution**, while PP_M9gluc - the group this project had been calling
   `M9_glucose` - was grown with it. Scored against that control, those three arms would carry a
   trace-element difference as well as their own treatment. Their control in
   `config/stress_panel_contrasts.tsv` is now **`M9_glucose_woTE`** ("glucose (2 g/L)" alone,
   PP_M9gluc_wo_TE), which is the matched one. S17 keeps M9_glucose_woTE vs M9_glucose as a
   contrast in its own right, so the size of that difference is measured rather than assumed.

   Stated precisely, because the first wording overclaimed: the **replacement** control
   (M9_glucose_woTE, SRX32368498/99) had not been counted when the change was made and still is
   not. The treated arm and the **discarded** control had been counted, and S11 had already been
   scored INDUCED against it - level 0.477 against 0.009 - and committed. Rules 2 and 3 for S11
   were computed from that discarded comparison and will both change; rule 1 will not, since it
   reads condition samples only. Until M9_glucose_woTE is counted, **S11 carries no valid
   verdict** and is dropped from `per_arm.tsv` rather than left showing the old one.

3. **SRX2012748 is kept, and the earlier note saying otherwise was wrong.** Every GSE85475
   contrast used to carry "its own library is not stranded (frac_s2 0.4758); it is excluded".
   The 0.4758 was an rRNA artefact of calling strandedness on all assigned reads; on
   protein-coding genes the same library is 0.963, i.e. reverse-stranded like the other twenty.
   The pipeline never actually excluded it, so the note described something that was not
   happening. It aligns at only ~48 %, which is its real defect. Measured effect of keeping it:
   the WT_control_0min tssB3 level is 0.0375 with it and 0.0379 without, and S01/S02 clear the
   lower-bound rule at 3.76 and 4.90 against a cut of 1.

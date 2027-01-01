# T13 - the K3 unit B promoter answers to osmotic stress, and not to stress in general

What `results/stress_panel/PANEL.md` scores, read as biology. PANEL.md is the machine's
scorecard: it applies `docs/T13_prereg.md` with no threshold changed and decides the outcome
in code. This file says what the numbers mean, what they do not reach, and what a four-lens
adversarial pass found when it tried to break them.

**Verdict: CONFIRMED osmotic-specific.** Three of three osmotic arms meet the pre-registered
rule; none of eleven non-osmotic stress arms does, and every one of the eleven has an exact
Poisson 95 % upper bound on its level below the induction cut, so they are negative whatever
their sequencing depth rather than merely undersampled.

## The panel

Sixteen arms from two independent studies, both reverse-stranded, counted at `-s 2`:

- **GSE85475** (PRJNA338603, 21 libraries, 3 replicates per group, single-end). One shared
  control harvested at time 0 "just prior to compound addition", then 3 % NaCl, 0.05 mM H2O2
  and 0.1 ug/mL imipenem, each sampled at 7 and 60 min. Because all three treatments share
  that one control, a handling or culture-age effect would appear in all three arms of a time
  point, not in salt alone.
- **GSE322955** (22 libraries, 2 replicates per group, paired-end). An eleven-condition panel
  against M9 glucose: 0.35 M NaCl, 5 mM H2O2, copper, zinc, iron starvation (DPD), nitrogen-free
  M9, trace-element-free M9, a mixed carbon source, CAMHB rich medium and ceftazidime in CAMHB.

Alignment across GSE322955 is uniform, 91.36-98.83 %, and every library is reverse-stranded on
protein-coding genes (`frac_s2` 0.9296-0.9770, none excluded; `results/GSE322955/strandedness.tsv`).
GSE85475 is the noisier study: its two H2O2 groups align at 78.59 % and 90.98 % against
96-99 % for the salt and imipenem groups.

## The result

The three salt arms are the only ones that clear the 0.30 level cut. Everything else sits
between 0.007 and 0.152.

| arm | condition | tssB3 level | raw sense reads | Poisson 95 % upper | verdict |
|---|---|---|---|---|---|
| S01 | NaCl 7 min (GSE85475) | 1.0440 | 185 | 1.2058 | **INDUCED** |
| S02 | NaCl 60 min (GSE85475) | 1.9588 | 456 | 2.1471 | **INDUCED** |
| S11 | 0.35 M NaCl (GSE322955) | 0.4766 | 64 | 0.6086 | **INDUCED** |
| S18 | mixed carbon (toluene) | 0.1522 | 43 | 0.2050 | mixed - rules 2 and 3 only |
| S16 | nitrogen-free M9 | 0.1246 | 11 | 0.2229 | not induced |
| S14 | zinc | 0.0733 | 7 | 0.1510 | not induced |
| S12 | 5 mM H2O2 | 0.0693 | 7 | 0.1428 | not induced |
| S19 | CAMHB rich medium | 0.0499 | 7 | 0.1028 | not induced |
| S05 | 0.05 mM H2O2 7 min | 0.0355 | 5 | 0.0828 | not induced |
| S15 | iron starvation (DPD) | 0.0215 | 3 | 0.0628 | not induced |
| S17 | trace-element-free M9 | 0.0210 | 5 | 0.0490 | not induced |
| S06 | 0.05 mM H2O2 60 min | 0.0142 | 5 | 0.0331 | not induced |
| S20 | ceftazidime | 0.0138 | 3 | 0.0403 | not induced |
| S03 | imipenem 7 min | 0.0101 | 2 | 0.0365 | not induced |
| S04 | imipenem 60 min | 0.0100 | 1 | 0.0557 | not induced |
| S13 | copper | 0.0069 | 1 | 0.0384 | not induced |

Both arms that double as a control for other arms stayed quiet - trace-element-free M9 at
0.0210 and CAMHB at 0.0499 - so no arm is uninterpretable and the pre-registered MEDIUM
outcome, which required CAMHB to fire, is out.

## The two clean arms, and the one that is not

The pre-registration named two things that would unmake a "unit B promoter" reading: the
functional cluster K1 moving too, and unit A rising across the gap with unit B. They split the
three positive arms in a way that matters more than the 3-of-3 headline.

| arm | tssB3 cond/ctrl | K1 fold | unit A fold | polarity |
|---|---|---|---|---|
| S01 NaCl 7 min | 27.8x | **0.98** | **0.96** | 4.62 |
| S02 NaCl 60 min | 52.2x | **6.62** | **5.15** | 1.93 |
| S11 0.35 M NaCl | 22.7x | **0.90** | 2.03 | 3.58 |

At 7 minutes unit B rises 28-fold while K1 and unit A do not move at all. By 60 minutes the
whole T6SS locus is up - K1 6.6-fold, unit A 5.2-fold, and `unitA_moves` fires - so **S02
cannot carry the promoter claim on its own**, whatever its tssB3 level. The claim rests on
S01 and S11: two labs, two media, two different controls, both showing the locus moving
while K1 and unit A do not. Note the wording: the measurement is **tssB3**, not unit B. The
unit B body (PP_2610-22) rises only 1.90x in S01 - 1.10x once PP_2611 and PP_2612 are
dropped - and 1.24x in S11.

The polarity index says the same thing: 4.62 and 3.58 in the clean arms, where the signal
concentrates at the promoter-proximal end, against 1.93 in the late arm where the whole operon
is up and 0.70 in the control. The index is conservative rather than generous: its numerator is
95 % tssB3 diluted by a flat tssC3, and the 1.90x rise in its denominator is almost entirely one
gene, PP_2611 (1.32x without it, 1.10x without PP_2611 and PP_2612). Dropping PP_2611 raises
S01's polarity from 4.62 to 6.52.

### What the 7-minute signal actually is (added 2026-12-25)

**At 7 minutes there is no tssB3 mRNA.** Strand-split, MAPQ >= 10 sense base-coverage over
3,000,300-3,001,200, per library:

| group | total | above 3,000,850 | in 3,000,950-3,001,110 (161 bp) | in tssB3's body (below 3,000,850) |
|---|---|---|---|---|
| control x3 | 76-442 | - | - | (too little to shape) |
| **NaCl 7 min** x3 | 7,913-14,975 | **98-99 %** | **92-94 %** | **0-1 %** |
| NaCl 60 min x3 | 14,113-26,166 | 49-57 % | 32-34 % | **42-50 %** |

So what the panel scores as "tssB3 +4.865, rank 2 of 5,615" at 7 minutes is a discrete ~161 bp
RNA lying in the intergenic gap and overlapping only the top ~145 bp of tssB3's annotated span.
featureCounts credits it to tssB3 because the reads clip the gene's 5' end. By 60 minutes the
gene body is genuinely covered - but that is the arm in which K1 is also up 6.6x, so it cannot
carry the promoter claim either. This extends the read-geometry correction already recorded
below (60-69 % of 7-minute reads have their midpoint outside the gene): the right statement is
not that most reads clip the gene, it is that **essentially none of them are in it**.

This does not overturn the osmotic-specificity verdict, which is about whether this signal is
salt-specific, and it is. It changes what the signal is called. "The K3 unit B promoter fires
under salt" should be read as "a short RNA appears in the K3 intergenic gap under salt"; whether
that RNA is a primary transcript, the 5' end of a transcript that is degraded beyond ~161 bp, or
a processing product, is not decidable here and is the subject of docs/T15_wetlab_request.md.

### PP_2611, the only other gene that moves (added 2026-12-25)

In S01, the only two unit B genes at padj < 0.05 are tssB3 (+4.865) and **PP_2611** (+3.899,
padj 9e-10), 15.7 kb away, with everything between them flat - including tssC3 immediately
downstream of tssB3 (-0.151). S11's two are tssB3 (+4.492) and tssC3 (+1.752); PP_2611 is flat
there (+0.216, padj 0.783). The two clean arms do not have the same per-gene shape.

PP_2611 (PP_RS13615, 2,984,510-2,985,403, DUF6708 domain protein, in the tki5 slot) is not one
of the 59 genes in `config/t6ss_targets.tsv`. Its signal is sense, survives MAPQ >= 10
(92 of 96 reads at MAPQ 42), and is **not gene-body transcription**: 82-89 % of its 7-minute
sense reads fall in a ~220 bp window inside the 894 bp CDS, and that window carries reads in
unstressed GSE322955 and ALE libraries too. Roughly 2.2 of its 3.9 log2 units are shared with
the non-osmotic 7-minute arms against GSE85475's single shared time-0 control, which sits at
the 2nd-5th percentile of its own transcriptome for this gene; a salt-specific component does
survive removing that control (NaCl_7min vs IP_7min+H2O2_7min: +1.699, padj 0.011). Unlike the
tssM3 antisense RNA, the peak has no reproducible ends. Treat it as an unexplained internal
feature, not as evidence that the distal operon transcribes.

## The promoter itself

The 326 bp intergenic gap (3,000,996-3,001,321) carries the signal, and two independent
measurements put its start in the same place.

Counting the 5' ends of sense reads directly from the BAMs over 3,000,400-3,001,400, the three
NaCl 7-minute replicates put their most common 5' end at **3,001,100** (14, 14 and 19 reads),
within a cluster spanning 3,001,096-3,001,105. The time-0 control has a single read in that
whole kilobase.

`pipeline/gap_promoter.py`, which works from per-base coverage turnover rather than read ends,
finds the minus-strand transition at **3,001,084** (NaCl 7 min), **3,001,044** (NaCl 60 min),
**3,001,074** (0.35 M NaCl, the other lab) and **3,001,084** (mixed carbon). It is blank in
every quiet condition, including both controls. CORRECTION, from T14's verification pass: that
phrasing claimed more than the files support. The recorded reason is not "nothing there" but no
power - 32 of the 41 K3 groups in results/controls/gap/transitions.tsv record `minus_turn_why =
too few fragments` against pipeline/gap_promoter.py's floor of 20, and only one records
`profile never rises`. Those groups were not examined and found blank; they were never
examinable. Two out-of-panel groups carry a turn inside the gap. GSE287362 solid-surface
citrate at 12 h turns at 3,001,064 and clears the fragment floor on one of its two replicates
only (41 minus-strand fragments against 4). *(**Added 2027-01-01**, and it should have been here
from the start:* the second is **ALE galETKM_A6 at 3,001,024**, on 779.5 minus-strand fragments -
the largest minus-strand count of all 41 K3 groups in `results/controls/gap/transitions.tsv`, and
about 60 bp from the salt arms' 3,001,084. Listing only GSE287362 made the salt arms look like
the only well-covered groups with a turn, when the single best-covered group in the whole set is
an unchallenged evolved lineage that turns over in the same place.*)*

For completeness, of the eight K3 groups across all nine studies with enough minus-strand
fragments to place a turn at all, **six fall inside the 326 bp gap** - both GSE85475 salt arms
(3,001,084 and 3,001,044), GSE322955's salt arm (3,001,074) and its mixed-carbon arm
(3,001,084), A6 (3,001,024) and GSE287362 12 h (3,001,064) - and **two fall outside it**, at
3,000,864 inside tssB3's body, in GSE214391's LB control and its selenite arm. The other 33 of
41 groups could not be examined.

So: a transcript whose 5' end sits roughly 100 bp inside the gap, upstream of tssB3's start at
3,000,995, reproducible across replicates, across two laboratories and across two methods. That
is what the unit B promoter firing looks like. Gap fragment counts follow the verdict exactly -
145.3 and 223.3 in the GSE85475 salt arms and 49.0 in the GSE322955 one, against 1.3-37 in all
thirteen other arms.

## In the clean salt arm, tssB3 is the second most induced gene in the genome

Rule 3 asks whether tssB3's log2FC reaches the 99th percentile of its contrast. The three
positive arms clear it very differently:

| arm | log2FC | rank | margin over p99 |
|---|---|---|---|
| S01 NaCl 7 min | +4.865 | **2 of 5615** | +3.021 |
| S02 NaCl 60 min | +5.992 | 52 of 5673 | +0.136 |
| S11 0.35 M NaCl | +4.492 | 44 of 5606 | +0.263 |

S01 is not merely above a percentile - tssB3 is the second most up-regulated gene in the whole
transcriptome at 7 minutes of salt. S02 and S11 pass rule 3 by a hair, because in those
contrasts a large fraction of the transcriptome has moved (62.8 % of genes at padj < 0.05 in
S02). Their case rests on rules 1 and 2, where they have room: levels 1.959 and 0.477 against
a 0.30 cut, lower 95 % bounds 4.900 and 2.859 against 1.0.

## It is not the general osmotic-adaptation response, and not RpoS

The obvious deflationary reading is that unit B is simply one more gene in the osmotic regulon.
In the clean 7-minute arm it is not. From `results/stress_panel/de/de_S01.tsv`:

| gene | locus | log2FC | padj |
|---|---|---|---|
| tssB3 | PP_2624 | **+4.865** | 6e-16 |
| tssB2 | PP_4074 | **+4.099** | 3.5e-06 |
| betT (choline transport) | PP_0229 | +0.269 | 0.36 |
| proP (proline/betaine transport) | PP_2914 | +0.236 | 0.63 |
| betC | PP_0077 | +0.056 | 0.94 |
| betI | PP_5719 | -0.169 | 0.64 |
| betB (betaine aldehyde dehydrogenase) | PP_5063 | -0.308 | 0.28 |
| betA (choline dehydrogenase) | PP_5064 | -0.409 | 0.079 |
| **rpoS** | PP_1623 | **-0.204** | 0.43 |

The whole canonical compatible-solute machinery is flat at 7 minutes - not one of those six
genes is significant, and two trend down - while unit B has moved more than 28-fold. The
general stress sigma factor is not up either. So this is an early, specific response, not a
late consequence of osmotic adaptation or of a global RpoS programme.

**K2's unit B moves with it.** tssB2 is +4.099 in the same arm, and a genome-wide
co-expression screen the verification pass ran over 95 stranded libraries from nine studies
puts tssB2, tssC3, vasI2 and tssA2 as the four strongest non-self correlates of tssB3
(rho 0.51-0.63), still rho 0.596 over the 87 libraries left after every salt library is
removed. K2 and K3 share regulation, as their synteny would suggest.

What does **not** follow is that K2 is "induced" by the same rule. The 0.30 cut was calibrated
on tssB3, and tssB2 does not sit on the same scale: tssB2 is already at 0.5145 in GSE214391's
unchallenged LB control, *above* its own salt levels of 0.344 (7 min) and 0.373 (60 min). On
their own scales tssB3's salt levels are 3.6-6.8x its LB value and tssB2's are 0.67-1.12x its
own. Both respond in fold change; only tssB3 goes from off to on.

That screen also returned a negative worth recording: **no transcription factor or nucleoid
protein rises above the correlation background**, so these data contain no candidate regulator
for the promoter - only a co-regulated K2+K3 set.

## The mixed-carbon arm is a solvent exposure, not a richer medium

S18 passes rules 2 and 3 - and with the largest rule-3 margin in the panel, +3.191, rank 2 of
5605 - but its level is 0.1522, half the cut, so it does not meet the rule. Reading it as "a
richer medium also induces unit B" would be wrong twice over.

First, the submitters' own record (`config/geo/GSE322955_protocol.txt`) gives the condition as
"succinate (2g/L), fructose(2g/L), **toluene** (2g/L)". This is an aromatic-solvent exposure,
not a nutrient upgrade. The genuine rich-medium arm is CAMHB, and it is flat at 0.0499.

Second, the gap transition fires in this arm too, at 3,001,084 - the same base as the salt
arms. So toluene appears to be a real, weaker input to the same promoter. That is a finding in
its own right, not an embarrassment to the osmotic claim: the claim is that the promoter does
not answer to stress in general, and eleven stress arms say it does not.

## What the adversarial pass found

Four lenses ran against this result - one attacking the salt signal, one attacking the
negatives, one auditing the code and recomputing every number, one looking for what else moves
with unit B - each followed by a sceptic that tried to refute its own lens's findings. All four
re-implemented the level statistic from the count tables independently and reproduced every
level, raw total, Poisson bound, log2FC and percentile in `per_arm.tsv` exactly.

Nothing broke the verdict. What survived and changed this write-up:

- **The 60-minute arm's confound.** K1 up 6.6-fold and unit A moving were in the wide table and
  in no sentence. They are now the section above, and the claim has been narrowed to S01/S11.
- **Read geometry in the 7-minute arm.** 60-69 % of the reads featureCounts credits to tssB3
  there have their midpoint outside the gene: they are the gap transcript clipping the gene's
  5' end. Under a stricter midpoint-plus-deduplication rule S01 falls from 1.044 to about 0.39,
  S02 to about 1.38 and S11 to about 0.38 - all still above the 0.30 cut, and no verdict moves,
  but **S01's margin is 1.3x the cut, not 3.5x**. The same analysis is what located the 5' end
  at 3,001,100, so the geometry is the promoter signal rather than an artefact of it.
- **The headline about the null band.** "All eleven non-osmotic arms below 0.15" was a point
  estimate from two libraries; two arms' own Poisson intervals cross 0.15 (zinc to 0.1510,
  nitrogen-free M9 to 0.2229). The robust statement, now the primary one in PANEL.md, is that
  all eleven upper bounds are below the 0.30 cut.
- **Five arms were scored on rule 1 alone.** The M9 glucose control carries raw counts 0 and 1
  on tssB3, so DESeq2 drops the gene from those contrasts. They now say so rather than reading
  as though three rules had answered. Their levels are 0.0069-0.0733 against a 0.30 cut.
- **The 0.30 cut was not blind for the three positive arms.** It came from GSE214391, a study
  outside this panel, but the salt libraries were already counted when the pre-registration was
  written, and the level is computed per library. Everything processed afterwards - all eleven
  non-osmotic arms, both medium arms, and the DESeq2 statistics of every arm whose control was
  counted later - was blind. PANEL.md now says this rather than calling the panel pre-registered
  without qualification.
- **The dose argument runs the other way than assumed.** GSE322955's 5 mM H2O2 arm shows a
  *weaker* oxidative signature than GSE85475's 0.05 mM arm, so it is the low-dose arm that
  carries the oxidative negative, not the high-dose one.
- **The gap columns were missing for nine of sixteen arms.** `pipeline/cache_locus.py` and
  `pipeline/gap_promoter.py` have now been run over GSE322955, and all sixteen carry them.

Two attacks were refuted by the sceptics and are recorded because they would otherwise look
like open problems:

- **"K2 does the same thing, so this is architecture, not K3."** tssB2 (PP_4074) does rise in
  the salt arms, but the 0.30 cut was calibrated on tssB3 and does not transfer: tssB2 sits at
  0.5145 in GSE214391's unchallenged LB control, *above* its own salt levels of 0.344 and 0.373.
  tssB3's salt levels run 3.6-6.8x its LB value; tssB2's run 0.67-1.12x its own.
- **"Imipenem is a near-empty arm that proves nothing."** The 7-minute imipenem contrast has 90
  genes at padj < 0.05 and is one of the best-powered negatives in the panel: a 0.30 level would
  have needed about 55 sense reads and 2 were seen. What is true, and weaker, is that no
  canonical beta-lactam marker moves in it.

## What this does not show

- **The gap transition is not a mapped transcription start site.** 5' ends in an RNA-seq library
  can be a start site or a processing site; telling them apart needs 5' RACE, dRNA-seq or
  Cappable-seq. The word "promoter" here is shorthand for "the gap is where the transcript
  starts, on the unit B side only".
- **These libraries carry no UMIs and no duplicate marks**, so PCR duplicates cannot be
  distinguished from a short discrete RNA with reproducible ends. The 7-minute arm's reads sit
  on unusually few distinct 5' positions - the 0th to 3rd percentile of count-matched peers even
  after correcting for its narrower footprint - which is equally what a single sharp transcript
  looks like. Under deduplication alone it is still 0.655, more than twice the cut.
- **n = 2 in GSE322955.** Every arm from that study rests on two libraries.
- **Why the LB control sits so much higher than CAMHB is unresolved.** The 0.30 cut was
  calibrated on GSE214391's LB control at 0.2897, which is 5.8x CAMHB's 0.0499 although both
  are rich media. Standard LB carries far more NaCl than CAMHB, so an osmotic reading is
  available - but it cannot be tested here: GSE214391 has no within-study osmotic contrast and
  no GEO record in this repository, and the NAGGN osmoprotectant operon (PP_1748-1750) cannot
  arbitrate, since it rises 2.9x in LB over CAMHB and only 2.9x in the genuine 513 mM 7-minute
  salt shock itself. At that sensitivity the reporter cannot distinguish early osmotic stress
  from a growth-state difference. This does not touch the panel's verdict - LB is not one of
  the sixteen arms - but it leaves the cut's own provenance less interpretable than it looked.
- **"Specifically" is bounded by the ALE data.** The second-highest tssB3 level anywhere on disk
  is in the evolved GalactoseA6 lineage (1.564, in the pre-registration's own null table; the
  60-minute salt arm's 1.959 is higher - an earlier draft called GalactoseA6 the highest, which
  results/solvent/condition_gradient.tsv contradicts), with no
  osmotic challenge at all. Osmotic stress is the only *condition* in this panel that switches
  unit B on; a mutation can do it too.
- **Nothing here says the protein is made**, that the system assembles, or that K3 is functional.
  This is transcription of one operon.
- **No osmotic arm in this panel is time-matched to its control.** GSE85475's control is time 0;
  GSE322955's osmotic arm is 30 minutes against a control of unstated matching age.

## Files

- `results/stress_panel/PANEL.md` - the scorecard, generated by `pipeline/stress_panel.py`
- `results/stress_panel/per_arm.tsv` - every pre-registered column for all 16 arms
- `results/stress_panel/per_sample.tsv` - levels per library for every gene set
- `results/stress_panel/levels.png` - the figure
- `results/stress_panel/de/` - DESeq2 output per arm
- `results/controls/gap/` - gap coverage, transitions and figures, now covering all 16 arms
- `docs/T13_prereg.md` - the rule, fixed before the data landed
- `config/stress_panel_contrasts.tsv` - the arms and their classes
- `config/geo/GSE322955_protocol.txt`, `config/geo/GSE85475_protocol.txt` - submitter records

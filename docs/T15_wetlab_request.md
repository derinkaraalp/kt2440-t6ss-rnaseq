# Wet-lab request: is the salt-induced K3 signal a real transcript, and does anything past tssB3 come up?

**For:** the Sevilla bench (via João)
**From:** the KT2440 T6SS reanalysis, `derinkaraalp/kt2440-t6ss-rnaseq`
**Date:** 2026-12-25

Every number below is from a file in this repository, with its path. Nothing is quoted from a
paper we have not recounted ourselves. An earlier draft of this request overstated the case in
several places; §10 lists what changed and why, so the bench can see which way the errors ran.

---

## 1. The one-paragraph version

Public RNA-seq shows a sharp, salt-specific signal at the K3 intergenic gap — reported by the
counting software as "tssB3 (PP_2624) up 4.9 log2, rank 2 of 5,615". **It is not tssB3 mRNA.**
At 7 minutes, 92–94 % of the stranded, MAPQ ≥ 10 sense coverage over this kilobase sits in a
**161 bp window in the gap**, and **0–1 % lies in tssB3's body**. The gene is credited only
because the reads clip its 5′ end. By 60 minutes the gene body is genuinely covered (42–50 %) —
but that is the arm in which the functional cluster K1 is also up 6.6×, so it cannot carry a
promoter claim either. The libraries carry no UMIs, so PCR duplicates cannot be excluded, and
9 of the 15 unit B genes carry too few reads to test at all.
**We are asking for one experiment that settles three things the public data cannot: whether
this is a real transcript rather than amplification artefact, whether the gap position is a
transcription start or a processing site, and whether anything downstream of tssB3 is ever
transcribed.** A salt time course, 5′ end mapping on the same RNA, and an acute toluene arm:
**39 libraries** as specified — 18 salt, 18 toluene and 3 untreated — rising to 51 if the
untreated series runs at every time point. 15 in the minimum version (§9). The 5′ and 3′
mapping of §6 runs on RNA from those same cultures and costs no extra libraries.

**In flasks rather than libraries**, since that is what bench time is actually costed in: this
document counts libraries throughout and never states a culture count, so — *my arithmetic, not
the protocol's* — if each biological replicate is one culture sampled serially at every time
point, the full version is **nine cultures** (three salt, three toluene, three untreated) and the
minimum version is **six** (three salt, three untreated). The library count rises with time
points; the flask count does not. If the lab would rather run an independent culture per time
point, the flask count becomes equal to the library count and this is a much larger request —
worth settling before anyone budgets it.

---

## 2. What the public data does establish

The K3 unit B promoter is **osmotic-specific**, confirmed against a rule fixed in advance
(`docs/T13_prereg.md`, scored in `results/stress_panel/NOTES.md`). Sixteen arms, two independent
laboratories: three osmotic arms fire; **eleven non-osmotic stress arms do not** — H₂O₂,
imipenem, copper, zinc, iron starvation, a nitrogen-source shift, ceftazidime and others, at
tssB3 levels **0.007–0.125** against an induction cut of 0.30, every one with a Poisson 95 %
upper bound below the cut. Two further arms are classed as media rather than stresses (CAMHB
0.0499; mixed carbon/toluene 0.1522) and scored separately.

In the cleanest arm — 3 % NaCl, 7 minutes, `results/stress_panel/de/de_S01.tsv` — tssB3 is the
second most up-regulated gene in the transcriptome, +4.865 log2, padj 6×10⁻¹⁶.

A transcript 5′ end sits about 100 bp inside the 326 bp intergenic gap (3,000,996–3,001,321),
upstream of tssB3's start at 3,000,995, found by two independent methods across two
laboratories: read 5′ ends cluster at **3,001,096–3,001,105** in the NaCl 7-minute replicates
(14, 14, 19 reads; the time-0 control has one read in that whole kilobase), and per-base
coverage turnover (`pipeline/gap_promoter.py`) puts it at **3,001,084**, **3,001,044** and
**3,001,074** in three different arms. Those four positions span 56 bases, so the location is
good to roughly fifty bases, not ten.

---

## 3. What is much weaker than it looks

**It is a 161 bp block, not the operon — and not tssB3 either.** Strand-split, MAPQ ≥ 10 sense
base-coverage over 3,000,300–3,001,200, per library, straight from the BAMs:

| group | total | above 3,000,850 | in the 161 bp window | **in tssB3's body** |
|---|---|---|---|---|
| control ×3 | 76–442 | — | — | (too little to shape) |
| **NaCl 7 min** ×3 | 7,913–14,975 | **98–99 %** | **92–94 %** | **0–1 %** |
| NaCl 60 min ×3 | 14,113–26,166 | 49–57 % | 32–34 % | **42–50 %** |

Per gene in the 7-minute arm (`results/stress_panel/de/de_S01.tsv`), for what the counts say:

| gene | log2FC | padj | baseMean | distance from the 5′ end |
|---|---|---|---|---|
| **PP_2624 tssB3** | **+4.865** | 6×10⁻¹⁶ | 34.1 | 105 bp |
| PP_2623 tssC3 | **−0.151** | — | 3.1 | 626 bp |
| PP_2621 | +0.204 | — | 2.2 | 2.5 kb |
| PP_2615 hcp3 | +0.545 | 0.44 | 15.7 | 9.0 kb |

**In this arm the gene immediately downstream of tssB3 does not move at all**, and **9 of the
15 unit B genes have no padj** — too few reads to test. (In the other clean arm, S11, tssC3 does
move: +1.752 at padj 0.0014, consistent across both replicates and flat in all ten other arms of
that study. The two clean arms do not have the same per-gene shape.) An earlier draft of this request described a
"promoter-proximal end up 13×" gradient; that figure was a two-gene bin average in which tssB3
was diluted by a flat neighbour, and it is not a gradient.

**Most of tssB3's own signal is the gap transcript, not tssB3.** The repository's own
verification pass found that **60–69 % of the reads featureCounts credits to tssB3 at 7 minutes
have their midpoint outside the gene** — they are the gap transcript clipping its 5′ end. Under
a stricter midpoint-plus-deduplication rule the 7-minute level falls from 1.044 to about
**0.39**, still above the 0.30 cut but at 1.3× the cut rather than 3.5×.

**PCR duplicates are not excluded.** These libraries carry no UMIs and no duplicate marks. The
7-minute reads sit on unusually few distinct 5′ positions — the 0th–3rd percentile of
count-matched peers — which is what a single sharp transcript looks like and equally what
amplification of a few molecules looks like. Under deduplication alone the level is 0.655.

**One other gene moves, and it is not the operon either.** In the 7-minute arm the only other
unit B gene at padj < 0.05 is **PP_2611** (+3.899), 15.7 kb from the gap with everything between
it flat. It is not operon transcription: 82–89 % of its reads fall in a ~220 bp window inside
its own 894 bp CDS, that window carries reads in unstressed libraries from other studies, and
about 2.2 of its 3.9 log2 units are shared with the non-osmotic arms against the same time-0
control. A salt-specific component does survive (+1.699 against the imipenem and H₂O₂ arms,
padj 0.011), and it is flat in the second laboratory. It is an unexplained internal feature,
flagged here so the bench is not surprised by it, not a reason to do anything differently.

**Three time points exist, not two, and the third already points somewhere.** GSE322955's
0.35 M NaCl arm is a 30-minute shock in which **K1 is flat (0.90×) and the distal genes are
flat (1.2×)**. So there is already an intermediate point with the functional cluster unmoved,
and it says the operon has not come up. It is a different laboratory, medium, dose and n = 2,
so it cannot be placed on the same curve as the 7- and 60-minute points — but it is evidence,
and it argues that the 60-minute distal rise is not the arrival of a wave from the promoter.

At 60 minutes everything is up — distal unit B 19.7×, but also K1 **6.6×** and unit A 5.2× — so
the late point cannot distinguish "unit B finished transcribing" from "the whole T6SS locus came
up for another reason".

---

## 4. The three questions worth bench time

**Q1. Is the gap signal a real transcript, or amplification of a few molecules?**
Settled by UMIs, or simply by seeing it again in fresh RNA with independent libraries. This is
first because every other question is downstream of it.

**Q2. Is the gap position a transcription start or a processing site?**
A coverage transition and a read-end cluster look identical for the two. A processing site would
mean the gap signal is a fragment of something longer, which changes what "the unit B promoter"
means — the repository already flags that the word "promoter" is shorthand here.

**Q3. What is the relationship between the 161 bp gap RNA and tssB3 mRNA?**
The public data has the two states but nothing between them: at 7 minutes a short gap RNA and
no gene body; at 60 minutes a covered gene body, confounded by a locus-wide rise. Three readings
fit — the short RNA is a precursor that is later extended; it is a stable product of a transcript
that is degraded beyond ~161 nt; or it is a separate species and the 60-minute body coverage has
another cause. A time course with intermediate points, read as coverage *shape* rather than as
per-gene counts, separates them. Downstream transcription is part of the same question: 9 of 15
genes are currently below the depth at which DESeq2 returns a statistic, which is a depth problem
before it is a biology problem.

An earlier draft framed the request around distinguishing an elongation wave from a short
terminated transcript. That dichotomy is no longer the right one: at 40 nt/s a wave crosses
unit B's **16.7 kb** (PP_2624's 5′ end at 3,000,995 to PP_2610's far end at 2,984,256) in about
**7 minutes**, and reaches the first distal gene in about a minute — so by the earliest
practical sampling time a wave would already have passed, and the flat neighbour at 7 minutes
rules it out anyway. The open question is not when the operon comes up but **whether it ever
does**.

---

## 5. Arm 1 — the salt time course

**Design.** KT2440 in **M9 + glucose at 37 °C**, grown to OD₆₀₀ ≈ 0.5, then NaCl to 3 %
(≈ 513 mM), matching GSE85475. Harvest at **0, 5, 7, 20, 40, 60 min**; three biological
replicates; stranded; **18 salt libraries, plus controls (below)**.

- **The medium is specified on purpose.** Do not substitute LB. Standard LB already carries
  roughly 170 mM NaCl, and the repository's own cut was calibrated on an LB control sitting at
  0.2897 — 5.8× the CAMHB control and close to the induction band with no salt added at all
  (`results/stress_panel/NOTES.md`). In LB, "3 % added" is a different experiment and the
  baseline may already be partly induced.
- **7 minutes is in the grid deliberately**, so at least one new point sits exactly where the
  entire public signal was measured and can be compared directly with GSE85475's arm.
- **Controls, counted separately.** The 18 above are salt samples only; time 0 is the one
  untreated point among them. A no-salt sample at each later time point is the right design and
  costs **15 more libraries** (5, 7, 20, 40, 60 min × 3), giving 33 for this arm. If that is too
  many, **3 more** — untreated at 60 min — is the minimum that separates salt from culture
  ageing, giving 21. GSE85475 had only a single shared time-0 control, which is exactly why its
  60-minute arm cannot be read cleanly, and an earlier version of this request repeated that
  mistake: it called the per-time-point vehicle "the right design" and then specified 18
  libraries that contained no vehicle at all.

**Depth is the binding constraint, not replicate number.** GSE85475 is **single-end**; its
salt-relevant libraries run **9.95–16.44 M reads** and the study as a whole 6.40–21.65 M (not,
as an earlier draft said, 5–7 M read pairs), and at that depth 9 of 15 unit B genes were still
untestable. To answer Q3, ask for **≥ 30 M reads per library**, and prefer
depth over the sixth time point if a trade is needed. A per-gene plot along unit B at 10 M
reads would be Poisson noise.

**Please use UMIs if the kit allows it.** That alone settles Q1.

---

## 6. Arm 2 — 5′ end mapping, on the same RNA

We know within about fifty bases where to look, which is close enough to design primers.

**What to run:** anything separating primary 5′ ends (5′-triphosphate) from processed ones
(5′-monophosphate) — **dRNA-seq (±TEX)** or **Cappable-seq**. Both are current and orderable.

**A note on 5′ RACE.** The classic ±TAP protocol works in principle, but tobacco acid
pyrophosphatase was discontinued by its supplier around 2016–17. Use RppH or a
5′-polyphosphatase in its place, or template-switching RACE, and check the enzyme is available
before planning around it. Run it on the **7-minute and 20-minute** samples — both are in the
Arm 1 grid.

**Measure the transcript's length and 3′ end — this is the cheapest high-value addition.**
Nothing in the public data bounds the RNA from below, and the coverage says it is short: 93 % of
the 7-minute signal sits in 161 bp, so expect a band of roughly **110–180 nt**, possibly a smear
if it is a degradation intermediate. A **Northern blot** with a probe over 3,000,900–3,001,100 is
the single most informative assay available here: a discrete band says a stable short RNA, a
ladder or smear says a decay product of something longer, and a long band says the short
footprint is a coverage artefact of degradation during handling. **Term-seq** or **3′ RACE** on
the same RNA would place the 3′ end precisely. Taken with the 5′ mapping, that is the whole
molecule — and it answers Q3 more directly than any count-based comparison can.

**A second target on the same RNA, if cheap to add.** T7 found a discrete ~185–225 nt antisense
RNA inside tssM3 at 3,005,230–3,005,455, with reproducible ends (5′ at 3,005,438 and
3,005,451–456; 3′ at 3,005,229–233 and 3,005,270–273), in the six stranded datasets examined at
the time. The same ambiguity applies — transcript or processing product — and the same
experiment answers both.

---

## 7. Arm 3 — an acute toluene shock

**Why.** GSE322955's "mixed carbon source" arm is, per the submitters' protocol, succinate +
fructose + **toluene** at 2 g/L each. Its tssB3 level is **0.1522** — half the induction cut and
*below* the salt arms (0.477, 1.044, 1.959), so it did **not** fire on level. What makes it
interesting is different: its tssB3 fold change ranks **2 of 5,707** in its own contrast, and
the gap transition appears at **3,001,084**, the same position as in salt.

T14 asked whether this is a solvent response and found none — ttgABC (PP_1384–1386, the toluene
efflux pump) mean log2FC **+0.183**. But that negative is bounded by exposure geometry, in the
submitters' own words: the toluene arm is in the **growth** protocol (cells grown *through*
toluene from inoculation, harvested at mid-log), while the salt arm is a 30-minute **shock**. An
acute response that had resolved by harvest is invisible there.

**Design.** Toluene added to an established culture at OD₆₀₀ ≈ 0.5, same time points as Arm 1,
matching the salt arm's geometry. **Three replicates, not two** — this arm is likely to produce
a negative, and n = 2 cannot bound one: in GSE322955 (n = 2) DESeq2 could not estimate tssB3's
log2FC at all in five of eleven arms. **18 toluene libraries**, or 9 at 0/7/60 min.

**Run it alongside Arm 1 and it needs no controls of its own.** Same medium, same OD, same time
grid: one untreated series then serves both arms, which is why the totals in §1 count the
untreated libraries once. Run standalone, it carries the same control cost as Arm 1 (+3 minimum,
+15 for a vehicle at each point).

**Dose.** Toluene's aqueous solubility is about 0.5 g/L, so the published 2 g/L is roughly four
times saturation and the effective exposure was undefined. Dose at **0.2 g/L nominal**.

**Do not seal the flask.** An earlier draft suggested sealing to control volatility. That is
wrong twice over: KT2440 is an obligate aerobe with no fermentative or denitrifying route, so a
sealed culture at OD₆₀₀ 0.5 becomes oxygen-limited within the hour and mounts a large
transcriptional response of its own — which would hit this arm and not the salt arm. And
sealing does not define the dose anyway: toluene's air/water partition coefficient is about
0.27, so with a typical headspace a large fraction sits in the gas phase. **Keep normal aerobic
culture, use a loosely capped vessel, and measure the aqueous toluene at harvest** (headspace
GC) rather than relying on the nominal dose.

---

## 8. Practical points

- **Stranded libraries are essential.** **11 of the 15 unit B genes carry more antisense than
  sense in the unchallenged control** of the study this request is built on, so unstranded
  counting over this locus largely measures the wrong strand. This project's conclusions have
  turned on that more than once. The public
  datasets we trust are empirically reverse-stranded; we have not verified which kit they used,
  so choose a standard dUTP-based protocol rather than copying a kit name from us.
- **rRNA depletion, not poly(A) selection.**
- **Stop transcription at harvest** — RNAprotect, or phenol/ethanol straight into the culture. A
  5-minute point is meaningless if the pellet spends five minutes warming up.
- **What to send back.** Raw FASTQ plus a sample sheet naming time, treatment and replicate. We
  run the same pipeline on it as on everything else here (`pipeline/run_all.sh`), so new data is
  scored exactly like the public data it extends.

---

## 9. If only part can be run

**First, the assay that costs no libraries at all.** A Northern blot over 3,000,900–3,001,100
(§6) on RNA from a single 7-minute salt culture says whether this is a discrete short RNA or a
degradation product. It is the cheapest item in this request and the one that most changes what
we would call the signal. If nothing else can be run, run that.

**Then 15 libraries: 0, 7, 20, 60 min under salt plus untreated at 60 min, three replicates,
≥ 30 M reads, with UMIs.** That answers Q1 (real transcript or artefact) and Q3 (does anything
past tssB3 come up), which are the two that change what we think this locus is doing. The
untreated 60-minute point is not optional padding — without it the 60-minute comparison has the
same defect as GSE85475's, and an earlier version of this section listed 12 libraries that
omitted it.

The 5′ mapping and the toluene arm are each worth doing and neither changes that interpretation
on its own. Of the two, the 5′/3′ mapping is the better buy: it runs on RNA already collected,
while the toluene arm spends 18 libraries on a question §7 itself expects to come back
negative.

---

## 10. What changed from the first draft of this request

Recorded because the errors all ran the same way — they made the case look stronger than it is.

- The toluene arm's tssB3 level was given as **1.467**. That number is the contrast's standard
  error, not a level; the level is **0.1522**, about ten times smaller, and below the induction
  cut. The arm is still worth running, but for its fold-change rank and gap position, not its
  level.
- "No time point between 7 and 60 minutes at which K1 is still flat" — false; the 30-minute arm
  in the draft's own table is exactly that, and it points away from the hypothesis the draft was
  built on.
- "The promoter-proximal end is up 13–28×" — a bin average hiding a flat neighbour.
- Unit B's length was given as 13 kb; it is **16.7 kb**, so the elongation timing was ~29 % out.
- The public libraries were called 5–7 M read pairs; GSE85475 is **single-end at 11–16 M reads**,
  and the depth advice built on that figure was too low to answer Q3.
- The eleven negative arms' range was given as 0.007–**0.152**; 0.152 is the toluene arm, which
  the same draft then presented as having fired. The eleven run **0.007–0.125**.
- The 5′ position was called accurate "to about ten bases"; the four published positions span
  **56**.
- The library total was called "roughly 20"; as specified it is now **36**, because
  Arm 3 was also raised from two replicates to three (see §7). Arm 1 is 18 and Arm 3 is
  18; the reduced versions are 12 and 9.
- Dropped caveats now restored: the 60–69 % read-clipping correction, the absence of UMIs, and
  that "promoter" is shorthand for "where the transcript starts on the unit B side".
- "Nitrogen starvation" is a nitrogen-*source* shift (M9 without NH₄Cl, plus eighteen amino
  acids), not starvation.
- Sealing the toluene flask would have oxygen-limited an obligate aerobe.

**A second pass on 2026-12-25, after a per-gene and per-base audit, changed the request again:**

- The central object was still wrong. Both earlier drafts treated the signal as tssB3
  transcription. It is not: at 7 minutes **0–1 %** of the sense coverage lies in tssB3's body and
  **92–94 %** lies in a 161 bp window in the gap. The repository had recorded that 60–69 % of
  reads "clip the gene's 5′ end"; the truth is that essentially none of them are in the gene.
- Q3 was "does anything past tssB3 transcribe". It is now the relationship between the short gap
  RNA and tssB3 mRNA, because the 60-minute arm shows the gene body genuinely covered (42–50 %)
  while the 7-minute arm shows none of it.
- A **3′-end and length measurement** was missing and is now in §6 — on this evidence it is the
  highest-value assay in the whole request, and the cheapest.
- "The gene immediately downstream of tssB3 does not move at all" was stated generally but holds
  only for the 7-minute arm; in the 30-minute arm tssC3 moves (+1.752, padj 0.0014).
- The depth figure "11–16 M reads" was right in the middle and wrong at the edges: the
  salt-relevant libraries run 9.95–16.44 M and the study 6.40–21.65 M.
- PP_2611 is now named in §3 rather than left for the bench to discover.
- The antisense point in §8 was an assertion; it is now the count: 11 of 15 unit B genes.

**A third pass the same day fixed the request's own arithmetic**, which had drifted as sections
were rewritten independently:

- §5 called a no-salt sample at each time point "the right design" and named a 60-minute no-salt
  control as the minimum, then specified 18 libraries containing neither. The 18 are salt
  samples; the controls are now counted separately (+3 minimum, +15 for the full vehicle series),
  and §1's total moves from 36 to **39** (51 with the full series).
- §9's "12 libraries" had the same gap — no untreated 60-minute point, which is exactly the
  defect §5 faults GSE85475 for. It is now **15**.
- §9 listed only the three sequencing arms and omitted the Northern blot, although §6 had just
  called it the most informative assay here and it costs no libraries. It is now the first item.
- Arm 3's control cost was never stated. Run alongside Arm 1 it shares the untreated series and
  adds none; standalone it carries the same +3/+15 as Arm 1.

---

## 11. What none of this would settle

- **Protein.** Every statement in this project is about transcription. Nothing here shows a Hcp3
  or VgrG3 protein is made, let alone a working secretion system. A western blot or secretion
  assay on these same cultures would be worth more than any additional RNA-seq — and if Q3 comes
  back negative, RNA-seq has gone as far as it usefully can.
- **Whether K3 ever does anything.** K3 is reported silent and non-functional under laboratory
  conditions. A promoter firing does not contradict that; a promoter can fire on an operon whose
  product is never assembled — which is precisely what Q3 is testing.
- **Why the LB control sits so high.** It is 0.2897, 5.8× CAMHB's, and unresolved. An osmotic
  reading is available (LB carries far more NaCl) but untestable in the data we have. If the lab
  ran one extra pair — LB versus LB with the salt removed — it would settle a loose end this
  project has carried since T13.
- **The evolved lineage.** `galETKM_A6` reaches tssB3 level **1.5641** with no osmotic challenge
  — second only to the 60-minute salt arm's 1.9588, and on the unit-B aggregate (0.851 against
  0.6892) higher than it — and carries a missense in mvaT (`results/algu/REGULON.md`). Separate
  thread; this experiment does not touch it.

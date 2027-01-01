# T10 — reading the matched controls

What T9 left open: the "both K3 units up" pattern rested on two contrasts that could not carry
it. **ALE1** compared a galactose-evolved isolate with a wild type from a *different study*, so
carbon source, strain engineering, evolution and study all differed at once. **HNS1** compared
KT2440(pCAR1) ΔturA with a *plasmid-free* wild type, changing two variables together, in a
library that turned out to be unstranded.

Neither BioProject can give a perfect control, but both can give a much better one. The answers
come out opposite, so they are kept apart below.

This file was rewritten on 2026-12-21 after an adversarial check of its first version. Four
claims in it were wrong or overstated; section 5 lists them, with what replaced them.

Numbers below are from `per_unit.tsv`, `per_gene.tsv`, `context.tsv`, `factorial.tsv`,
`genotype.tsv`, `qc.tsv`, `gap/GAP.md`, `gap/transitions.tsv`, `gap/per_group.tsv`,
`shape/SHAPE.md`, `ceiling/CEILING.md` and `ceiling/per_sample.tsv` in this directory, and from
`../unit_ratio/per_contrast.tsv` and `../ALE/checks/readthrough_fragments.tsv`.

---

## 1. ALE — the pattern survives, and it is the strongest contrast in the project

PRJNA655507 holds no wild type at all: all 14 runs are engineered, adaptively evolved isolates,
genotype `KT2440 galETKM` (lineages A5, A6, A8) or `KT2440 xylD` (A1–A4). The cross-study
control cannot be replaced. What the project does contain is **sister lineages of the same
engineered background, evolved and sequenced in the same batch** — which controls everything
ALE1 confounded except the evolution itself.

**L1 = A6 against its own sisters A5+A8.** On sense reads, every one of the 18 K3 genes is
significantly up (padj < 0.05), +3.18 to +6.85; unit A median +5.85 (3/3), unit B +4.80 (15/15).
K2 does the same (+4.76 unit A, +4.83 unit B, 11/12 genes). Background, batch and carbon source
are held constant.

**Three control contrasts settle what L2/L3 could not.** All three are new in this pass and all
three use sense reads (`per_unit.tsv`, `context.tsv`):

| | K3 unit A | K3 unit B | K2 A/B | K1 | K3 excess over flank |
|---|---|---|---|---|---|
| L1 A6 vs its sisters A5+A8 | +5.85 (3/3) | +4.80 (15/15) | 3/3, 11/12 | 18/22 | +4.93, **99.9th pct** |
| **L4** galETKM_A5+A8 vs xylD — the background with A6 taken out | −0.29 (0/3) | −0.40 (0/14) | 0/3, 0/11 | 0/22 | −0.13, 28th |
| **L5** A5 vs A8 — sister placebo | −0.01 (0/3) | −0.11 (0/12) | 0/3, 0/10 | 2/22 | −0.17, 21st |
| **L6** xylD_A1 vs A2+A3 — the same placebo, other background, same 2-v-4 shape | −0.30 (0/3) | +0.06 (0/13) | 0/3, 0/11 | **13/22** | +0.12, 79th |

- L4 closes L2 and L3. Both of those contain A6 inside their condition group, so neither was
  independent evidence. With A6 removed the galETKM background carries **no K3 signal at all**.
  T9's "confounded by evolution time" is replaced by a measurement.
- L5 and L6 are the null. L5 moves 33.2 % of the genome at padj < 0.05 and L6 11.6 %, yet
  neither moves a single K2 or K3 gene. Lineage pairs differ a great deal for reasons that are
  not K2/K3.
- L6 is the useful warning: it lifts **K1** (13 of 22 genes, median +1.89) while leaving K2/K3
  flat. K1 is modulated between lineages as a matter of course; K2 and K3 are not.

**Only one lineage of seven switches K2/K3 on.** Sense level of each unit as a multiple of that
sample's median gene (`ceiling/per_sample.tsv`, group means):

| unit | A6 | the other six lineages |
|---|---|---|
| K3 unit A | 3.21 | 0.18 – 0.27 |
| K3 unit B | 0.71 | 0.023 – 0.034 |
| K2 unit A | 4.17 | 0.23 – 0.31 |
| K2 unit B | 1.08 | 0.045 – 0.054 |

The measured sense share moves with it: K3 unit B is 0.81 sense in A6 against 0.15–0.27 in the
other six — elsewhere the little signal there is, is mostly antisense; in A6 it is transcription.

**But A6's change is not confined to K2/K3, and that matters for how L1 is described.** K1 rises
too (+3.80, 18 of 22 genes, flank excess +3.55 at the 99.4th percentile), and so do unrelated
loci. All three T6SS clusters firing at once points at a *trans*-acting regulatory change whose
footprint happens to be largest at the two silent clusters, not at "an activation acting at the
K3 gap". What keeps L1 meaningful is the size of the step, not its uniqueness: K1 goes from
1.27–2.72 to 4.63 (about 1.7× the next highest lineage), while K3 unit B goes from 0.023–0.034
to 0.71, about 21×. K1 is turned up; K2 and K3 are turned on.

**Two things L1 cannot settle.**
- The two A6 libraries are two sequencing replicates of **one isolate** (titles `A6_F90_I1
  Replicate 1` and `Replicate 2`; the same scheme in all seven lineages), so L1's p-values carry
  no lineage-level variance on the condition side. L5 is the honest calibration of that, and it
  is flat at K2/K3.
- Nothing here says *why*. A regulatory mutation acquired during the evolution is the obvious
  guess and is not testable from RNA-seq: bowtie2 ran end-to-end, so there are no soft-clipped
  reads to look for an insertion with. That is T12, and it needs DNA.

**A mirror image of T3, measured here.** In A6, plus-strand fragments crossing PP_2628's stop
*from tssM3* number 198 per size-factor-normalised library against 6–11 in the other six
lineages, and plus-strand coverage inside PP_2628 is 470 against 40–67
(`../ALE/checks/readthrough_fragments.tsv`). So in A6 the unit A transcript reads through past
tssM3's stop and covers PP_2628 **antisense** — the exact reverse of GSE281821, where PP_2628
reads through into tssM3. PP_2628's own transcription does not move (sense log2FC −0.41, padj
0.11). This also explains why the unstranded figure for PP_2628 in L1 is +0.54: it is the
antisense read-through, not PP_2628.

---

## 2. Where inside the gap each unit starts — measured, not inferred

This is the one thing in T10 that bears directly on the promoter question, and the first version
of this file argued it the wrong way (section 5, correction 1). The right measurement is the
shape by strand across the 326 bp gap, and both units run outward from it, so two opposite
transitions inside it — minus falling, plus rising, quiet zone between — is the
divergent-promoter-pair signature. One promoter on one side cannot make two; read-through from a
neighbour would carry one strand straight across. `pipeline/gap_promoter.py`, `gap/GAP.md`.

Mean depth over each third of the K3 gap, as a multiple of the sample's median gene
(`gap/per_group.tsv`), and where each strand turns over (`gap/transitions.tsv`):

| group | minus (unit B) L / M / R | plus (unit A) L / M / R | minus turns at | plus turns at |
|---|---|---|---|---|
| ALE galETKM_A6 | **0.767** / 0.006 / 0.010 | 0.059 / 0.213 / **1.878** | 3,001,024 | 3,001,314 |
| ALE galETKM_A5 | 0.003 / 0.000 / 0.000 | 0.001 / 0.007 / 0.021 | outside the gap | outside |
| ALE galETKM_A8 | 0.005 / 0.000 / 0.000 | 0.014 / 0.014 / 0.018 | outside | outside |
| GSE85475 NaCl 7 min | **10.19** / 0.007 / 0.000 | 0.055 / 0.266 / 0.313 | 3,001,084 | not measurable |
| GSE85475 NaCl 60 min | **3.570** / 0.131 / 0.066 | 0.079 / 0.344 / 0.499 | 3,001,044 | 3,001,134 |
| GSE85475 0 min control | 0.015 / 0.000 / 0.000 | 0.046 / 0.055 / 0.039 | outside | outside |

*(**Corrected 2027-01-01.** The NaCl 7 min row previously gave a plus-strand turn of 3,001,134.
`results/controls/gap/transitions.tsv` records no plus turn for that group: `plus_turn` is empty
with `plus_turn_why = too few fragments`, 15.7 plus-strand fragments against `gap_promoter.py`'s
floor of 20. 3,001,134 is the **60-minute** arm's plus turn, which does clear the floor at 64
fragments. Nothing about the minus strand — which is the side the salt result rests on — changes:
the 7-minute minus turn at 3,001,084 stands on 145.3 fragments. But no claim should be made about
the unit A side of the gap under salt at 7 minutes.)*
| GSE322955 glucose + NaCl | **0.750** / 0.009 / 0.012 | 0.014 / 0.058 / 0.247 | 3,001,074 | 3,001,224 |
| GSE322955 glucose | 0.008 / 0.015 / 0.015 | 0.033 / 0.058 / 0.062 | outside | outside |

Read the first row across: minus-strand coverage is confined to the gap's **left** third and
plus-strand coverage to its **right** third, with a trough between them. That is the signature,
in the one clean matched contrast in the task.

**K2 replicates it in the same samples.** At K2's 274 bp gap (4,601,892–4,602,165), A6 turns the
minus strand (unit A there) over at 4,601,904 and the plus strand (unit B) at 4,602,144 — two
opposite transitions 240 bp apart, both inside the gap, on 6,140 fragments. Two paralogous loci,
same architecture.

**The architecture is not A6's.** At K2 the sisters show the same two transitions at the same
coordinates, 30–40× lower (`gap/gap_K2.png`). What the evolution changed is the output of these
promoters, not their position.

**And unit B's promoter is inducible in a wild type.** Two independent studies say so:

- GSE85475 (NaCl shock) turns unit B on from the same position — minus turnover 3,001,044 at
  60 min and 3,001,084 at 7 min, against A6's 3,001,024, all within 60 bp.
- GSE322955 (M9 glucose ± NaCl) repeats it more weakly: 3,001,074 with salt, nothing without.
- On level, GSE85475 NaCl 60 min reaches **K3 unit B 0.689 × the median gene at 0.82 sense
  share** — A6 is 0.708 at 0.81 (`ceiling/per_sample.tsv`). A wild type under salt gets unit B
  as high as the evolved lineage does.

So the honest headline is sharper than "A6 is unique": **unit B is a salt-inducible promoter in
wild-type KT2440; what distinguishes A6 is unit A.** K3 unit A is 3.21 in A6 against 0.52 in
NaCl 60 min and 0.14–0.38 in every other group. (The one apparent exception, GSE287362 solid
surface at 0.84–1.15, is not unit A at all: vasI3 and tssA3 are at 0.03–0.05 and the whole
figure is PP_2627 — the 51 nt read stack at 3,005,146 that T2 and T7 already identified.)

**Three corrections to the two paragraphs above, made in T13 (2026-12-22) from
`../stress_panel/per_arm.tsv` and a per-gene recount of `GSE85475/counts/fc_s{0,2}.txt`.**
They do not overturn the headline; they narrow it.

1. *"Unit A stays off under salt" is wrong.* With tssM3 removed — it has to be, it carries the
   PP_2628 read-through of T3 and the T7 stack, and it is the only K3 gene that does **not**
   move at 60 min (1.5×) — unit A is vasI3 + tssA3, and both rise at 60 min: 0.047 → 0.283
   (6.0×) and 0.068 → 0.333 (4.9×), with the DESeq2 lower 95 % bound above 1. At 7 min they do
   not move (1.2× and 0.9×). So unit A does fire under salt; it reaches 0.318 against A6's 3.21,
   a tenth. "What distinguishes A6 is unit A" survives as a statement about magnitude, not about
   whether the promoter can fire at all.
2. *"As high as the evolved lineage" is true only in absolute units, and only without the
   MAPQ filter.* CLAUDE.md requires a MAPQ >= 10 count beside the all-reads one, and
   `ceiling/per_sample.tsv` now carries it. Unit B keeps only **74-76 %** of its reads there,
   because hcp3 (PP_2615) multi-maps with hcp2 - and the two arms lose different amounts, so
   the comparison inverts: all reads give A6 0.708 against NaCl 60 min 0.689, while at
   MAPQ >= 10 it is A6 **0.481** against NaCl 60 min **0.597**. Neither ordering is worth
   anything; the pair is a coin flip, which is the point. (tssB3 alone, the gene T13 tests,
   keeps 92-99 % and is not affected: 1.959 -> 1.933 under salt, 0.0375 -> 0.0370 in the
   control.) What does not flip is the comparison against the cell's own T6SS output: At 60 min the whole cell is
   transcriptionally elevated: K1 sits at 19.0 × the median gene against 2.9 in the control, and
   62.8 % of genes have padj < 0.05. Measured against the cell's own T6SS output, unit B / K1 is
   **0.036 under salt against 0.153 in A6** — A6 is 4.2× higher (`ceiling/per_sample.tsv`,
   group means). A6 turns K3 up relative to everything else; salt at 60 min turns everything up.
3. *The 7-minute row is one gene, not the unit.* Of the fifteen unit B genes, only tssB3
   (PP_2624, 0.038 → 1.044, 27.5×) and, much more weakly, PP_2611 (0.021 → 0.325) move at
   7 min; the other thirteen sit between 0.0× and 2.1×. The polarity index — proximal
   (PP_2623-24) over distal (PP_2610-22) — is **4.62 at 7 min, 1.93 at 60 min, 0.70 in the
   control**. The promoter fires first and the body fills in later, so a unit median at 7 min
   measures the thirteen genes that have not been transcribed yet. PP_2611 moving on its own at
   7 min, thirteen genes away from the promoter and with everything between it flat, is not
   explained.

**What this still cannot say.** A coverage transition is not a transcription start site; it is
equally consistent with a processing site, and these are not capped RNAs. 5′-end mapping — RACE,
dRNA-seq or Cappable-seq — is what would settle it. Single-end libraries (GSE85475, GSE322955 is
paired) give one end of each fragment, so their positions carry a read length of slack.

---

## 3. HNS — the pattern does not survive, and the variable that carries it is the plasmid

PRJNA602340's four log-phase arms form a full 2×2: turA deletion × pCAR1 carriage, n = 2 each.
The deletion is confirmed in the counts themselves — turA (PP_1366, mvaT) is 468–631 CPM in the
four WT samples and 0.22–9.01 in the four ΔturA samples (`genotype.tsv`).

**Everything in this section is unstranded** (featureCounts `-s 0`; frac_s2 0.4982–0.5018 in all
eight samples). No contrast below distinguishes sense from antisense.

| | K3 unit A | K3 unit B |
|---|---|---|
| H1 ΔturA, pCAR1 present in both arms | +0.58 (2/3) | +0.79 (9/15) |
| H2 ΔturA, no plasmid in either arm | +0.88 (1/3) | **−0.05 (0/15)** |
| H3 pCAR1 alone, turA intact | +1.53 (3/3) | +0.69 (2/15) |
| H4 = João's HNS1 | +2.96 (3/3) | +1.51 (12/15) |

**H4 is not a fourth piece of evidence.** The 2×2 telescopes through WT_pCAR1, so H4 = H1 + H3
by construction; across 5,707 genes the two agree at Pearson 0.99999, median difference +0.026,
max 0.050. That identity is about effect sizes only — H4's median lfcSE is 0.220 against a
propagated 0.320 — so H4's 61.9 % padj < 0.05 is a real 2-v-2 test of the summed effect, not
H1's and H3's significance added. H4 is redundant, not powerless.

**Fitted as the crossed design it is, the plasmid dominates.** `~turA + plasmid` over all eight
samples gives each main effect five residual degrees of freedom and separates them
(`factorial.tsv`): plasmid main effect K3 unit A +1.48 (3/3 up, 95.5th genome percentile), unit B
+1.07 (11/15, 90.3rd); turA main effect unit A +0.72 (2/3, 91.1st), unit B +0.46 (3/15, 82.8th).

**The interaction is estimable, and it is a trend.** The first version of this file said it was
not resolvable at n = 2. That is wrong: `~turA + plasmid + turA:plasmid` is the saturated
four-group model and leaves the same four residual degrees of freedom. Fitted, with the
baselines forced so the coefficient is exactly (H1 − H2), K3 unit B gives **+0.84 — numerically
the H1 minus H2 difference — but only 1 of 15 genes reaches padj < 0.05**, and unit A gives
−0.03 with 0/3. So "the turA effect on unit B is much larger with the plasmid" is a trend that
does not survive a gene-by-gene test, and the additive main effects quoted above average over
it.

**K3 is not a local maximum here.** Its excess over the 25 genes on each side is +0.24 (H1),
+0.36 (H2), +0.24 (H3), +0.62 (H4) — the 78th, 91st, 82nd and 87th percentile of the same
statistic genome-wide (`context.tsv`). Compare ALE L1's 99.9. And the contrasts themselves are
transcriptome-scale: 43.0 % of genes are padj < 0.05 in H1 and 61.9 % in H4 (33.4 % move more
than twofold), against 9.1 % in H2 and 20.5 % in H3. In H1 and H4 "significantly up" is weak
evidence on its own, exactly as T9 found for P011.

Two further caveats on this study. The arms are **not matched on library composition**:
SRX7584771 (WT_pCAR1) carries 5.86 % rRNA against 0.12–0.92 % in the other seven, and the top-10
gene share is 11.3/11.5 % in turA_pCAR1 against 19.2–27.7 % in the plasmid-free arms
(`qc.tsv`) — depletion efficiency varies along the same axis as the contrast. And alignment is
92.0–95.4 % in the pCAR1 arms against 96.5–97.5 % plasmid-free, as expected since pCAR1 is not
in the reference.

**The gap here, with its fragment counts.** The 326 bp gap gains +3.43 in H3 and +4.14 in H4,
far more than either unit, while PP_2628 *falls*. But proper pairs at MAPQ ≥ 10 over that gap
number 2 and 4 in WT_noplasmid against 44 and 73 in turA_pCAR1, so these are log ratios against
a 2–4 fragment baseline with a pseudocount. The direction is consistent across replicates and
the strand-blind profile does dip inside the gap and rise after it (`gap/gap_K3.png`, bottom two
panels). Nothing here resolves strand, and the same statistic returns +2.587 for GSE118554
citrate and +2.600 for GSE322955 NaCl, so a number of this size is not on its own a finding
(`shape/per_contrast.tsv`). The counts above were recomputed from the BAMs in this pass: 2, 4
(WT_noplasmid), 30, 21 (WT_pCAR1), 15, 11 (turA_noplasmid), 44, 73 (turA_pCAR1).

### What can and cannot be said about strand here

Two strand-blind tools were built for this, and they answer different questions.

**Shape, for tssM3 only** (`shape/SHAPE.md`). `r53` = log2(depth over the tssM3 5′ window /
over its 3′ kb), measured without using strand, tracks the true sense share over 28 groups from
9 stranded studies at Spearman +0.96, R² 0.90. Held out one whole study at a time it predicts at
mean |error| 0.052, RMSE 0.075. The four HNS arms land at 0.24–0.41 estimated sense share, so
roughly 60–75 % of tssM3 coverage there is antisense — **but the ±2 RMSE band is ±0.15, so the
four arms cannot be ordered against each other**, and tssM3 is the K3 gene that moves least in
every HNS contrast (+0.11 to +0.74). The statistic also saturates above about r53 = 0.2, and the
largest residual in the whole calibration is ALE galETKM_A6, truly 0.96 sense and predicted
0.71. It is usable over roughly 0.1–0.7.

**Level, for whole units** (`ceiling/CEILING.md`). In a stranded library the antisense part can
be measured on its own; the highest it reaches is a ceiling, and an unstranded sample above it
needs some sense component. The first version of this test was broken — see section 5,
correction 2. Rebuilt on one scale and with the ceiling taken only over samples where the set is
genuinely antisense-dominated, the HNS arms sit at these multiples of their ceilings:

| | K3 unit A | K3 unit B | K2 unit B |
|---|---|---|---|
| WT, no plasmid | 0.97 | 0.68 | 0.66 |
| ΔturA, no plasmid | 1.04 | 0.70 | 0.63 |
| WT + pCAR1 | **1.49** | **1.05** | 0.92 |
| ΔturA + pCAR1 | **1.82** | **1.83** | **1.37** |

So the test does fire, and it fires on the two plasmid-bearing arms — the same direction as the
DESeq2 result. **But it says less than it looks.** `all = sense + antisense` exceeding
`max(antisense)` implies only that *some* sense is present, never that the rise is mostly sense;
and in the stranded data 32 of 142 sample-set pairs whose measured sense share is below 0.5 also
clear their ceiling. The correlation between the margin above the ceiling and the measured sense
share is only Spearman +0.20. Leave-one-study-out rebuilding changes 0 of 256 verdicts, so it is
not circular — it is just weak. The usable statement is "antisense alone does not account for
the pCAR1 arms", not "the rise is sense".

### A correction to the T7 end test, and what it actually measures

The first version compared the HNS rate (1.6 % of fragments on both T7 ends) with a uniform
chance level (0.19 %) and concluded the window held "a different molecule". That null is wrong,
and against it the table argued the opposite of the text — 1.6 % is eight times 0.19 %. The
right null is the rate at which fragments that are *not* the antisense RNA land on those ends,
and the stranded libraries measure it: a −-strand fragment hits both ends **30.0 %** of the time
(n = 506), a +-strand fragment **1.1 %** (n = 531).

Two things about the rebuilt statistic, both new in this pass:

- **It solves for the ANTISENSE share of the window, not the T7-RNA share.** Against the minus
  share the stranded libraries give directly, the solve is off by a mean of 0.07 (max 0.21,
  n = 5) — the minus reference pool is itself a mixture of intact antisense RNA and other
  antisense. So it is an upper bound on how much of the window is T7's molecule.
- **HNS rests on 11 both-end hits in 705 fragments.** The point estimate is 0.02 with a 95 %
  interval of 0.00–0.05, against 0.33 (ALE), 0.49 (GSE281821, GSE149827) and 0.68 (GSE333645).
  Quote it as a bound: under about 5 %. The per-group table `shape/asrna_ends_per_group.tsv`
  should not be read at all — per group the same solve has RMSE 0.25 against the measured minus
  share and 5 of 21 rows are clipped at 0 or 1.

The conclusion stands: whatever fills that window in HNS is not mostly T7's RNA.

---

## 4. What this leaves of the internal-promoter idea

T9 ended with "a promoter above tssB3, on the B side" as the best-supported reading, resting on
tssB3 being the top responder in four contrasts. T10 changes that in a specific way.

- There are **two promoters, both inside the 326 bp gap**, and section 2 shows them directly:
  opposite coverage transitions about 150–290 bp apart, reproduced at K2's 274 bp gap in the
  same samples and at K3 in three independent studies. T9's "above tssB3" was the right side of
  the gap for unit B; it was not one promoter but a divergent pair.
- **Unit B's promoter is salt-inducible in the wild type** (GSE85475 and GSE322955), reaching
  the level the evolved lineage reaches. It is not a dead promoter waiting on a mutation.
- **Unit A's is the one that stays off.** Only A6 fires it, and A6 also lifts K1 and several
  unrelated loci, so what A6 tells us is that unit A *can* fire, not what normally fires it.
- The HNS contrasts point at the same gap but on a handful of fragments and with no strand, so
  they neither support nor contradict this.

This is still coverage. 5′-end mapping is what turns it into a measurement, and a salt time
course in a wild type is the cheapest experiment that would extend it.

---

## 5. Corrections to the first version of this file

1. **"The gap gains +6.19, more than either unit (+3.22, +2.79), so the activation acts at the
   intergenic region."** Wrong as an argument. That gain is strand-blind, and the window holds
   the 3′ end of one transcript and the 5′ end of the other; split by strand and in thirds it is
   +7.42 on minus in the left third and +6.65 on plus in the right third, with the middle third
   at +4.50. **The same-size window moved into either neighbour gains as much**: +6.14 for
   326 bp inside PP_2625/26 and +5.11 for 326 bp inside PP_2624, against +6.21 for the gap
   itself (recomputed here from the ALE BAMs, A6 against A5+A8, size-factor normalised). The
   comparison against DESeq2 unit medians was also not like-for-like, and it is partly a floor
   effect: in the sisters the gap sits at a normalised depth of 1.8 against 47.9 over unit A’s
   body. Replaced by the strand-resolved shape in section 2, which is the stronger evidence.
2. **"The HNS arms sit at 0.07–0.20 of their ceilings, so the test does not decide HNS."**
   Wrong. `rel_levels()` divided each matrix by *its own* median gene's RPKM, so the antisense
   ceiling was inflated 5.3–10.3× relative to the all-reads level it was being compared with.
   On one scale the arms sit at 0.63–1.83 and the two pCAR1 arms clear K3 unit B. The leak
   correction was mis-scaled the same way, and the ceiling itself was contaminated — for K3 and
   K2 unit B it came from ALE A6, where those units are 79–84 % *sense*. All three are fixed;
   the conclusion the fixed test supports is weaker than it looks, for the reason in section 3.
3. **"PP_2628 moves only +0.50, so this is not read-through."** The +0.50 is the unstranded
   figure and mixes in a real plus-strand gain over PP_2628. PP_2628's own sense log2FC is −0.41
   (padj 0.11), which makes the point more strongly, and the plus-strand gain is itself a finding
   (section 1, the mirror of T3).
4. **"No interaction term was fitted; at n = 2 per arm it is not resolvable."** Wrong — the
   saturated model has the same residual degrees of freedom. Fitted in section 3; it is a trend.
5. **Context columns were computed from the `-s 0` table for every study**, so L1's "+2.80 at
   the 99.9th percentile" was an unstranded number quoted inside a paragraph about sense reads.
   `controls.py` now uses the called strandedness and keeps the `-s 0` values in `context.tsv`'s
   `*_s0` columns. On sense the same statistic is +4.93, still the 99.9th percentile.
6. **K1 was absent from every table.** It is now a row in `per_unit.tsv`, `context.tsv`,
   `factorial.tsv` and the verdict table, because the objection it answers is the obvious one.
7. **"A6's QC is unremarkable."** Its alignment and rRNA are ordinary, but its top-10-gene share
   (18.1/20.6 %) is the lowest of all 14 ALE samples (the rest 21.1–29.1 %) — a consequence of a
   broader transcriptome, worth at most ~1.15× on other genes, not the 20–40× seen here.
8. **The T7 end test's statistic** was named and described as the asRNA share of the window; it
   is the antisense share, and HNS's value needs an interval. Section 3.

Two pipeline bugs were found by the same check and fixed: `count.sh` reused a count table when
only the BAM column names matched (a copy of `fc_s0.txt` named `fc_s2.txt` passed the guard — it
now compares featureCounts' own recorded command line), and `deseq2.py` accepted a sample listed
in both arms of a contrast without complaint (it now refuses).

## 6. What was not done

- **Only the log-phase 2×2 of PRJNA602340 was used.** 20 of its 28 runs are untouched: 14
  stationary-phase runs that replicate the whole design, 4 log-phase `turB` runs that would make
  a second, independent 2×2, and 4 `pmr` runs — pmr is pCAR1's own H-NS-family protein and is
  the only arm in the project that could separate "the plasmid's regulator" from "carrying a
  199 kb plasmid at all". That last one bears directly on section 3. See T11.
- **ΔturA is not a clean loss-of-H-NS state** — the paralogues respond to it — and that was not
  pursued.
- **The F-numbers in the ALE titles** (galETKM F85/F90/F92 against xylD F10/F11/F14) are
  unexplained in ENA's metadata. L4 makes this moot for the K3 question, but it still means L2
  and L3 compare lineages at different points of their evolution.
- **No DNA evidence, and none to be had from this BioProject.** Checked in this pass: ENA
  returns 14 runs for PRJNA655507, all `library_strategy=RNA-Seq`, and querying its 14
  BioSamples across all studies returns the same 14 runs and nothing else. So the variant that
  would explain A6 cannot be found in public data for these isolates; T12 needs either the
  authors' unpublished sequencing or new DNA from the strains, which the Sevilla lab does not
  hold. What RNA-seq alone could still add is a shared-regulator search (which other operons
  move with K2/K3 across the seven lineages); that costs nothing and is in T12 now.
- **Contamination of A6 by an unsequenced library cannot be excluded from these data alone.**
  The genes 40–50× *down* in A6 against both sisters argue strongly against it — added RNA
  cannot lower a gene — and the galETKM background markers are intact, but a run manifest for
  SRR12396337/38 would settle it.
- The ALE and HNS results are **not reconciled**: one says K2/K3 can be switched fully on, the
  other says a plasmid moves them a little in a library that cannot resolve strand. They are
  different questions and are not evidence for or against each other.

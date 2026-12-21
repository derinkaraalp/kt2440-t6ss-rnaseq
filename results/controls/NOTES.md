# T10 — reading the matched controls

What T9 left open: the "both K3 units up" pattern rested on two contrasts that could not carry
it. **ALE1** compared a galactose-evolved isolate with a wild type from a *different study*, so
carbon source, strain engineering, evolution and study all differed at once. **HNS1** compared
KT2440(pCAR1) ΔturA with a *plasmid-free* wild type, changing two variables together, in a
library that turned out to be unstranded.

Neither BioProject can give a perfect control, but both can give a much better one. The answers
come out opposite, so they are kept apart below.

Numbers below are from `per_unit.tsv`, `per_gene.tsv`, `context.tsv`, `factorial.tsv`,
`genotype.tsv`, `qc.tsv`, `shape/SHAPE.md`, `ceiling/CEILING.md` and
`ceiling/per_sample.tsv` in this directory, and from `../unit_ratio/per_contrast.tsv`.

---

## 1. ALE — the pattern survives, and it is larger than T9 could see

PRJNA655507 holds no wild type at all: all 14 runs are engineered, adaptively evolved isolates,
genotype `KT2440 galETKM` (lineages A5, A6, A8) or `KT2440 xylD` (A1–A4), two replicates each.
The cross-study control cannot be replaced. What the project does contain is **sister lineages
of the same engineered background, evolved and sequenced in the same batch** — which controls
everything ALE1 confounded except the evolution itself.

**L1 = A6 against its own sisters A5+A8.** On sense reads, every one of the 18 K3 genes is
significantly up (padj < 0.05), +3.18 to +6.85; unit A median +5.85 (3/3), unit B +4.80 (15/15).
K2 does the same (+4.76 unit A, +4.83 unit B, 11/12 genes). This is not a background effect, not
a batch effect and not a carbon-source effect: those are held constant.

It is also not a genome-wide drift. 23.0 % of genes are padj < 0.05 in L1, and K3's median
exceeds the median of the 25 genes on each side by **+2.80 — the 99.9th percentile** of the same
statistic computed for every contiguous 18-gene block in the genome (`context.tsv`). K2 is at
98.9.

**Only one lineage of seven does this.** Sense level of each unit as a multiple of that sample's
median gene (`ceiling/per_sample.tsv`):

| unit | A6 | the other six lineages |
|---|---|---|
| K3 unit A | 3.20, 3.49 | 0.18 – 0.30 |
| K3 unit B | 0.68, 0.79 | 0.023 – 0.036 |
| K2 unit A | 4.20, 4.48 | 0.23 – 0.33 |
| K2 unit B | 1.05, 1.20 | 0.045 – 0.061 |

The measured sense share moves with it: K3 unit B is 0.79–0.84 sense in A6 against 0.15–0.27 in
the other six, i.e. elsewhere the little signal there is, is mostly antisense, and in A6 it is
mostly real transcription. A6's QC is unremarkable next to its sisters (alignment 98.9/99.0 %,
rRNA 2.5/4.4 %, top-10-gene share 18.1/20.6 %, `qc.tsv`), so this is not a library artefact.

**Where in the locus it starts.** The 326 bp divergent gap between the two units
(3,000,996–3,001,321) gains **+6.19** in L1 — more than either unit it separates (+3.22 unit A,
+2.79 unit B; `shape/SHAPE.md`). PP_2628 moves only +0.50, so this is not read-through. That is
what an activation acting at the shared intergenic region looks like, and it is the first direct
measurement at the promoter region this whole line of work is about; T9 and T8 never measured
inside the gap.

**What it does not settle.** L1 is 2 samples against 4, one lineage. The two backgrounds are
also not matched for evolution time: the sample titles carry F-numbers, F85/F90/F92 for the
galETKM lineages against F10/F11/F14 for xylD, and ENA's metadata does not say what F counts, so
L2 and L3 (galETKM vs xylD) stay confounded and only L1 is clean. ENA's `source_name` field
increments per sample (KT2440, KT2442, … KT2454) and is not a strain name — the informative
field is `genotype`. Nothing here says *why* A6 switched K2/K3 on; a regulatory mutation
acquired during the evolution is the obvious guess and is not testable from RNA-seq alone.

---

## 2. HNS — the pattern does not survive, and the variable that carries it is the plasmid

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

Three things to read with it.

**H4 is not a fourth piece of evidence.** The 2×2 telescopes through WT_pCAR1, so H4 = H1 + H3
by construction; across 5,701 genes the two agree at Pearson 1.0000, median difference 0.026.
Its larger numbers are the two one-variable effects added.

**Fitted as the crossed design it is, the plasmid dominates.** Each pairwise contrast uses four
of the eight samples and leaves two residual degrees of freedom — PyDESeq2 warns about it in its
own log. `~turA + plasmid` over all eight gives each main effect five, and separates them
(`factorial.tsv`): plasmid main effect K3 unit A +1.48 (3/3 up, 95.5th genome percentile), unit B
+1.07 (11/15, 90.3rd); turA main effect unit A +0.72 (2/3, 91.1st), unit B +0.46 (3/15, 82.8th).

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

**One thing does point at the intergenic region here too.** The 326 bp gap gains +3.43 in H3 and
+4.14 in H4, far more than either unit (+0.63/+0.91 unit A, +0.71/+1.49 unit B), while PP_2628
*falls* (−0.43, −0.62). Whatever the plasmid does to K3 in this study acts at or through the
same gap, and it is not read-through. In H1 the unit B gain is flat across all five slices of
the unit (+0.80, +0.74, +0.74, +0.84, +0.74), which is what a promoter-level change looks like
and not what decay from a convergent neighbour looks like.

### What can and cannot be said about strand here

Two strand-blind tools were built for this, and they answer different questions.

**Shape, for tssM3 only** (`shape/SHAPE.md`). `r53` = log2(depth over the tssM3 5′ window /
over its 3′ kb), measured without using strand, tracks the true sense share over 28 groups from
9 stranded studies at Spearman +0.96, R² 0.90. Held out one whole study at a time it predicts at
mean |error| 0.052, RMSE 0.075. The four HNS arms land at 0.24–0.41 estimated sense share, so
roughly 60–75 % of tssM3 coverage there is antisense — **but the ±2 RMSE band is ±0.15, so the
four arms cannot be ordered against each other**, and tssM3 is the K3 gene that moves least in
every HNS contrast (+0.11 to +0.74). The statistic also saturates: above about r53 = 0.2 it
carries no information, and the largest residual in the whole calibration is ALE galETKM_A6,
truly 0.96 sense and predicted 0.71. It is usable over roughly 0.1–0.7.

**Level, for whole units** (`ceiling/CEILING.md`). In a stranded library the antisense part can
be measured on its own; the highest it ever reaches across 64 stranded samples is the ceiling. An
unstranded sample clearing that ceiling would need a sense component. On stranded data the rule
is clean — of the sample-set pairs that clear their ceiling, the lowest measured sense share is
0.85 (median 0.97). **It does not decide HNS**: every HNS arm sits at 0.07–0.20 of its ceiling.
K3 unit B in HNS is 0.13–0.34 of a median gene, against an antisense-only ceiling of 1.91. So
the unit B rise in H1/H4 is a rise from a very low base, well inside what antisense alone
produces elsewhere, and nothing in these data forces a sense interpretation of it.

### A correction to the T7 end test as first published

The first version of the fragment-end test compared the HNS rate (1.6 % of fragments on both T7
ends) with a uniform chance level (0.19 %) and concluded the window held "a different molecule".
That null is wrong, and against it the table argued the opposite of the text — 1.6 % is eight
times 0.19 %. The right null is the rate at which fragments that are *not* the antisense RNA
land on those ends, i.e. tssM3 mRNA passing through, and the stranded libraries measure it:
a −-strand fragment hits both ends **30.0 %** of the time (n = 506), a +-strand fragment **1.1 %**
(n = 531). Solving that two-component mixture, the T7 RNA is **about 2 % of what fills the window
in HNS**, against 33 % in ALE, 49 % in GSE281821 and GSE149827, and 68 % in GSE333645
(`shape/SHAPE.md`). The conclusion stands; the statistic behind it did not.

---

## 3. What this leaves of the internal-promoter idea

T9 ended with "a promoter above tssB3, on the B side" as the best-supported reading, resting on
tssB3 being the top responder in four contrasts. T10 changes the picture in two ways.

- The one clean, matched, strand-aware contrast in the whole task (**ALE L1**) lifts *both*
  units together and lifts the **326 bp divergent gap between them more than either**
  (+6.19 against +3.22 and +2.79). A single promoter above tssB3 does not explain unit A rising
  by +5.85 at the same time. Two divergent promoters in the shared gap do.
- The HNS contrasts point at the same gap (+3.43, +4.14) but cannot say on which strand, and K3
  there is not distinguishable from its own neighbourhood.

So the gap is now the thing to look at, and both units' promoters are the natural reading. This
is still inferred from coverage: it needs 5′-end mapping (RACE, dRNA-seq or Cappable-seq) to
become a measurement.

## 4. What was not done

- **Only the log-phase 2×2 of PRJNA602340 was used.** 20 of its 28 runs are untouched: 14
  stationary-phase runs that replicate the whole design, 4 log-phase `turB` runs that would make
  a second, independent 2×2, and 4 `pmr` runs — pmr is pCAR1's own H-NS-family protein and is
  the only arm in the project that could separate "the plasmid's regulator" from "carrying a
  199 kb plasmid at all". That last one bears directly on the result above.
- **No interaction term was fitted.** At n = 2 per arm it is not resolvable; the additive main
  effects are reported instead. H1 against H2 shows the turA effect on unit B is much larger with
  the plasmid than without, but that difference is not formally tested here.
- **ΔturA is not a clean loss-of-H-NS state** — the paralogues respond to it — and that was not
  pursued.
- **L2 and L3 stay confounded** (evolution time, see above); only L1 is a matched control.
- The ALE and HNS results are **not reconciled**: one says K2/K3 can be switched fully on, the
  other says a plasmid moves them a little in a library that cannot resolve strand. They are
  different questions and are not evidence for or against each other.

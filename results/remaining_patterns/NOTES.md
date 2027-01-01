# T9 — the other two K3 patterns under strand-aware counting (2026-12-17)

Question: of the three K3 patterns in João's unstranded package, "tssM3 only" turned out not to
be tssM3 mRNA (T2, T3). Do the other two survive when the strand is respected?

Pipeline as in T1/T2 on 19 newly downloaded samples. Tables: `SUMMARY.md`, `per_gene.tsv`
(all 18 K3 genes, all 15 K2 genes, PP_2628), `per_unit.tsv`, `qc.tsv`, `de/`.
Script: `pipeline/remaining_patterns.py`.

## Short answer
**The sense signal is real — but the two patterns are not what their labels say.** Unlike
"tssM3 only", nothing here collapses when antisense reads are removed; the sense-only log2FC is
usually as large as or larger than the unstranded one. What strand-aware counting changes is the
*shape* of the patterns:

- **tssB3 (PP_2624) is the one robust result.** It is significantly up on sense reads in all
  three NaCl contrasts and in ALE1, with a low antisense share (3.0–12.2 %), and it is the most
  responsive K3 gene in every contrast but one.
- **"unit B only" does not hold as a unit in two of its three contrasts.** At 7 min (P012) only
  2 of 18 K3 genes move; in GSE322955 (P031) only 3 of 18.
- **"unit B only" is wrong in the other direction at 60 min (P011)**: all 18 K3 genes are up,
  unit A included — and K2, which is pseudogenised, rises just as much.
- **"both units up" (ALE1) is numerically clean but confounded**, and there too K2 rises as much
  as K3.
- **One of the five contrasts (HNS1) cannot be tested at all.**

## Strandedness, and two things that had to be handled
| study | call | note |
|---|---|---|
| ALE | −s 2 | frac_s2 0.951–0.952; alignment 98.93–99.03 % |
| GSE322955 | −s 2 | frac_s2 0.964–0.984; alignment 95.32–98.98 % |
| GSE85475 | −s 2 | 8 of 9 samples; alignment 89.26–98.94 % for those eight |
| HNS_protein | **−s 0 (unstranded)** | frac_s2 0.500–0.501 in all four samples |

- **HNS1 cannot be tested.** HNS_protein is unstranded, so sense and antisense cannot be
  separated: its "both units up" pattern can be neither confirmed nor refuted from this dataset.
  The task anticipated this case. It matters, because HNS1 was one of the two supports for the
  internal-promoter reading. It is also exactly the contrast where the confusion would bite
  hardest: PP_2628's baseMean there is 10,291 against tssM3's 3,691, and in every stranded study
  K3 unit B runs 25–94 % antisense.
- **SRX2012748 fails on a second, independent axis.** The task already flagged it as a bad run
  (45.77 % alignment for João, 48.05 % for the owner); ours is **48.07 %**. On top of that it is
  the only one of the nine GSE85475 samples with no strand preference (frac_s2 0.476 against
  0.958–0.984 for the rest). It was left out of the strandedness consensus (`STRAND_EXCLUDE`, a
  new option recorded in the commit) and each GSE85475 contrast was run both with and without it.

  *(**Corrected 2027-01-01. The second axis does not exist, and this paragraph originally ended
  "a contaminated or degraded library rather than a KT2440 RNA-seq sample" — which is wrong and
  is the harshest thing this repository says about any public sample.** `docs/T13_prereg.md`
  §307-314 established that the 0.476 was an rRNA artefact of calling strandedness on all
  assigned reads: on protein-coding genes the same library reads 0.963, i.e. reverse-stranded
  like the other twenty. So its strand behaviour is normal and its only real defect is the
  ~48 % alignment rate — one axis, not two. The pipeline also never actually excluded it from
  counting, so the note described something that was not happening. Keeping it moves the
  WT_control_0min tssB3 level from 0.0379 to 0.0375. Left in place rather than deleted because
  an earlier mail to João may have carried the superseded description.)* **Excluding it changes little**: for
  tssB3, sense log2FC +5.99 vs +5.96 (P011) and +4.86 vs +4.87 (P012); the largest move is the
  P012 unit A median, +0.06 → +0.44 (neither significant). It is still inside the GSE85475
  control group in the `results/unit_ratio/` and `results/t7_signals/` cross-checks.

## Per contrast
Counts below are genes significantly up on sense reads (padj < 0.05) out of the genes DESeq2
could test; K3 unit A is PP_2625–2627 (3 genes), unit B PP_2610–2624 (15 genes).

| contrast | unit A | unit B | what it actually is |
|---|---|---|---|
| P011 GSE85475 NaCl 60 min | 3/3 | 15/15 | whole K3 locus up — and K2 too |
| P012 GSE85475 NaCl 7 min | 0/3 | 2/11 | tssB3 and PP_2611 only |
| P031 GSE322955 NaCl | 1/3 | 2/13 | tssB3, tssC3, tssM3 only |
| ALE1 Galactose A6 | 3/3 | 15/15 | whole K3 locus up — and K2 too; confounded |
| HNS1 ΔturA | — | — | untestable (unstranded) |

**tssB3, the one consistent gene.**

| contrast | tssB3 unstranded | tssB3 sense | padj sense | sense reads | antisense % | João |
|---|---|---|---|---|---|---|
| P011 | +5.16 | **+5.99** | 6.6e-26 | 465 | 4.3 | +2.79 |
| P012 | +4.26 | **+4.86** | 6.0e-16 | 194 | 4.4 | +2.19 |
| P031 | +3.50 | **+6.29** | 4.1e-04 | 65 | 12.2 | +2.18 |
| ALE1 | +4.78 | **+4.92** | 8.2e-40 | 779 | 3.0 | +3.94 |

Two independent studies for the NaCl case. P031's +6.29 is the least secure of the four: 65 sense
reads in a 2 v 2 design, against 0 and 1 read in the two controls.

**P012 (7 min) — not a unit.** Only tssB3 (+4.87) and PP_2611 (+3.90) are significant; the unit B
median over the 11 testable genes is +0.38, and unit A does not move (tssA3 +0.06 p = 0.96,
tssM3 −0.19 p = 0.57). Normalised sense counts for tssB3 go 2/3/2 → 53/63/82 while its immediate
operon neighbour tssC3 does not move (0/6/3 → 3/4/3). This is the sharpest single observation in T9: a 504 bp gene
up ~25× with the next gene inward flat, in a contrast where only 8.7 % of genes move more than
twofold. PP_2611 sits at the far end of unit B, so the two do not form a gradient.

**P031 (GSE322955 NaCl) — not a unit either, but with polarity.** tssB3 +6.29, then its neighbour
tssC3 +2.39, then nothing (unit B median +0.66; hcp3 +0.66 ns, tke5 −0.03 ns). Unit A does not
respond at the gap (vasI3 +0.48 ns, tssA3 +1.11 ns), but **tssM3 rises on sense reads** (+1.32,
padj 1.5e-04) — and this one is not read-through: in `results/GSE322955/checks/` the plus-strand depth over the
tssM3 5′ half goes 9.2/8.6 → 26.2/26.3, while tssM3_last100 does not rise consistently
(2.20/1.85 → 5.03/1.91) and the minus-strand PP_2628 profile rises only ~1.2× over its body and
~1.5× over its last 100 bp. A 5′-half rise with a flat 3′ end is the opposite of the read-through
signature.

**P011 (60 min) — a locus-wide, in fact genome-wide shift.** All 18 K3 genes are up on sense
reads; the peak is **tssE3 +7.03**, not tssB3 (+5.99); unit A is up too (vasI3 +3.13, tssA3 +2.79,
tssM3 +0.88). K2 rises as much (unit A median +3.25, unit B +3.41, 15/15 genes up). 48.4 % of all
5,673 tested genes move more than twofold (1,424 up, 1,149 down). A 0 min vs 60 min design is a
growth-phase contrast as much as a salt contrast, and the 0 min baseline is shared with P012
rather than paired. So "K3 is induced by NaCl at 60 min" cannot be separated from "the whole
transcriptome has moved".

**ALE1 — both units up, but confounded and not K3-specific.** Unit A median +5.24 (3/3), unit B
+4.14 (15/15), tssM3 +3.50 on 11,890 sense reads at 7.4 % antisense. But the condition
(galactose-evolved isolate, `results/ALE/`) and the control (WT glucose M9,
`results/GSE149827/`) come from different studies and differ in carbon source and strain as well;
37.0 % of genes move more than twofold, and **K2 rises as much as K3** (unit A +4.24, unit B
+4.54) although K2 is pseudogenised. Library character also differs by an order of magnitude
between the two batches (K3 unit B antisense 18.6 % in ALE against 66.0 % in GSE149827). "K3 is
transcribed in that isolate" is safe; the ~5-log2 effect size is not.

## Why these behave differently from "tssM3 only"
PP_2628, whose read-through produced the tssM3-only pattern (T3), does not rise in any testable
contrast **on sense reads**: P011 −0.65 (padj 0.004), P012 −1.00 (4e-06), P031 +0.33 (ns),
ALE1 +0.02 (ns). With PP_2628 flat or falling there is no read-through inflation here.

ALE1 shows the mirror of the T3 effect and is worth stating rather than hiding: at −s 0 PP_2628
looks up (+0.96, padj 8.8e-08) with 36.9 % antisense, and its *antisense* log2FC is +4.19
(padj 3.5e-30). That is plus-strand spill from the strongly induced unit A into PP_2628's
footprint — the same confusion as T3, running the other way.

## hcp2 / hcp3 at MAPQ ≥ 10
Required by the brief, and it changes one number. Retained sense reads are 21–56 % at MAPQ ≥ 10.
hcp3 survives filtering everywhere (P011 +3.39 → +3.74; ALE1 +3.38 → +3.12, both padj < 1e-10).
**hcp2 does not, in P011**: +2.64 on all sense reads → **+0.91, padj 0.17** at MAPQ ≥ 10, i.e. the
apparent hcp2 rise at 60 min is mostly multi-mapped hcp3 reads. In ALE1 both survive
(hcp2 +3.25 → +3.09, padj < 1e-10), so there K2's hcp2 really does rise.

## Cross-checks
- **Unit ratio** (`results/unit_ratio/`, 9 stranded studies; HNS_protein skipped, unstranded).
  K3 ratio delta, condition minus control, unstranded → sense: P011 −2.35 → −3.59, P012 −0.97 →
  −1.68 (unit B rises more than unit A, and more clearly on sense reads), ALE1 +1.07 → +0.23
  (the two units rise together). **P031 goes the other way**: +0.36 → +0.26, unit A up relative
  to unit B, which is the tssM3 rise. No sign flips among the four new contrasts.
  **These four also correct a T8 conclusion.** T8 reported that the unstranded-vs-sense shift runs
  against PP_2628 (Spearman −0.75 over the 7 contrasts then on record). All four new contrasts
  have PP_2628 flat or falling and still shift, two of them a long way, so over all 11 the
  correlation is Spearman −0.05 / Pearson −0.42. PP_2628 read-through is not the only source of
  the bias; the antisense background over unit B contributes on its own. What survives is the
  direction: in 11 of the 13 K3 contrasts an unstranded ratio overstates "unit A up".
  `results/unit_ratio/NOTES.md` has been corrected.
- **Read-through** (ALE and GSE322955; HNS_protein is paired-end too but unstranded): the T3
  signature is present — fragments crossing the PP_2628 stop per fragment inside PP_2628
  0.105–0.196, gap depth 0.77–0.93 × the PP_2628 3′ end. That crossing ratio runs somewhat higher
  than the 0.086–0.121 seen in T3, so read-through is a constant feature of this locus; it simply
  does not scale up in these contrasts.
- **T7 signals** (`results/t7_signals/`, 9 stranded datasets): the ~200 nt antisense RNA inside
  tssM3 is present in all three new studies (group-mean body/flank ratio 1.18–5.73). The sense
  read stack at 3,005,146 is absent: group-mean stack ratios 0.94–2.67, and the one value above 2
  (GSE85475 NaCl 7 min, 2.67) rests on a normalised depth of 5.2 reads, against 91.7 and 92.2 in
  GSE287362's two solid-surface groups. The stack remains specific to GSE287362.

## What this leaves of the internal-promoter idea at PP_2624/PP_2625
The **divergent** version — one intergenic region firing both units — is now poorly supported.
The **B-side** version — a promoter just upstream of tssB3 — gains support.

- Of the two contrasts that supported the divergent reading, **one is untestable** (HNS1,
  unstranded) and **one is confounded** (ALE1, cross-study, and not K3-specific: K2 rises as
  much).
- In the two contrasts where only part of the locus moves (P012, P031), **only the B side
  responds**; unit A is flat at the gap in both. That is the opposite of what a shared divergent
  promoter predicts.
- What those two contrasts do show is a start at tssB3: it is the most induced gene in both, in
  P031 with its neighbour tssC3 following at lower level and the rest flat, in P012 with tssC3
  flat. Transcription beginning between PP_2624 and PP_2625 is the simplest explanation.
- P011 and ALE1 carry no information on this: there the whole locus — both K3 units and K2 —
  moves together.
- **No direct evidence is available from these files.** The coverage checks in
  `results/*/checks/readthrough_coverage.tsv` start at 3,002,000, about 680 bp past the
  PP_2624/PP_2625 gap (PP_2624 ends 3,000,995; PP_2625 starts 3,001,322). Nothing in T9 maps
  5′ ends or coverage over 3,000,900–3,001,400. A direct test needs 5′-end mapping (RACE, dRNA-seq
  or Cappable-seq) across that gap, or a stranded dataset with a clean same-study control for a
  "both units" condition.

## Caveats
- **Magnitudes vs João.** Mostly larger than his, as expected (his log2FC is a TPM ratio with a +1
  pseudocount and a genome-median shift, which compresses fold changes at low expression; ours is
  DESeq2 on counts). But not always: P012 tssA3 +0.06 against his +0.75, P012 vasI3 +0.51 against
  +0.88, P031 tke5 −0.03 against +0.50. **P031 tke5 flips sign** on sense reads. Directions agree
  for the genes that are significant, not for every gene.
- ALE1 is cross-study and confounded in three ways at once.
- HNS1 is untestable here, not negative.
- GSE322955 is 2 v 2; GSE85475 is 3 v 3 (or 3 v 2 without the bad control).
- Some low-count genes get a log2FC but no padj from DESeq2's independent filtering, so they
  count towards a unit median without carrying significance: vasI3 in P012 is one (+0.51 on
  25 sense reads). Unit A medians are over three genes throughout; unit B over 11–15 of 15.
- **Coverage-level verification exists only for ALE, GSE322955, GSE149827, GSE281821 and
  GSE333645.** There is no `checks/` directory for GSE85475 or HNS_protein, so P011, P012 and
  HNS1 rest on counts alone.

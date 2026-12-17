# T9 — the other two K3 patterns under strand-aware counting (2026-12-17)

Question: of the three K3 patterns in João's unstranded package, "tssM3 only" turned out not to
be tssM3 mRNA (T2, T3). Do the other two survive when the strand is respected?

Pipeline as in T1/T2 on 19 newly downloaded samples. Tables: `SUMMARY.md`, `per_gene.tsv`,
`per_unit.tsv`, `qc.tsv`, `de/`. Script: `pipeline/remaining_patterns.py`.

## Short answer
**Yes — unlike "tssM3 only", both patterns are real sense transcription.** In nearly every case
the sense-only log2FC is as large as or larger than the unstranded one, so the unstranded count
was understating these, not inventing them. One of the five contrasts could not be tested at all.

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
  internal-promoter reading.
- **SRX2012748 fails on a second, independent axis.** The task already flagged it as a bad run
  (45.77 % alignment for João, 48.05 % for the owner); ours is **48.07 %**. On top of that it is
  the only one of the nine GSE85475 samples with no strand preference (frac_s2 0.476 against
  0.958–0.984 for the rest). Half its reads do not align and the half that do carry no strand
  signal — a contaminated or degraded library rather than a KT2440 RNA-seq sample. It was left
  out of the strandedness consensus (`STRAND_EXCLUDE`, a new option recorded in the commit) and
  each GSE85475 contrast was run both with and without it. **Excluding it changes nothing**: for
  tssB3, sense log2FC +5.99 vs +5.96 (P011) and +4.86 vs +4.87 (P012).

## Per contrast
**"unit B only" — the NaCl contrasts.** The pattern holds, and it is sharper on sense reads.

| contrast | tssB3 unstranded | tssB3 sense | antisense % | João |
|---|---|---|---|---|
| P011 GSE85475 NaCl 60 min | +5.16 | **+5.99** | 4.3 | +2.79 |
| P012 GSE85475 NaCl 7 min | +4.26 | **+4.86** | 4.4 | +2.19 |
| P031 GSE322955 NaCl | +3.50 | **+6.29** | 12.2 | +2.18 |

All three are padj < 0.001 on sense reads, in two independent studies. tssB3 (PP_2624) is the
peak of the pattern, as João had it. At 7 min the rise is confined to tssB3 (unit B median only
+0.38); by 60 min the whole of unit B has followed (median +5.18) and unit A has moved too
(+2.79). So the NaCl response looks like it starts at tssB3 and spreads, rather than being a
unit-wide switch from the start.

**"both units up" — ALE1.** Both units rise, unambiguously on sense reads: vasI3 +5.24 (0.5 %
antisense), tssA3 +5.59 (1.4 %), tssM3 +3.50 (7.4 %), tssB3 +4.92 (3.0 %), hcp3 +3.38, tke5
+2.70. This is the only contrast in the whole project so far where **tssM3 sense itself rises** —
in T2 it was flat in every stranded contrast. But ALE1 is the confounded one: the condition
(galactose-evolved isolate, `results/ALE/`) and the control (WT glucose M9, `results/GSE149827/`)
come from different studies and differ in carbon source and strain as well. Taken at face value
it says K3 is genuinely transcribed in that isolate; it cannot say which of the three differences
is responsible.

## Why these behave differently from "tssM3 only"
PP_2628 is flat or falling in all four testable contrasts — P011 −0.85, P012 −1.04, P031 +0.16,
ALE1 +0.02 on sense reads. The tssM3-only pattern was produced by PP_2628 read-through (T3);
with PP_2628 not rising, there is no such inflation here, and what the unstranded count saw was
mostly real.

## Cross-checks
- **Unit ratio** (`results/unit_ratio/`, now 10 studies). The ratio moves the way the pattern
  labels predict: for the NaCl contrasts the K3 unit A/B ratio falls on sense reads (−1.68 at
  7 min, −3.59 at 60 min), i.e. unit B rises more than unit A; for ALE1 it is nearly unchanged
  (+0.23), i.e. the two units rise together. No sign flips among the new contrasts.
- **Read-through** (ALE and GSE322955, the two new paired-end studies): the T3 signature is
  present at the usual level — fragments crossing the PP_2628 stop per fragment inside PP_2628
  0.105–0.196, gap depth 0.77–0.93 × the PP_2628 3′ end. So read-through is a constant feature of
  this locus; it simply does not scale up in these contrasts.
- **T7 signals** (`results/t7_signals/`, now 9 stranded datasets): the ~200 nt antisense RNA
  inside tssM3 is present in all three new studies (body/flank ratio 1.18–5.74). The sense read
  stack at 3,005,146 is absent (0.94–2.67), so it remains specific to GSE287362.

## What this leaves of the internal-promoter idea at PP_2624/PP_2625
Weaker than it looked, but not refuted.
- Of the two contrasts that supported it, **one is untestable** (HNS1, unstranded) and **one is
  confounded** (ALE1, cross-study).
- The NaCl contrasts argue against a promoter that drives both units together: there unit B rises
  far more than unit A, and at 7 min the rise is essentially tssB3 alone.
- ALE1 does show both units up in sense, which is what an internal promoter would give — but a
  general induction of the whole K3 locus in that isolate would give the same picture.
- A direct test would need a stranded dataset with a clean, same-study control for the "both
  units" condition, or 5′-end mapping across PP_2624/PP_2625.

## Caveats
- Magnitudes are consistently larger than João's. Expected: his log2FC is a TPM ratio with a +1
  pseudocount and a genome-median shift, which compresses fold changes at low expression; ours is
  DESeq2 on counts. Directions agree throughout.
- ALE1 is cross-study and confounded in three ways at once.
- HNS1 is untestable here, not negative.
- GSE322955 is 2 v 2; GSE85475 is 3 v 3 (or 3 v 2 without the bad control).
- Some low-count genes get a log2FC but no padj from DESeq2's independent filtering, so they
  count towards a unit median without carrying significance: vasI3 in P012 is one (+0.51 on
  25 sense reads). Unit A medians are over three genes throughout; unit B over 11-15 of 15.

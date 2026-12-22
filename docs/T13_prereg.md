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

Eight non-osmotic stress arms are about to arrive: imipenem 7 and 60 min, H2O2 7 and 60 min
(GSE85475), and Cu, Zn, DPD (iron chelation), nitrogen-free M9, M9 without trace elements and
ceftazidime (GSE322955). Two further arms are medium changes rather than stresses: mixed carbon
and CAMHB (rich medium).

- **CONFIRMED osmotic-specific** — both NaCl arms meet the rule and every non-osmotic stress
  arm stays below 0.15 (the top of the null band).
- **FALSIFIED as osmotic-specific** — any one non-osmotic stress arm meets the rule.
- **GENERAL stress response** — three or more of the eight do.
- **MEDIUM / OSMOLARITY, not stress** — CAMHB reaches >= 0.30 while H2O2, Cu, Zn and DPD all
  stay below 0.15. This one has to be named now because the single non-osmotic group already
  above the null band is GSE214391's **LB control at 0.290** — a rich medium with no stressor,
  and LB carries roughly 170 mM NaCl. An osmolarity dose-response explains that reading as
  naturally as "general stress" does.

If the result is mixed — say one arm meets rule 1 but not rules 2-3 — it is reported as mixed.
No arm will be reclassified after the fact.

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

- Two time points cannot locate a peak. We will be able to say the gap-proximal signal is
  already maximal at 7 min and the body fills in by 60 min; not whether it declines after that,
  and not transcription rate versus message stability.
- GSE85475 has **no 60-min unchallenged control**, so "60 min of salt" is confounded with
  "60 more minutes of culture". The imipenem and H2O2 60-min arms are the only available
  stand-in, and that is one more reason they matter.
- The NaCl concentration of each medium has not been read from the papers; the osmolarity
  reading of LB rests on general knowledge, not on this project's data. It will be looked up
  before the verdict is written.
- GSE322955's NaCl arm has no stated time point, so it cannot be matched to 7 or 60 min.
- Nothing here is a transcription start site. Coverage transitions are not TSSs, and
  GSE85475 is single-end, so positions carry a read length (~92 bp) of slack.

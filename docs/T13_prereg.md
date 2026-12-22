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

   This changes a number already reported: the GSE322955 NaCl arm scored tssB3 level 0.477
   against **0.009** in M9_glucose-with-trace-elements. Against the correct control it will be a
   different ratio, and whatever it turns out to be is what the pre-registration now means.

# Wet-lab request: a salt time course, 5′ mapping, and a toluene shock

**For:** the Sevilla bench (via João)
**From:** the KT2440 T6SS reanalysis, `derinkaraalp/kt2440-t6ss-rnaseq`
**Date:** 2026-12-25

Every number below is from a file in this repository, with its path. Nothing is quoted from a
paper we have not recounted ourselves.

---

## 1. The one-paragraph version

Public RNA-seq shows the K3 unit B promoter firing hard and specifically under salt — but only
at **two** time points, 7 and 60 minutes, which say qualitatively different things. At 7 minutes
only the first genes of the operon are up. At 60 minutes the whole T6SS locus is up, K1
included, so the late point cannot be read as a unit B promoter effect at all. Everything in
between is unmeasured, and an ENA sweep on 2026-12-22 found no third independent osmotic study
of KT2440 to fill it. **We are asking for a six-point time course under salt, stranded, plus 5′
end mapping on the same RNA, and an acute toluene arm alongside it.** Roughly 20 libraries.

---

## 2. What the public data already establishes

K3 unit B's promoter is **osmotic-specific**, confirmed against a pre-registered rule
(`docs/T13_prereg.md`, scored in `results/stress_panel/NOTES.md`). Sixteen arms from two
independent laboratories: three osmotic arms fire, eleven non-osmotic stresses do not —
H₂O₂, imipenem, copper, zinc, iron starvation, nitrogen starvation, ceftazidime, rich medium
and others, all sitting at tssB3 levels 0.007–0.152 against an induction cut of 0.30.

In the cleanest arm — 3 % NaCl, 7 minutes, `results/stress_panel/de/de_S01.tsv` — **tssB3 is
the second most up-regulated gene in the entire transcriptome**, +4.865 log2, rank 2 of 5,615,
padj 6×10⁻¹⁶.

---

## 3. The gap, and why it is the interesting part

This is the table that drives the request (`results/stress_panel/per_arm.tsv`, levels are reads
per kb over the set, divided by that sample's median detected gene):

| | tssB3 (PP_2624) | proximal PP_2623–24 | distal PP_2610–22 | unit A PP_2625–26 | K1 PP_3088–3110 |
|---|---|---|---|---|---|
| **S01** 3 % NaCl, 7 min | **27.8×** | 12.6× | **1.9×** | 0.96× | 0.98× |
| **S11** 0.35 M NaCl, 30 min *(other lab)* | **22.7×** | 5.3× | **1.2×** | 2.0× | 0.90× |
| **S02** 3 % NaCl, 60 min | 52.2× | 54.7× | **19.7×** | 5.2× | **6.6×** |

Read the bold column. **At 7 and 30 minutes the promoter-proximal end of unit B is up 13–28×
while the distal two-thirds of the same operon has barely moved** (1.2–1.9×). By 60 minutes the
distal genes are up 19.7× — but so is K1, 6.6×, and K1 is a different cluster with its own
promoter. So the late point cannot separate "unit B finished transcribing" from "the whole T6SS
locus came up for some other reason".

**Two readings fit everything we have, and they are not the same biology:**

- **(a) An elongation wave.** The promoter fires at once; RNA polymerase takes time to run the
  ~13 kb to the distal genes; the 60-minute distal signal is the same transcript arriving.
- **(b) A short, prematurely terminated transcript.** The promoter makes a stable proximal RNA
  that *stops* — attenuation, a terminator, or processing — and the distal rise at 60 minutes
  comes from something else entirely, plausibly whatever also lifts K1 6.6×.

Under (a) the K3 unit B operon is being expressed as an operon and might make a functional
system. Under (b) salt induces a short RNA over the first gene or two and the rest of the
operon stays off, which would be a regulatory curiosity rather than a system being switched on.
**No arrangement of the public data decides between them**, because there is no time point
between 7 and 60 minutes at which K1 is still flat.

---

## 4. Arm 1 — the salt time course

**Design.** KT2440, the medium the lab normally uses, grown to OD₆₀₀ ≈ 0.5, then NaCl added to
3 % (≈ 513 mM, matching GSE85475). Harvest at **0, 5, 10, 20, 40, 60 min**. Three biological
replicates. **Stranded libraries** (see §7). 18 libraries.

**What it settles.** Plot the per-gene level along unit B at each time point, promoter-proximal
to distal, against K1 on the same axes:

- **(a) elongation** → the distal genes rise progressively at 10–20–40 min, *while K1 is still
  flat*. The rise travels down the operon.
- **(b) short transcript** → the proximal signal is up by 5 min and stays confined; the distal
  genes do not move until K1 does, and then both move together.

The 0-minute sample matters as much as the rest: GSE85475's only control was taken at time 0
before compound addition and shared across all three of its treatments, so culture age and
handling are not separable there. A matched vehicle control at each time point would be better
still if the extra six libraries are affordable; if not, time 0 plus a 60-minute no-salt control
is the minimum that distinguishes salt from simply getting older.

**One prediction worth recording in advance.** If (a) holds, the time at which a gene rises
should increase roughly linearly with its distance from the promoter. At ~40 nt/s that is about
5 minutes end to end for 13 kb, so an elongation wave should be *finished* well before 20
minutes. If the distal genes instead come up at 40–60 minutes, that is too slow for elongation
and argues for (b) plus a separate late effect — which would be the more interesting result.

---

## 5. Arm 2 — 5′ end mapping, on the same RNA

**Why.** We can locate the transcript's 5′ end to about ten bases but cannot say what it *is*.
Two independent methods on the public data agree:

- Counting 5′ ends of sense reads directly from the BAMs: the three NaCl 7-minute replicates
  put their most common 5′ end at **3,001,100** (14, 14 and 19 reads), in a cluster spanning
  3,001,096–3,001,105. The time-0 control has a single read in that whole kilobase.
- Per-base coverage turnover (`pipeline/gap_promoter.py`): **3,001,084** (NaCl 7 min),
  **3,001,044** (NaCl 60 min), **3,001,074** (0.35 M NaCl, the other lab).

That is ~100 bp inside the 326 bp intergenic gap (3,000,996–3,001,321), upstream of tssB3's
start at 3,000,995, reproducible across replicates, laboratories and methods.

**But a coverage transition is not a transcription start site.** A processing site — an
endonuclease cut in a longer transcript — looks identical in RNA-seq. The distinction matters
directly for §3: a processing site would favour reading (b).

**What to run.** Anything that separates primary 5′ ends (5′-triphosphate) from processed ones
(5′-monophosphate): **dRNA-seq** (±TEX), **Cappable-seq**, or **5′ RACE** with and without TAP.
5′ RACE on the 7-minute and 20-minute samples alone would answer it at the lowest cost, since
we already know within ten bases where to put the primers.

**A second target on the same RNA, if it is cheap to add.** T7 found a distinct ~185–225 nt
antisense RNA inside tssM3, at 3,005,230–3,005,455, present in all six stranded datasets we
have, with reproducible ends (5′ at 3,005,438 and 3,005,451–456; 3′ at 3,005,229–233 and
3,005,270–273) and independent of the convergent gene PP_2628. We could not tell a transcript
from a processing product there either, and the same experiment answers both.

---

## 6. Arm 3 — an acute toluene shock

**Why.** T13's panel threw up one arm that fired without being osmotic: GSE322955's
"mixed carbon source", which the submitters' protocol reveals to be succinate + fructose +
**toluene**, 2 g/L each. tssB3 reached level 1.467, the same order as the salt arms.

T14 asked whether this is a solvent response and concluded **not** — the toluene efflux pump
operon ttgABC (PP_1384–1386, annotated "toluene efflux RND transporter") does not move, mean
log2FC **+0.183** (`results/solvent/NOTES.md`). But that negative is bounded by how the
experiment was done, in the submitters' own words:

- The toluene arm is in the **growth** protocol — cells were *grown through* toluene from
  inoculation and harvested at mid-log, OD₆₀₀ ≈ 0.5.
- The salt arm is in the **treatment** protocol — a 30-minute shock on an established culture.

So T14 tested whether a culture at steady state in toluene is *still* mounting a solvent
response, not whether toluene provokes one on contact. An acute response that had resolved by
harvest is invisible there, and the two arms are not compared at the same exposure geometry.
Independently, only 3.2 % of genes are significant in the toluene arm against 18.7 % in the
7-minute salt arm, so whatever state those cells were in, it was a mild one.

**Design.** Same time points as Arm 1 — **0, 5, 10, 20, 40, 60 min** — toluene added to an
established culture at OD₆₀₀ ≈ 0.5, matching the salt arm's geometry exactly. Two biological
replicates would do here; this arm is a question, not a claim. 12 libraries, or 6 if only
0/10/60 are run.

**Dose: below 0.5 g/L.** Toluene's aqueous solubility is about 0.5 g/L, so the published 2 g/L
is roughly four times saturation — the cells were exposed to an undefined mixture of dissolved
toluene and a separate phase, and the effective dose is unknown. Dosing at, say, 0.2 g/L in a
sealed vessel keeps the exposure defined and reproducible. **Please seal the vessels**: toluene
is volatile, and in shaken flasks a nominal dose falls quickly.

**What it settles.** Whether K3 unit B answers toluene on contact, which is the one reading
T14's rules could not reach. If it does, the promoter responds to more than osmolarity and
"osmotic-specific" needs narrowing to "osmotic plus at least one solvent". If it does not, the
grow-through signal was something about sustained growth on that carbon mixture, not an acute
chemical response.

---

## 7. Practical points

- **Stranded libraries are essential, not a preference.** K3 unit B is antisense-dominated in
  most unstranded data we have, and the whole T6SS question in this project has turned on it
  more than once. dUTP / Illumina Stranded Total RNA is what the public datasets we trust used
  (reverse-stranded, RF).
- **rRNA depletion, not poly(A) selection**, as for any bacterial total RNA.
- **Depth.** The public libraries are 5–7 M read pairs and were enough: 62 raw tssB3 reads at
  7 minutes against 3 in the control. 10 M pairs per library would give comfortable margin on
  the distal genes, which are the weak signal here.
- **Stop transcription at harvest** — RNAprotect, or phenol/ethanol directly into the culture.
  A 5-minute time point is meaningless if the pellet spends five minutes warming up.
- **What to send back.** Raw FASTQ plus a sample sheet naming time, treatment and replicate. We
  run the same pipeline on it as on everything else in this repository
  (`pipeline/run_all.sh`), so the new data is scored exactly like the public data it is meant
  to extend.

---

## 8. If only one thing can be run

**The salt time course, with the intermediate points.** 0, 10, 20, 40 minutes, stranded, three
replicates — 12 libraries — resolves the elongation-versus-short-transcript question, which is
the one that changes what we think K3 unit B *is*. The 5′ mapping and the toluene arm are both
worth doing and neither changes that interpretation on its own.

---

## 9. What none of this would settle

- **Protein.** Every statement in this project is about transcription. Nothing here shows a
  Hcp3 or VgrG3 protein is made, let alone a working secretion system. A western blot or a
  secretion assay on the same cultures would be worth more than any additional RNA-seq.
- **Whether K3 ever does anything.** K3 is reported silent and non-functional under laboratory
  conditions. Finding its promoter responds to salt does not contradict that; a promoter can
  fire on an operon whose product is never assembled.
- **The evolved lineage.** `galETKM_A6` from the ALE study reaches a higher unit B level
  (1.5641) than any salt arm here, with no osmotic challenge at all, and carries a missense in
  mvaT (`results/algu/REGULON.md`). That is a separate thread and this experiment does not
  touch it — though if any of these cultures could be plated and evolved, that is the cheapest
  route to a second A6-like isolate we know of.

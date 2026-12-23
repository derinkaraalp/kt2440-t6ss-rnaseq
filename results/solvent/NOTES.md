# T14 — is the toluene induction of K3 unit B a solvent response?

Short answer: **no, and the reason is cleaner than expected.** The arm mounted no solvent
response at all, and neither did the salt arms, so unit B is not sitting downstream of a
membrane-stress signal shared between them. T13's osmotic-specific verdict is not threatened by
this arm. What the arm *is* appears to be a carbon-source shift.

Rules, thresholds and the verdict table were fixed in `docs/T14_prereg.md` before any efflux,
solvent or membrane number was read. Scored by `pipeline/solvent_panel.py`; outputs in this
directory. A four-lens adversarial pass then tried to break the reading; sixteen of its findings
survived their own skeptics and are folded in below, including two outright errors of mine.

## Where this came from

T13 scored sixteen stress arms and found the K3 unit B promoter firing under osmotic stress and
under none of eleven other stresses. One arm did not fit. GSE322955's "mixed carbon" arm (S18)
reached level 0.1522 — half the 0.30 induction cut, so scored *not induced* — but it had the
largest fold-change margin in the panel and it fired the same gap promoter at the same base,
3,001,084.

The condition turned out to be succinate + fructose + **toluene**, 2 g/L each.

**That motivating headline needs a caveat it did not have.** S18's tssB3 log2FC of +4.44 carries
lfcSE 1.600, DESeq2 assigned it no padj, and its control group holds **0 and 1** sense reads.
GSE322955 has two unchallenged glucose groups, and T13 correctly matched each arm to the one of
the same trace-element status — but that leaves S18 measured against a near-empty baseline.
Refitting both carbon-ish arms against both baselines with the pipeline's unchanged parameters
(`control_swap.tsv`):

| contrast | tssB3 log2FC | lfcSE | padj | rank |
|---|---|---|---|---|
| mixed carbon vs M9 glucose (as scored) | +4.485 | 1.467 | 0.054 | **2** of 5,707 |
| mixed carbon vs M9 glucose woTE | +2.661 | 0.734 | **0.00095** | 94 |
| nitrogen-source shift vs M9 glucose | +3.847 | 1.514 | none | 18 |
| nitrogen-source shift vs woTE | +2.023 | 0.825 | 0.030 | 276 |

So "rank 2 in the panel" holds only against the one-read baseline; against the other it is rank
94 — but *more* significant, padj 0.00095. The induction is real and better established than the
headline suggested; the headline's size was inflated by a near-empty control. The arm is also
not cleanly separable from the nitrogen-source arm, which behaves the same way under the same
swap.

## The rules, and what they returned

| rule | what it asks | result |
|---|---|---|
| A | does the toluene arm mount a solvent efflux response? | **does not fire** — ttgABC mean log2FC +0.183 |
| B | do the salt arms mount the same response? | **fires in 0 of 3** |
| C | does unit B track the efflux regulon across libraries? | **borderline, does not fire** |
| D | is a carbon shift alone enough to induce unit B? | **does not fire** |

Verdict assigned in code: *not a solvent response — the toluene arm is something else again.*

### Rule A — the toluene arm mounted no solvent response

ttgABC is the operon whose annotated product names this pump the toluene efflux pump:
PP_1386 (ttgA, "toluene efflux RND transporter periplasmic adaptor subunit TtgA"), PP_1385
(ttgB) and PP_1384 (the OprM-family outer membrane subunit). In the toluene arm the three move
+0.100, +0.170 and +0.280, every lower 95 % bound below zero and **padj 0.998 for all three**.
The wider set of 34 chromosomal RND efflux genes, enumerated from the GFF at run time, has a
mean of −0.110 with no member over the cut. (That regex-built set contains ttgA and ttgB but not
PP_1384, whose product names no RND subunit — the two sets overlap in two genes of three rather
than nesting.)

**This is not a failure to detect.** Every ttgABC subunit is detected in all 95 stranded
libraries with no zero anywhere; the minimum raw count across the whole set is 21 reads for
PP_1386, 32 for PP_1385 and 32 for PP_1384. The operon is expressed everywhere and the assay
sees it. It simply did not move.

### Rule B — and neither did the salt arms

This is the rule that settles T13's question. If unit B sat downstream of a membrane-stress
signal of which salt and solvent were both instances, the salt arms would have to mount the
response the toluene arm mounts.

| arm | ttgABC mean log2FC | per subunit | subunit padj |
|---|---|---|---|
| S01 NaCl 7 min | **−0.680** | −0.791, −0.701, −0.548 | 5e-4, 5e-4, 0.026 |
| S02 NaCl 60 min | **−0.870** | −0.974, −0.704, −0.932 | <1e-4, 2e-4, <1e-4 |
| S11 0.35 M NaCl | +0.800 | +0.711, +0.994, +0.694 | 0.022, 6e-4, 0.037 |

In GSE85475 the pump goes *down* under salt, significantly so. In GSE322955 it rises — and that
rise is statistically supported in all three subunits; it fails the pre-registered cut on
**size** (1.74×, against a 2× cut), not on significance. So the honest statement is not that the
salt arms are flat: it is that the two labs disagree in sign, and neither reaches the magnitude
the toluene arm would need to share a signal with them.

The salt arms do mount a membrane response, just a different one: **clsB** (PP_3264, cardiolipin
synthase) is **+7.155** at 60 min salt and +2.714 in the GSE322955 salt arm, against −0.076 in
the toluene arm. Cardiolipin accumulation is a known osmotic membrane adaptation. So the two
conditions do not share a membrane signature; they have different ones.

### Rule C — borderline, unstable, and reported as both

Spearman rho between tssB3's level and ttgABC's level across 95 stranded libraries is **0.384**,
against the pre-registered null's 95th percentile of 0.272. It clears that null and not the
absolute cut of 0.4; the rule needed both, so it does not fire. Two things must be said about
that number rather than left implied:

- **It is a range, not a point.** Leave-one-study-out gives **0.322 to 0.508** (lowest dropping
  ALE, highest dropping GSE85475, where it would fire). At MAPQ ≥ 10 it is 0.41 and would fire.
  Drop the salt libraries and it is 0.35 against its own null's 0.36 — failing even the relative
  test. Pearson on the raw levels gives **0.038**. The rule's outcome is one draw from that
  spread.
- **The pre-registered null is the wrong size.** It draws one gene per draw while the statistic
  is a mean of three, so it is too wide and its percentile flatters the result. The committed
  99.25th percentile becomes **98.65** against a size-matched null of three-gene means and
  **98.79** against the whole band of 1,659 genes, which needs no seed at all. The conclusion is
  unchanged — rho is above chance and below the cut — but the headline percentile was generous.

### Rule D — a carbon shift does not induce unit B, and the fold change does not say otherwise

GSE118554's citrate-against-glucose contrast carries no solvent. tssB3's level in citrate is
**0.076** against the 0.30 cut, on 16 sense reads — exactly T13's floor — so the rule does not
fire.

Its log2FC is +2.552, and that number must not be read as evidence on its own: lfcSE 1.579,
baseMean 2.02, 95 % CI **[−0.54, +5.65]** spanning zero, p = 0.106, and DESeq2 assigned no padj.
The contrast itself is well powered (1,813 genes at padj < 0.05), so the missing padj is
independent filtering on a baseMean of 2, not a weak experiment. The raw counts are glucose
0/0/1 against citrate 3/5/8. An earlier draft of this file said "a carbon-source change does
move the gene substantially"; that over-read a non-significant point estimate and has been
withdrawn.

**Rule D was also not blind, and the pre-registration mis-describes it.** The prereg says the
carbon control would come from "a new DESeq2 run on GSE118554"; no such run was made — the table
has been on disk since T2 (commit `47efd3c`, 2026-12-02), and both of rule D's printed levels,
0.076 and 0.0183, were already committed in `results/controls/ceiling/per_sample.tsv` on
2026-12-22, the day before the prereg was written. Corrected in `docs/T14_prereg.md`.

## The exposure geometries are not matched, and that bounds rule A

From the submitters' own protocol fields, verbatim:

- The mixed-carbon arm is in the **growth** protocol: *"Cultures were harvested at mid-log phase
  (OD₆₀₀ ≈ 0.5) … for the following conditions: growth in M9 glucose media (with and without
  trace element solution), CAMHB media, mixed carbon source (succinate, fructose, and toluene
  treatment) …"*. The cells were **grown through** the toluene from inoculation, not shocked
  with it.
- The salt arm is in the **treatment** protocol: *"cultures were grown to OD₆₀₀ ≈ 0.5 before
  addition of the corresponding supplement … followed by incubation for an additional 30 min"*.

So rule A tests whether a culture at steady state in toluene is still mounting a solvent
response at mid-log — not whether toluene provokes one on contact. An acute response that had
resolved by harvest would be invisible here. And rules A and B are therefore not compared at the
same exposure geometry: S18 is grow-through, S11 is a 30-minute shock. Neither T14's rules nor
this write-up can close that gap with the data on disk.

The chaperone regulon gives a weak independent check and finds nothing: dnaK −0.137, dnaJ
−0.039, grpE +0.067, clpB +0.129, htpG −0.125, all padj 0.998, and the 26 chaperone-annotated
genes have a median of −0.019. Whatever stress the cells were under at harvest, it did not
include a heat-shock-like response.

## What the toluene arm actually is

A negative rule deserves to be read for what it is, so the arm was characterised rather than
only scored (`arm_character.tsv`).

| arm | genes tested | padj<0.05 | \|log2FC\|>1 | ribosomal median |
|---|---|---|---|---|
| S18 toluene | 4,627 | **3.2 %** | 289 | +0.159 |
| S01 NaCl 7 min | 5,165 | 18.7 % | 486 | −0.178 |
| S02 NaCl 60 min | 5,659 | 62.8 % | 2,747 | +0.454 |
| S11 0.35 M NaCl | 5,388 | 36.9 % | 1,788 | +0.700 |

The toluene arm is the quietest of the four by a wide margin, and its ribosomal proteins are
flat, so growth rate did not change much either. Its largest movers are not stress genes:

- **PP_0793 ptsP** (+3.31), **PP_0794 pfkB** 1-phosphofructokinase (+3.25), **PP_0795** PTS
  fructose-like transporter subunit IIB (+3.22) — **one operon**, immediately adjacent on the
  plus strand (909,493–915,032), so this is a single signal and should be counted once, not
  three times. Its divergent neighbour PP_0792 *cra*, the catabolite repressor/activator, does
  not move (+0.175, padj 1.0).
- After collapsing it, the arm's two largest individual movers are PP_5453 (hypothetical,
  +4.68) and tssB3 itself (+4.44), with the fructose PTS operon third.

**The succinate half of the reading did not survive.** An earlier draft offered PP_1188, a
"dicarboxylate/amino acid:cation symporter" (+2.65), as evidence the cells were eating the
succinate. That is a family-level annotation, its neighbours PP_1186/PP_1187 do not move with it
here (+0.82/+0.47, against +7.11/+7.42 under 60-minute salt), and it responds more strongly to
salt than to this arm. The genome's actual annotated C4-dicarboxylate transporter, **DctA =
PP_2255**, does not move at all (−0.199, padj 1.0), and succinate catabolism is flat: succinate
dehydrogenase PP_4190–4193 at +0.29/+0.42/+0.54/+0.51 and succinyl-CoA ligase PP_4185/4186 at
−0.21/−0.18, none significant. So the fructose leg stands and the succinate leg does not.

Two annotation facts still support reading the arm as a nutrient shift rather than a solvent
challenge. The KT2440 chromosome carries **no toluene catabolic route** — no *tod*, *tmo* or
*xyl* gene, no toluene mono- or dioxygenase — and the only product naming toluene is the efflux
pump itself; KT2440 is the pWW0-cured derivative of mt-2. And the submitters' own record calls
the arm *"mixed carbon source (succinate, fructose, and toluene treatment)"* — so they, too,
counted toluene as a carbon source, which for this strain it cannot be. At 2 g/L it is roughly
four times toluene's aqueous solubility, and it is volatile, so how much the cells actually met
is not recoverable from these files.

## A membrane-stress arm was in the panel all along

Independent of ttgABC: GSE85475's series record describes its three conditions as *"Osmotic
stress (NaCl), oxidative stress (H2O2) and membrane (IP-imipenem) stress"*. The submitters
themselves classed imipenem as a membrane stress — and the imipenem arms are among T13's
cleanest negatives, level 0.0101 and 0.0100 with exact Poisson 95 % upper bounds of 0.0365 and
0.0557 against the 0.30 cut.

So an envelope-targeting antibiotic, applied in the same study, the same medium and at the same
two time points as the salt that induces unit B 28–52×, leaves it flat. That weakens the
membrane-stress reading without relying on the efflux readout at all. (Imipenem is a β-lactam
acting on penicillin-binding proteins and cell-wall synthesis; "membrane" is the submitters'
word, not a claim about its mechanism.)

## The salt dose is on record after all, and the ordering is consistent

An earlier draft of this file said GSE85475 records no NaCl concentration. **That was wrong.**
Its treatment protocol reads *"the following compound concentrations were used: 3 % NaCl,
0.05 mM H2O2 and 0.1 μg/mL of imipenem"* — 30 g/L ÷ 58.44 = **about 513 mM** — and
`docs/T13_prereg.md` already quoted it. The two studies can therefore be placed on a dose axis,
and the ordering is consistent with dose dependence rather than against it:

| arm | dose | time | tssB3 level |
|---|---|---|---|
| GSE322955 | 0.35 M | 30 min | 0.4766 |
| GSE85475 | ~513 mM | 7 min | 1.0440 |
| GSE85475 | ~513 mM | 60 min | 1.9588 |

The 0.35 M arm sits at 30 minutes, between the higher dose's two time points, and below both.
This is three points from two labs, not a dose-response experiment, but it does not contradict
one.

## The signal is the promoter-proximal end, not the whole operon

Computed from `results/stress_panel/de/de_S18.tsv` and its siblings:

| arm | K3 unit B median | K3 unit A | K2 unit B | K1 |
|---|---|---|---|---|
| S18 toluene | **+0.13** (range −0.25 … +4.44) | −0.28 | +0.41 | +0.74 |
| S01 NaCl 7 min | +0.38 (−3.64 … +4.86) | +0.06 | +0.77 | −0.19 |
| S11 0.35 M NaCl | +0.69 | +1.34 | −0.01 | +0.49 |

In every arm tssB3 is an outlier within its own operon, which is what T13's polarity index
already said: the promoter fires and transcription is strongly polar. K1 also moves in the
toluene arm (median +0.74) — but it moves at least as coherently under salt (S11 mean +0.46, 11
genes at padj < 0.05), so this is not a feature that distinguishes the toluene arm.

## Checks that held

- **T13's trace-element matching is correct.** Every GSE322955 arm was scored against a control
  of the same trace-element status: the salt and H2O2 arms carry no trace elements and were
  matched to the trace-element-free glucose control, the copper, zinc and mixed-carbon arms
  carry them and were matched to the full control. The three unmatched pairs — iron starvation,
  the trace-element arm itself, and CAMHB — are unmatched because the difference *is* the
  condition, or because no matched control exists for a different medium.
- **The gap transition reproduces.** S18's K3 minus-strand turn is at base 3,001,084, the same
  base as GSE85475's 7-minute salt arm, and its two treated libraries agree with each other
  (18 and 25 reads, levels 0.139 and 0.166).

## What this does not show, and what is unresolved

- **"Not a solvent response" is a statement about the transcriptome at harvest, not about
  toluene.** The cells may have met little toluene, met it and not answered, or answered and
  finished answering before mid-log. These files cannot separate those.
- **The pre-registration has a hole.** Its verdict table distinguished H_membrane from
  H_two_inputs only if rule A fired. Rule A did not, so the table returns "not a solvent
  response" and does not formally choose between them. Rule B's result is what carries the
  weight here, and it points away from a shared membrane signal — but that is an argument from
  the evidence, not something the pre-registered table licenses.
- **Unit B is not flat outside osmotic stress, and one condition is far over the cut.** The
  evolved **ALE GalactoseA6** lineage sits at level **1.5641** on 751 sense reads — 5.2× the
  induction cut, second only to the 60-minute salt arm — with no osmotic or solvent challenge at
  all. Rule D's citrate-against-glucose pair cannot speak to it. Below the cut, several
  conditions raise unit B several-fold over M9 glucose: the amino-acid-fed nitrogen-source shift
  at 0.1246, the mixed-carbon arm at 0.1522. "Osmotic-specific" describes which *challenges*
  cross the cut in T13's panel; it does not describe a gene that is silent everywhere else, and
  a mutation can clearly reach the same level without any challenge.
- **"Nitrogen-free M9" is not nitrogen starvation.** Its record is `medium: M9 media without
  NH4Cl` plus eighteen amino acids (0.05 g/L, all but cysteine and methionine) — a
  nitrogen-*source* shift, and another change of nutrient composition.
- **The LB-against-CAMHB difference cannot be settled here.** LB (0.2897, the value T13's cut
  was calibrated on) is 5.8× CAMHB (0.0499); both are rich media and standard LB carries far
  more NaCl. But GSE214391 has no within-study osmotic contrast and no GEO record in this repo,
  and the NAGGN osmoprotectant operon (PP_1748–1750) cannot arbitrate: it rises only 2.9× in LB
  over CAMHB — and only 2.9× in the genuine 513 mM 7-minute salt shock itself, so at this
  sensitivity it cannot tell early osmotic stress from anything else. A growth-state reading
  fits as well as an osmotic one.
- GSE322955 has n = 2 per group.
- None of this says the protein is made or the system functions. It is transcription of one
  operon.

## Files

- `PANEL.md` — the scored rules, the per-subunit detail, and every condition on disk.
- `per_arm.tsv` — rules A and B, per arm and per subunit, with lower 95 % bounds and padj.
- `per_library.tsv` — tssB3, ttgABC, ttgR and the membrane genes in all 95 stranded libraries.
- `condition_gradient.tsv` — every group of every stranded study on one scale.
- `arm_character.tsv` — how much of each arm's transcriptome moved, and its largest movers.
- `control_swap.tsv` — both carbon-ish arms refitted against both of GSE322955's glucose groups.
- `efflux.png` — ttgABC against tssB3 per library, and the four arms side by side.
- `docs/T14_prereg.md` — the rules, fixed before the numbers were read.

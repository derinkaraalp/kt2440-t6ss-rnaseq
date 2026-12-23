# T14 pre-registration - is the toluene induction of K3 unit B a solvent response?

Written 2026-12-23, before any of the discriminating numbers below were computed. What is
already known is listed under "What was already measured"; what is being asked is new.

## The question

T13 established that the K3 unit B promoter fires under osmotic stress and under none of
eleven other stresses (`results/stress_panel/NOTES.md`). One arm did not fit either box: the
GSE322955 "mixed carbon" arm (S18) reached level 0.1522 - half the induction cut, so scored
"not induced" - but passed the fold-change rules with the largest rule-3 margin in the panel
(+3.191, rank 2 of 5605), and fired the same gap promoter at the same base, 3,001,084.
CORRECTION, added after the fact: that rank is baseline-contingent and the fold change is
not significant. lfcSE is 1.600 with no padj assigned, and the control group holds 0 and 1
sense reads. Refitted against GSE322955's other unchallenged glucose group the same arm is
+2.661 (lfcSE 0.734, padj 0.00095) at rank 94. See results/solvent/control_swap.tsv.

The submitters' record (`config/geo/GSE322955_protocol.txt`) gives that condition as
"succinate (2g/L), fructose(2g/L), **toluene** (2g/L)".

So there are three readings, and this task decides between them:

- **H_membrane** - unit B answers to membrane or envelope stress, of which high salt and
  toluene are two instances. "Osmotic-specific" would then be the wrong name for it.
- **H_two_inputs** - unit B answers to osmotic stress, and toluene is a separate, weaker input
  to the same promoter. T13's verdict stands as written.
- **H_carbon** - the arm differs from its control in carbon source as well as in toluene
  (succinate + fructose against glucose), so the rise may be a carbon-shift effect and have
  nothing to do with solvents.

## What was already measured

CORRECTION, added after this pre-registration was written and its rules scored: rule D was not
blind. Its two printed levels, citrate 0.076 and glucose 0.0183, were already committed in
`results/controls/ceiling/per_sample.tsv` on 2026-12-22 - the day before this file - and the
GSE118554 DESeq2 table supplying its log2FC dates from T2 on 2026-12-02. The list below
declares the count tables of all ten studies, from which those levels are derivable, but it
does not name that committed intermediate, and it should have. Rules A, B and C were blind:
no efflux, solvent or membrane number had been read when they were fixed.

- Everything in `results/stress_panel/` - all 16 T13 arms, their levels, DESeq2 tables and gap
  measurements. S18's tssB3 numbers are quoted above and are not re-litigated here.
- The count tables of all ten studies on disk, and the levels in
  `results/stress_panel/per_sample.tsv` for the two panel studies.
- **Not yet looked at: the expression of any efflux, solvent or membrane gene in any arm.**
  That is what this pre-registration is about. No ttg, cti, cfa or RND number has been read.

## The gene sets, resolved from data/reference/annotation.gff (not from memory)

**Core solvent efflux - the discriminator.** The ttgABC operon, minus strand, reading
PP_1386 -> PP_1384:

| locus | name | product as annotated |
|---|---|---|
| PP_1386 | ttgA | toluene efflux RND transporter periplasmic adaptor subunit TtgA |
| PP_1385 | ttgB | multidrug efflux RND transporter permease subunit TtgB |
| PP_1384 | - | AdeC/AdeK/OprM family multidrug efflux complex outer membrane factor |
| PP_1387 | ttgR | efflux transport transcriptional regulator TtgR (plus strand, divergent) |

ttgR is reported beside the operon but is not part of it: it is the local repressor, and a
repressor's own transcript need not rise when its operon is de-repressed.

**Membrane adaptation.** PP_2376 (fatty acid cis/trans isomerase, Cti - the canonical solvent
adaptation enzyme of this organism), PP_5365 (cfaB, C17 cyclopropane fatty acid synthase),
PP_5364 (cls) and PP_3264 (clsB, cardiolipin synthases).

**Wider efflux.** The 34 chromosomal genes whose annotated product names an RND efflux
transporter permease or periplasmic adaptor subunit, enumerated by
`pipeline/solvent_panel.py` from the GFF at run time rather than listed here, so the set
cannot drift from the annotation.

**A fact from the annotation that bears on H_carbon.** The KT2440 chromosome carries **no
toluene catabolic route**: no tod, tmo or xyl gene, and no toluene mono- or dioxygenase of any
kind. The only gene whose product names toluene at all is the efflux pump ttgA. KT2440 is the
pWW0-cured derivative of mt-2, so this is expected. Toluene at 2 g/L is therefore not a carbon
source for this strain whatever the sample sheet calls it, and it is roughly four times its
own aqueous solubility, so the exposure is saturating. The carbon shift in that arm is
succinate + fructose against glucose; the toluene is a challenge laid on top.

## The statistics

The same level statistic as T13 (`pipeline/antisense_ceiling.py::ref_scale`): a gene's RPKM
divided by its own sample's median detected gene RPKM, both from the `-s 0` matrix. Fold
changes come from the DESeq2 tables already in `results/stress_panel/de/`, and for the carbon
control from the GSE118554 DESeq2 table. CORRECTION, added after the fact: no new run was
made and none was needed - that table has been on disk since T2 (commit 47efd3c,
2026-12-02). See the correction under "What was already measured".

A gene set's log2FC is the mean over its members that DESeq2 estimated; a set is only called
if at least two members carry an estimate.

## The rules, fixed now

**Rule A - does the toluene arm mount a solvent response at all?**
ttgABC's mean log2FC in S18 > **1.0**, with at least two of the three subunits individually
above 1.0 and each of those with a lower 95 % bound above 0.

**Rule B - do the salt arms mount the same response?**
The same test applied to S01 (NaCl 7 min), S02 (NaCl 60 min) and S11 (0.35 M NaCl).

**Rule C - does unit B track the efflux regulon across libraries?**
Spearman rho between tssB3's level and ttgABC's level across every stranded library on disk
(the `-s 2` and `-s 1` studies; HNS_protein is `-s 0` and is excluded). The null is the
distribution of rho between tssB3 and 400 genes drawn to match ttgABC's own mean level within
a factor of two, seed 2026. Rule C fires if the observed rho is above the **95th percentile**
of that null **and** above 0.4 in absolute terms.

**Rule D - the carbon control.**
GSE118554 is citrate against glucose as sole carbon source, stranded, with no solvent. Rule D
fires if tssB3's level in the citrate group reaches the T13 induction cut of **0.30**, which
would make a carbon shift sufficient on its own.

Rule 1 of T13 still applies throughout: no level claim fires on fewer than 16 summed sense
reads in the group.

## The verdicts, assigned in code before the numbers are seen

| if | verdict |
|---|---|
| A fires, B fires in at least 2 of 3 salt arms, C fires | **H_membrane** - unit B answers to membrane stress; T13's name is wrong |
| A fires, B flat in at least 2 of 3 salt arms | **H_two_inputs** - toluene is a separate input; T13 stands |
| D fires | **H_carbon** - the arm's rise is a carbon-shift effect |
| A does not fire | **not a solvent response** - the arm is something else again |
| anything else | **mixed** - reported arm by arm, with no reclassification after the fact |

If more than one verdict's condition is met, they are reported in the order of this table and
the conflict is stated rather than resolved by choosing.

## What this cannot settle

- No arm here is toluene without the carbon shift, or the carbon shift without toluene. Rule D
  tests the carbon leg in a different study, with a different carbon pair (citrate against
  glucose, not succinate + fructose against glucose), which is weaker than a matched control.
- n = 2 in GSE322955, as throughout T13.
- Correlation across libraries from ten studies carries every batch difference between them;
  rule C's null is matched on expression level, not on study, so it controls for abundance but
  not for batch.
- Nothing here measures protein, assembly or function.

# T11 pre-registration — does pCAR1 raise K3 through its own silencer, or through its mass?

Written 2026-12-25, **before any of the 20 runs was downloaded**. The eight log-phase runs of
PRJNA602340 that T10 already processed are the only data from this study seen so far.

## The question T10 and T12 end on

Carrying the 199 kb plasmid pCAR1 raises K3 unit B by **+1.07 log2, 12 of 15 genes significant**
(`results/controls/de/de_HNS_protein_plasmid_main.tsv`), and that effect is larger than the
turA deletion's. T12 could not say what the plasmid does, and it matters, because the lineage
the whole project is about (galETKM_A6) carries no plasmid: if the plasmid works through
something A6 cannot have, the knockout's relevance to A6 weakens.

Two mechanisms predict the same sign and are separated by one arm this study already contains:

- **M1, the regulator.** pCAR1 encodes **Pmr**, its own MvaT/H-NS-family protein. Pmr is
  reported to form heteromers with the host's TurA/TurB. Sequestering host silencer into
  plasmid-protein heteromers would de-repress host AT-rich loci, K3 among them. Under M1 the
  effect is carried by one gene.
- **M2, the mass.** 199 kb of foreign AT-rich DNA presents a large number of new binding sites
  and titrates the host silencers by sheer quantity. Under M2 the effect is carried by the
  replicon, and no single gene deletion touches it.

## The decisive contrast

**Δpmr(pCAR1) vs WT(pCAR1), log phase, n = 2 vs 2.** Both arms carry the plasmid; only pmr
differs. T10's plasmid effect on K3 unit B is +1.07, so:

| rule | reading |
|---|---|
| unit B median **≤ −0.50** AND beats both controls below | **M1**: Pmr carries at least half of the plasmid effect |
| unit B median **> −0.30** AND fails the background control | **M2**: the effect is not Pmr's to carry |
| anything in between, or controls disagree | unresolved; say so |

Controls, as fixed by T12 and applied to every arm:
1. **Background.** The share of genes significant in the same direction within unit B's own
   baseMean band in that contrast. `significant` must beat it on a binomial tail at p < 0.05.
2. **K1 (PP_3088-PP_3110).** The functional cluster A6 does not switch on, as the internal
   control for T6SS-wide drift. Unit B must separate from K1 (Mann-Whitney p < 0.05).
3. **Antisense ceiling.** The study is unstranded. Each arm's K3 unit B level is reported
   against `results/controls/ceiling/` (both the 95th percentile and the strict maximum). An
   arm below the ceiling cannot measure sense transcription of this unit and no conclusion is
   drawn from it, however its p-value reads.

## The second test, which is independent

**ΔturB vs WT, in both backgrounds, log phase.** TurB is a second host MvaT-family paralogue.
T12 found that deleting turA makes three other family members surge, and could not say whether
K3's de-repression is turA-specific or a property of the family. If ΔturB also raises unit B
(positive median, beating both controls), the family reading gains; if only turA does, it does
not.

**turB's locus tag is NOT taken from the literature.** It is identified from these counts: the
MvaT-family gene (PP_0017, PP_1366, PP_2947, PP_3693, PP_3765) that falls to near zero in the
ΔturB arms and is normal elsewhere. If no family gene does, the arms are not what the metadata
says and nothing is concluded from them.

## The third, which is replication not discovery

The 14 stationary-phase runs repeat the whole design in a different growth phase. They are
**not** used to decide M1 vs M2 — that is the log-phase contrast above, matched to T10's own
log-phase measurement. They are reported as a separate section: does the same arm give the same
sign in stationary phase?

## Stated in advance, because they limit what any answer is worth

- **The pmr deletion cannot be confirmed from our counts.** pmr is pCAR1's own gene and our
  reference is the chromosome only (`grep -c 'gene=pmr' data/reference/annotation.gff` = 0), so
  unlike turA and turB, whose deletions T10 and this task verify in the counts, pmr's deletion
  is taken on the submitters' word. If the arm is mislabelled, M1 and M2 cannot be told apart.
- **n = 2 per arm**, and the two are replicate cultures, not independent constructions.
- **Unstranded**, hence control 3.
- M1 and M2 are not exclusive. A result consistent with M2 does not exclude a smaller Pmr
  contribution; a result consistent with M1 does not exclude the mass also mattering.
- The 2×2 that this adds is **not** a clean factorial: there is no Δpmr-without-plasmid arm,
  because pmr only exists on the plasmid.

---

## Addendum, 2026-12-25, before the counts existed

Found while validating the scoring code against T10's committed tables, with no T11 count yet
written. **The rule above is not changed** — it is pre-registered and stands as written. This
records a miscalibration in how it was derived, so the result is read with it in view.

The decisive rule was set at "recovers at least half of T10's +1.07". But **+1.07 is the
plasmid MAIN EFFECT of T10's factorial fit** (`de_HNS_protein_plasmid_main.tsv`), pooling all
four groups of the 2×2. P1 is a simple two-group contrast, and T10's simple-contrast analogue
is H3 — plasmid alone, turA intact — which gives **+0.689**, re-derived here with T11's own
`contrast_row` on T10's committed table.

So the pre-registered −0.50 is a **stricter** bar than "half the plasmid effect" measured
like for like, which would be −0.345. Both readings are reported:

- **−0.50**, as pre-registered, against the factorial main effect.
- **−0.345**, half of the simple-contrast effect P1 is actually commensurate with.

A result between those two is M1 on the like-for-like reading and unresolved on the
pre-registered one, and will be reported as exactly that rather than as whichever is tidier.
To make the first comparison possible in this matrix at all, T11 also fits the same factorial
as T10 — `~turA + plasmid` over the four log-phase 2×2 groups — so a like-for-like main effect
exists here too.

---

## Second addendum, 2026-12-25, still before any T11 count existed

An exploratory check on T10's committed tables alone, recorded here so the expectation is
fixed before P1 is computed rather than after. **It is not part of the pre-registered rule and
does not change it.**

Under M1 the cell carrying pCAR1 experiences a functional TurA deficit. This dataset already
shows what such a deficit looks like, because it contains the turA deletion: three other
MvaT-family paralogues rise sharply (PP_2947 +1.16/+2.41, PP_3693 +0.80/+2.57, PP_3765
+1.06/+1.73, every one significant in both turA arms).

**Carrying the plasmid produces none of that.** PP_2947 +0.29, PP_3693 +0.16, PP_3765 −0.33,
all padj > 0.3, and turA itself does not move (+0.16, padj 0.585). Genome-wide, the plasmid's
log2FC barely tracks either turA deletion (Pearson +0.003 and +0.083) while the two turA
deletions track each other at +0.330.

**So the prior going into P1 favours M2**, and the result should be read in that light: an M2
reading is the expected one and carries less weight; an M1 reading would contradict this check
and needs the stronger scrutiny of the two.

**Why this is not decisive, stated now rather than as an excuse later.** Sequestration is
post-translational. Pmr binding TurA protein need not change turA mRNA, and Pmr–TurA heteromers
may still silence the paralogue promoters, so the surge can be absent while M1 holds. The
paralogue response is a readout of TurA *gene dosage*, not necessarily of TurA *activity*.
P1 remains the test.

---

## Correction, 2026-12-28, after the data were scored

Recorded here rather than edited into the text above, because this document is
pre-registered and its wording is part of the record.

- The opening sentence says the plasmid raises K3 unit B "by +1.07 log2, **12 of 15** genes
  significant". The median is right; the count is wrong. In
  `results/controls/de/de_HNS_protein_plasmid_main.tsv` **11** of the 15 unit B genes are
  significant and positive, not 12. Nothing in the rule or in either addendum depends on it.


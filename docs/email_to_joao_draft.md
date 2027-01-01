# Draft reply to João — 2026-12-17

**SUPERSEDED and NEVER SENT.** Replaced by `docs/email_to_joao_2027-01.md` (2027-01-01), which
carries this draft's unit-ratio section forward with refreshed numbers and adds everything found
since. Kept for the record; do not send this version.

Two of its figures went stale after it was written, when four contrasts were added to
`results/unit_ratio/per_contrast.tsv`: "nine contrasts" is now thirteen, and K2's range
"−0.10 to +0.56" is now −0.65 to +0.56. The superseding draft has the current values.

Not sent. The owner sends it.

Before sending, check the SeqHub paragraph against the regions proposed in the previous mail —
that mail is not in the repository, so the coordinates below are ours and may be narrower or
wider than what he approved. If they differ, say so in a clause rather than presenting them as
the same regions.

Every number is quoted from a committed file: `results/unit_ratio/per_contrast.tsv`,
`per_group.tsv`, `NOTES.md`; `results/tssM3_only/contrasts.tsv`;
`results/GSE333645/t6/{SUMMARY.md,NOTES.md}`, `results/GSE333645/hcp2_hcp3.tsv`;
`results/t7_signals/{SUMMARY.md,NOTES.md,ends.tsv}`; `data/reference/annotation.gff`.

---

**Subject:** K2/K3 unit ratio on sense reads, and three requests

Hi João,

Thanks, that settles the main question. I re-checked the annotation against the RefSeq GFF
(GCF_000007565.2) and it matches what you describe: PP_2610–PP_2624 on the minus strand,
PP_2625–PP_2627 on the plus strand, PP_2628 on the minus strand. The gap between the end of
tssM3 and the start of PP_2628 is 77 bp exactly.

**First, what the `-s 0` counting costs beyond tssM3.** In GSE333645 eight K2/K3 genes — tssF2,
tssG2, tssJ2, tssL2, hcp2, hcp3, tssL3, tssF3 — carry 93–99 % antisense reads. Counted without
strand they look expressed at TPM 6–19, while their sense TPM is below 1. So an unstranded
absolute level or fold change for K2/K3 in that dataset is a ratio of antisense background
rather than of K2/K3 transcription. This is not specific to the unit ratio; it applies to any
K2/K3 number in the package for a stranded library.

**The unit ratio, rebuilt on sense reads.** Across the six stranded datasets we have counted
(GSE281821, GSE333645, GSE149827, GSE214391, GSE118554, GSE287362). Definition, so you can
compare it with yours: unit A is your downstream group in K3 (PP_2625–PP_2627) and unit B is
PP_2610–PP_2624; in K2 the gene-equivalent unit is PP_4071–PP_4073, which lies at the *lower*
coordinate, so I named the units by their genes rather than by position — "downstream" means
opposite things in the two clusters. Unit B in K2 is PP_4074–PP_4085. For each unit I pool the
reads over its genes, divide by the pooled annotated length, add one read as a pseudocount, and
take log2(A per kb / B per kb) within a sample, so library size cancels. Both columns are our own
recount of the raw reads (featureCounts `-s 0` and `-s 2` on the same BAMs) — the unstranded
column is what an unstranded count of these libraries gives, not a reproduction of your TPM
values. No test was applied to any of this: the groups are 2–4 samples each, and GSE333645 and
GSE287362 are n = 2 per condition, so everything below is descriptive.

What changes is the condition-minus-control effect, not only the absolute level:

- **K2 held in these nine contrasts.** The effect moves by −0.10 to +0.56 log2 units and does not
  change sign anywhere. I would not read that as K2 being safe by construction: K2 has the same
  architecture, with PP_4070 (4,595,533–4,596,048, plus strand) convergent on the tssM2 3′ end
  and 133 bp from it — the counterpart of PP_2628. It simply moves less. In GSE281821 its sense
  counts go from 31/41/33 in WT to 78/70/130 in ppGpp0, about 2.4×, against about 6× for PP_2628.
- **K3 did not.** Three of nine contrasts change sign: GSE149827 evolved vs WT, +1.56 unstranded
  against −0.42 on sense reads; GSE118554 citrate, +0.27 against −0.15; GSE333645 R3HB, −0.16
  against +0.75. Only the first is solid — the GSE118554 control is below 20 sense reads in a unit
  in at least one sample, and the GSE333645 contrast is n = 2 with no test. Note the R3HB flip
  runs the other way, so "unstranded overstates K3 unit A" is not a rule that covers every case.
  Two further contrasts shrink without flipping: GSE281821 ppGpp0 from +1.55 to +0.86, and
  GSE214391 selenite from +1.85 to +1.15.
- **The bias runs with PP_2628.** Over the 7 K3 contrasts where we have a PP_2628 log2FC, the
  signed change against PP_2628 gives Spearman −0.75 (descriptive, n = 7): the more PP_2628 rises,
  the more an unstranded ratio overstates "K3 unit A up". Evolved vs WT is also the contrast with
  the largest PP_2628 rise, +3.89. It is not a clean predictor though — GSE287362 at 12 h shifts
  by −0.61 while its PP_2628 is flat.

The reason the error is not a constant offset is that two effects pull opposite ways. Unit B is
43–94 % antisense almost everywhere, which pushes the ratio down. Unit A's antisense share rises
sharply only where PP_2628 is active, 79–85 % in ppGpp0, evolved and selenite, on a background of
7–59 % elsewhere; that pushes the ratio up. Which one dominates depends on the condition, so it
does not cancel between condition and control.

Two caveats on the ratio itself. The counts are unfiltered for mapping quality, and unit B of
each cluster contains one of the two near-identical hcp paralogs — hcp2 in K2, hcp3 in K3. Only
about 40 % of their read pairs are uniquely placed at MAPQ ≥ 10 (17–52 % depending on the
sample), and because the paralogs sit on opposite strands, a read placed on the wrong one is also
counted on the wrong strand. And the absolute level depends on where the unit boundaries are drawn, though the
unstranded-vs-sense comparison should not.

The correction does not erase the signal. On sense reads, unit A still rises against unit B in
six of the nine K3 contrasts — largest first, GSE287362 solid surface at 24 h (+1.84), GSE214391
selenite (+1.15), GSE281821 ppGpp0 (+0.86), GSE333645 R3HB (+0.75, n = 2) and GSE287362 solid
surface at 12 h (+0.65).

**Three things would help:**

1. **Your definition of the ratio**, specifically the parts that do not cancel: which genes you
   put in each unit, whether you sum per-gene TPMs or pool reads and divide by pooled length, and
   whether you use a pseudocount. Per-kb versus TPM makes no difference to a within-sample ratio,
   so that part does not matter. Ours is pooled reads per kb with one read added per unit.
2. **Your GSE333645 values**, as gene × contrast log2FC or per-sample TPM. Ours use Gluconate as
   the reference, the contrasts RBDO vs Gluconate and R3HB vs Gluconate, the 59-gene target panel,
   and your formula including the genome-median shift. If your reference or panel differs, tell me
   and I will match it rather than guess.
3. **Your sample sheet for the 126 samples** — sample or SRX, study, condition — and your contrast
   list with the pair IDs. You wrote that the unstranded assumption was wrong for the studies I
   checked; I only hold six of your contrasts, so I cannot tell which of the others are affected.
   With the study list I can report which ones are stranded from ENA metadata and a small counting
   run, before recounting anything in bulk. If recounting is then worth it, the pipeline takes a
   sample sheet and makes the strandedness call itself.

**On SeqHub**, these are the coordinates I will use:

- **NC_002947.4:3,006,400–3,009,000** — the tssM3 3′ end, the 77 bp gap and PP_2628, with the two
  strands on separate tracks. This is where the read-through is visible: minus-strand coverage
  continues across the gap with no drop at the PP_2628 stop codon.
- **NC_002947.4:3,005,100–3,005,600** — two separate things inside tssM3. A discrete antisense RNA
  of about 185–225 nt, raised 0.96–4.13× above its flanks (group means; 15 of the 16 groups
  across the six datasets are above 1, the exception being GSE287362 solid-surface 24 h); its 5′ ends at
  3,005,438 and 3,005,451–3,005,456 are visible in the four studies whose protocol can show 5′
  ends, and its 3′ ends at 3,005,229–3,005,233 and 3,005,270–3,005,273 in the five that can show
  3′ ends (single-end dUTP libraries show 3′ ends only, single-end FR libraries 5′ ends only). It
  looks independent of PP_2628 — Spearman between −0.14 and 0.26 in five of six studies, though
  0.80 in GSE214391, where selenite raises both. On the plus strand, a read stack starting at
  3,005,146 that appears only in GSE287362: strongest in all four solid-surface samples, 82–103×
  the upstream depth, weaker but present in both 24 h liquid replicates, absent at 12 h. With
  single-end reads a duplicate origin cannot be excluded, though it recurs across independent
  libraries. The window runs to 3,005,600 because the raised plus-strand coverage continues past
  3,005,500 — in the 24 h solid-surface group only (2.9× the upstream flank). The 12 h solid
  group falls to 0.4× there, below its own flank, although both solid groups are raised 4.1×
  and 5.8× between the stack and 3,005,500.
- **hcp2 (PP_4082, 4,610,523–4,611,038) and hcp3 (PP_2615, 2,991,554–2,992,069)** — with the
  strands separate and a MAPQ filter. In GSE333645 96–100 % of their reads are antisense and their
  sense TPM is 0.5, so combined coverage makes them look like well-expressed genes; and only about
  40 % of the pairs survive MAPQ ≥ 10, so the filtered and unfiltered views differ a lot.

Finally, four points from my earlier mail are still open — the SRX2012748 bookkeeping, the ALE
cross-study control, the HNS control, and the DESeq2 offer. A yes/no or a pointer on each is
enough.

Best regards,
Derin

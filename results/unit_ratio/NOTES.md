# Unit ratio of K2 and K3: unstranded vs sense only (2026-12-17)

`pipeline/unit_ratio.py`, on the counts of the six stranded datasets already processed. No new
data were downloaded. Tables: `SUMMARY.md`, `per_sample.tsv`, `per_group.tsv`,
`per_contrast.tsv`. Figure: `unit_ratio.png`.

Prompted by João's reply of 2026-12-17: the two units of a cluster are on opposite strands, so a
ratio between them has to be built from sense reads only. His own counts used featureCounts
`-s 0`.

## Definition
Each cluster has a vasI-tssA-tssM unit (**A**) and a tssB…hcp…vgrG…effector unit (**B**),
transcribed away from each other. Which one sits at the lower coordinate flips between clusters,
so they are named by their genes rather than "upstream"/"downstream" (João's "downstream" group
is K3 unit A):

| cluster | unit A | strand | unit B | strand |
|---|---|---|---|---|
| K3 | PP_2625–PP_2627 (vasI3, tssA3, tssM3) | + | PP_2610–PP_2624 | − |
| K2 | PP_4071–PP_4073 (tssM2, tssA2, vasI2) | − | PP_4074–PP_4085 | + |

Value: log2 of (unit A reads per kb / unit B reads per kb), within one sample, so library size
cancels and no size factor is needed. One read is added to each unit sum before dividing.

## Two errors that pull in opposite directions
Unstranded counting adds each unit's antisense reads to its own total. Both units collect
antisense, but not equally:

- **Unit B is antisense-heavy almost everywhere** (43–94 % of its reads across the groups;
  hcp3/hcp2 and their neighbours). This inflates B, so the unstranded A/B ratio is **too low**.
- **Unit A's antisense share rises sharply only where PP_2628 is active**, through the
  read-through into the tssM3 3′ end documented in T3: it reaches 79–85 % there (GSE281821
  ppGpp0 79 %, GSE149827 evolved 85 %, GSE214391 selenite 85 %). This inflates A, so the ratio is
  **too high**. Unit A is not otherwise antisense-free: it carries a background of 7–59 % across
  the other groups, and K2 unit A carries 19–59 % although K2 has no PP_2628. Only the extreme
  values track the read-through.

Which error wins depends on the condition, so the unstranded ratio is not off by a constant: it
is shifted by a different amount in each sample. That is what makes it unusable for comparing
conditions, not just for reading an absolute level.

## Effect on the absolute ratio
Sense-only minus unstranded, per group (`per_group.tsv`): the shift runs from −0.89 to +3.80
log2 units. It is largest in GSE333645 (+2.7 to +3.8 in both clusters), where unit B is 88–94 %
antisense. It is negative in exactly the groups with a high unit A antisense share: GSE149827
evolved (−0.84), GSE214391 selenite (−0.89), GSE281821 ppGpp0 (−0.33).

## Effect on the reported condition effect
This is the part that matters for a contrast. `delta` = condition minus control
(`per_contrast.tsv`):

- **K2: the effect is stable in the condition-vs-control contrasts, but not in all of them.**
  *(Corrected 2027-01-01. This paragraph said "no sign flips in 13 contrasts". The table now
  holds 16 contrasts per cluster — the ALE lineage comparisons were added after this prose was
  last written, at T10, and the prose was never updated. Recomputed from the committed
  `per_contrast.tsv`: K2 changes by −1.42 to +0.56 and **2 of 16 contrasts flip sign**. Both
  flips are the same comparison, the A6 lineage against its sisters, where the unstranded ratio
  says unit A rose (+0.77, +0.79) and the sense ratio says it fell (−0.65, −0.41). Outside the
  ALE lineage comparisons K2 still does not flip, which is the claim this paragraph was
  originally making.)* This is not immunity by construction: K2 has the same architecture,
  with PP_4070 (4,595,533–4,596,048, + strand) convergent on the tssM2 3′ end and 133 bp from it,
  the counterpart of PP_2628. PP_4070 simply moves less — in GSE281821 its sense counts go from
  31/41/33 (WT) to 78/70/130 (ppGpp0), about 2.4×, against about 6× for PP_2628 — so the unit A
  error stays small here. An unstranded K2 ratio is not safe in an untested contrast.
- **K3: the effect is not stable.** **5 of 16 contrasts flip sign**, and the change reaches 1.98.
  *(Corrected 2027-01-01 from "3 of 13", same cause as above. The two added flips are the ALE
  A6-versus-sisters comparisons, −1.68 and −1.50. Of the five, one is `near_floor` and one is
  `cross_study`; dropping both leaves 4 of 14.)*
  None of the four contrasts T9 added flips, but two of them shift a long way (GSE85475 60 min
  −1.25, ALE galactose −0.84).
  - **GSE149827, evolved vs WT:** unstranded says unit A rises by +1.56; sense only says it
    **falls** by −0.42. This is the contrast with the largest PP_2628 rise in T2 (+3.89).
  - GSE281821 ppGpp0: +1.55 → +0.86 (roughly halved).
  - GSE214391 selenite: +1.85 → +1.15.
  - GSE118554 citrate: +0.27 → −0.15 (flip, but its control group is near the read floor).
  - GSE333645 R3HB: −0.16 → +0.75 (flip; n = 2 per condition, descriptive).

**Corrected 2026-12-17 (T9).** Over the 7 K3 contrasts that had a PP_2628 log2FC on record when
this file was first written (T1 and T2), the signed change ran against PP_2628: Spearman −0.75,
Pearson −0.80. T9 put a PP_2628 sense log2FC on record for four more contrasts, and **the
correlation does not survive them**: over all 11, Spearman −0.05 and Pearson −0.42 (descriptive).
The reason is visible in the four new ones — PP_2628 is flat or falling in every one of them
(−1.00 to +0.33 on sense reads) and the ratio still shifts, by −1.25 in GSE85475 at 60 min and
−0.84 in ALE. So PP_2628 read-through is not the only source of the bias; the antisense
background over unit B contributes on its own.

What does hold across all of them is the direction. In 11 of the 13 K3 contrasts the change is
negative — an unstranded ratio overstates "K3 unit A up" relative to a sense-only one — and the
two exceptions are GSE333645 (+0.01 and +0.91, n = 2 per condition). The largest shifts are still
the contrasts with the largest PP_2628 rise (GSE149827 evolved, −1.98 at PP_2628 +3.92), so
PP_2628 marks where the bias is worst without predicting its size.

## Reading
A sense-only unit ratio is not a refinement here; for K3 it can reverse the answer. It does not
erase the signal either: on sense reads unit A still rises against unit B in eight of the
thirteen K3 contrasts. Largest first: GSE287362 solid surface 24 h (+1.84), GSE214391 selenite
(+1.15), GSE281821 ppGpp0 (+0.86), GSE333645 R3HB (+0.75, n = 2), GSE287362 solid surface 12 h
(+0.65), GSE322955 NaCl (+0.26), ALE galactose (+0.23, cross-study), and GSE149827 TEA (+0.11,
effectively flat). The five negative ones include both GSE85475 NaCl contrasts, where unit B
rises far more than unit A (−3.59 at 60 min, −1.68 at 7 min).

## Caveats
- The absolute ratio depends on the unit boundaries; only the per-kb normalisation and the
  pseudocount are fixed here. Changing which genes belong to a unit moves the level, though not
  the unstranded-vs-sense comparison.
- Unit A is dominated by tssM3 (3.6 kb of its 5.7 kb in K3), so unit A largely reports tssM3.
- GSE118554 K3 glucose control has fewer than 20 sense reads in a unit in at least one sample
  (`near_floor`); its contrast is noise-dominated.
- GSE333645 has n = 2 per condition and no test; those contrasts are descriptive.
- João's own definition of the ratio was not in the forwarded email, so the definition above is
  ours. If his unit boundaries or normalisation differ, the levels will differ; the direction of
  the unstranded-vs-sense comparison should not.

## Where the unstranded error is largest — an internal control (added 2027-01-01)

The ALE study gives the cleanest available demonstration, because its seven lineages share a
laboratory, a protocol and a medium and differ only in which one has the locus switched on.
From `per_group.tsv`:

| | A6 | its six sisters |
|---|---|---|
| K2 unit A antisense % | **1.90** | 26.95 – 38.80 |
| K2 unit B antisense % | **18.80** | 72.60 – 79.80 |
| K3 unit A antisense % | **2.60** | 30.95 – 40.30 |
| K3 unit B antisense % | **18.60** | 77.35 – 84.95 |
| K2 shift (sense − unstranded) | **0.3098** | 1.296 – 1.885 |
| K3 shift (sense − unstranded) | **0.3001** | 1.582 – 2.133 |

A6 is the one lineage in which K2 and K3 are transcribed (T12). There the antisense share falls
from about 80 % to about 19 % and the unstranded error falls from about 1.8 log2 units to about
0.3. The error is therefore not a constant property of the locus: **it is largest exactly where
the locus is silent**, which is the baseline condition of nearly every contrast anyone runs. An
unstranded count is least trustworthy in the control arm that anchors the fold change.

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
- **Unit A collects antisense only where PP_2628 is active**, through the read-through into the
  tssM3 3′ end documented in T3. Where PP_2628 is high the unit A antisense share reaches 79–85 %
  (GSE281821 ppGpp0 79 %, GSE149827 evolved 85 %, GSE214391 selenite 85 %). This inflates A, so
  the ratio is **too high**.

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

- **K2: the effect is stable.** Change between −0.10 and +0.56 log2 units, no sign flips in
  9 contrasts. K2 has no PP_2628 equivalent, so only the unit B error applies, and it largely
  cancels between condition and control.
- **K3: the effect is not stable.** 3 of 9 contrasts flip sign, and the change reaches 1.98.
  - **GSE149827, evolved vs WT:** unstranded says unit A rises by +1.56; sense only says it
    **falls** by −0.42. This is the contrast with the largest PP_2628 rise in T2 (+3.89).
  - GSE281821 ppGpp0: +1.55 → +0.86 (roughly halved).
  - GSE214391 selenite: +1.85 → +1.15.
  - GSE118554 citrate: +0.27 → −0.15 (flip, but its control group is near the read floor).
  - GSE333645 R3HB: −0.16 → +0.75 (flip; n = 2 per condition, descriptive).

Across the 7 K3 contrasts where a PP_2628 log2FC is on record (T1 and T2 tables), the size of
the change tracks PP_2628: Spearman −0.75, Pearson −0.80 (descriptive, n = 7). The more PP_2628
rises in a contrast, the more an unstranded unit ratio overstates "K3 unit A up".

## Reading
A sense-only unit ratio is not a refinement here; for K3 it can reverse the answer. The three
contrasts that keep a clear positive effect on sense reads are GSE214391 selenite (+1.15),
GSE287362 solid surface 24 h (+1.84) and 12 h (+0.65), and GSE281821 ppGpp0 (+0.86).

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

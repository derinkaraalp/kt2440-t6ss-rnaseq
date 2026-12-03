# GSE333645 — notes (task T4, 2026-12-02)

Six samples (Gluconate, RBDO, R3HB × 2), paired-end, through the same pipeline as GSE281821
(`pipeline/run_study.sh`), then `pipeline/readthrough.py` and `pipeline/describe_study.py`.
n = 2 per condition, so everything here is descriptive.
Tables: `SUMMARY.md`, `hcp2_hcp3.tsv`, `hcp3_audit_check.tsv`, `tssM3_PP_2628.tsv`,
`counts/normalized_s2.tsv`, `checks/`.

## 1. Library type and QC
- Strandedness: **-s 2 (RF)**. Fraction of assigned pairs on the -s 2 side: 0.950–0.953 in all six
  samples (`strandedness.tsv`). Consistent with the earlier RSeQC result (95.8–98.4 %).
- Read pairs after fastp: 10.5–16.8 M. Bowtie2 overall alignment: 99.44–99.56 %.
- Pairs aligned concordantly exactly once: 89.4–93.1 %. Assigned at -s 2: 87.6–89.2 %.

## 2. hcp2 (PP_4082) / hcp3 (PP_2615)
- **The earlier audit is reproduced exactly.** With its read definition (R2 reads, proper
  pairs, MAPQ ≥ 10), hcp3 sense/antisense is 1/42, 4/59, 5/127, 4/121, 0/56 and 0/92, identical in
  all six samples (`hcp3_audit_check.tsv`).
- **Almost no sense transcription.** featureCounts pairs, all six samples together:
  - hcp3: 20 sense vs 953 antisense (98 % antisense); at MAPQ ≥ 10, 8 vs 381.
  - hcp2: 21 sense vs 874 antisense; at MAPQ ≥ 10, 6 vs 331.
  Both paralogs are essentially silent on the sense strand in this dataset. An unstranded count
  would report the antisense pairs as "expression".
- **Multi-mapping.** Only 38 % (hcp2) and 40 % (hcp3) of the antisense pairs are kept at
  MAPQ ≥ 10.
  - With all reads, the two paralogs get almost the same antisense count in each sample (e.g. 188
    vs 208, 160 vs 162). That is what random placement of multi-mapped pairs looks like.
  - Both loci keep 13–96 MAPQ ≥ 10 antisense pairs per sample, so each has its own uniquely placed
    antisense reads.
- **Not redone here:** the notebook's sequence-identity and read-window uniqueness checks.

## 3. tssM3 (PP_2627) / PP_2628
- **tssM3 sense** is clearly expressed and the same in all conditions: 865–981 normalised pairs.
- **PP_2628** is about 3.5-fold higher in RBDO (2,045–2,087) than in Gluconate and R3HB
  (568–697).
- **tssM3 antisense** is 26–42 % of tssM3 pairs and highest in RBDO: 609–630 vs 321–485
  normalised. Across the six samples it goes with PP_2628 sense: Spearman ρ = 0.71, Pearson r
  (log2) = 0.87.
- **Fragment test** (`checks/`, minus strand, MAPQ ≥ 10):
  - Coverage continues from PP_2628 across the 77 bp gap without a drop: gap depth is 1.03–1.21 ×
    the last 100 bp of PP_2628.
  - 73–264 fragments per sample cross the PP_2628 stop.
  - As in GSE281821, the antisense signal fades over the first 1–1.5 kb of tssM3
    (`checks/readthrough_coverage.png`).
- **The read-through part follows PP_2628.**
  - Minus-strand depth over the last 100 bp of tssM3 is 187 in RBDO, vs 79 (Gluconate) and 106
    (R3HB).
  - Relative to the PP_2628 body (241 vs 67 and 71) this is 0.78 in RBDO, close to GSE281821. It
    is 1.18 and 1.49 in the other two conditions.
  - The crossing / inside-PP_2628 ratio is 0.16 in RBDO but 0.16–0.30 in Gluconate and 0.30–0.41
    in R3HB.
  - So where PP_2628 is low, there is additional minus-strand signal at the tssM3 3′ end and in the
    gap that does not come from PP_2628.
- **A separate antisense feature** sits at 3,005,200–3,005,500, inside tssM3: depth 33–54 in every
  condition, lowest in RBDO, with a sharp drop to 3–11 right after it. It does not follow PP_2628.

**Answer to the T4 question.** Yes, the tssM3 / PP_2628 pattern is present here. Antisense
coverage at the tssM3 3′ end continues from PP_2628 and is highest where PP_2628 is highest
(RBDO). This dataset also shows a smaller PP_2628-independent antisense component: at the tssM3
3′ end in Gluconate and R3HB, and as a fixed peak around 3,005.2–3,005.5 kb. Unlike GSE281821,
tssM3 sense is well expressed here and does not change between conditions.

## 4. Caveats
- n = 2 per condition: no tests, and correlations over six samples are descriptive only.
- The origin of the PP_2628-independent antisense signal (promoter, small RNA, processing) was
  not tested.
- Downloads hit repeated connection resets. SRR38883647 needed a second run with more retry
  attempts. All files passed md5.

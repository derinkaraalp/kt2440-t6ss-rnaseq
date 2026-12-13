# T6 — T6SS heatmap for GSE333645 (2026-12-13)

`pipeline/t6_heatmap.py`, on the quality-checked T4 counts (`results/GSE333645/counts/`).
Figure: `heatmap.png`. Values: `t6_values.tsv`. Tables: `SUMMARY.md`.

- **Panel.** The 59 targets of `config/t6ss_targets.tsv`, grouped K1 / K2 / K3 / orphan /
  additional. This is the same 59-gene panel as the owner's earlier BigWig gene-body ratios
  (Drive, `GSE333645_T6SS_signal_ratio_count_summary.tsv`).
- **log2FC.** Computed the way João's package does: log2((mean TPM cond + 1) / (mean TPM ctrl + 1))
  minus the genome-median shift. Reference = Gluconate. n = 2 per condition, so the values are
  descriptive.
- **Two versions:**
  - **unstranded:** featureCounts -s 0, what an unstranded TPM table such as João's measures;
  - **sense only:** -s 2, the transcript's own strand (the library is RF).
- **Data source.** The strand-specific CPM BigWigs in the owner's Drive come from the same FASTQ
  files. The gene-level values here are taken from the BAM-derived counts instead of downloading
  the BigWigs.

## What the heatmap shows
- **K1 is the only cluster with real expression.** Sense TPM is 15–3,592 (hcp1 highest).
  - RBDO raises the baseplate/sheath genes: tssB1 +2.18, tssC1 +2.08, tssE1 +1.81 (sense).
  - RBDO lowers Tke2 (−2.26) and Tke3 (−2.20).
  - R3HB is close to Gluconate for K1. The largest changes there are tssC1 −0.98 and tssK1 −0.99.
- **K2 and K3 are essentially silent on the sense strand.** Sense TPM is 0.1–18.6 (most below 2),
  and the median antisense share of their reads is 87 %.
  - Unstranded, eight K2/K3 genes look expressed at TPM 6–19 while their sense TPM is below 1,
    with 92–99 % of their reads antisense: tssF2, tssG2, tssJ2, tssL2, hcp2, hcp3, tssL3, tssF3.
  - The orphan effector Tke10 looks the same way unstranded, but less extremely (sense TPM 3.5,
    31 % antisense).
  - So an unstranded heatmap of absolute expression would show these as expressed when it is
    antisense transcription.
- **The fold changes hardly depend on strand here.** The unstranded and sense-only log2FC agree
  for almost every gene, because the antisense signal at these loci does not change much between
  Gluconate, RBDO and R3HB.
  - Only tssE2 differs by more than 1 (R3HB: −1.04 unstranded vs +0.40 sense), and it has
    almost no sense reads (TPM 0.3).
  - Small shifts at other low-sense genes: Fha3 RBDO +0.85 → +0.28; Tke9 RBDO −1.19 → −1.80.
- **Practical point.** For GSE333645, João-style log2FC of K2/K3 genes are ratios of mostly
  antisense, near-background signal. They should not be read as K2/K3 regulation. The K1 changes
  are real sense-strand changes.

## Not done yet
- **Comparison with João's heatmap.** His GSE333645 values or figure are not in the repository,
  and I found no file of his in the owner's Drive. Once his table (gene × contrast log2FC, or
  TPM per sample) is added, it can be placed next to the "unstranded" columns: same formula,
  same reference.

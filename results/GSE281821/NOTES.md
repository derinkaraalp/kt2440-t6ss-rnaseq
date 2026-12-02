# GSE281821 recount — notes (task T1, 2026-12-02)

ppGpp0_mutant vs WT_KT2440tel, 3 v 3. Pipeline: `pipeline/run_all.sh` with unchanged parameters
(fastp → Bowtie2 --very-sensitive → featureCounts `-p --countReadPairs -B -C -t gene,pseudogene`
at -s 0/1/2 and -Q 10 → PyDESeq2 0.5.2), then `pipeline/strand_checks.py`.
Tables: `SUMMARY.md`, `t6ss_comparison.tsv`, `de/`, `counts/`, `checks/`.
Tools: bowtie2 2.5.2, samtools 1.19.2, featureCounts 2.0.6, fastp 0.23.4, pydeseq2 0.5.2.

## 1. Library type
Reverse stranded (RF / dUTP), featureCounts **-s 2**. Fraction of assigned pairs on the -s 2 side:
0.961–0.974 in all six samples (`strandedness.tsv`). Same library type as GSE333645.

## 2. QC (`SUMMARY.md` → QC)
- Read pairs after fastp: 3.85–5.06 M (raw 4.01–5.28 M). ENA md5 OK for all 12 FASTQ files.
- Bowtie2 overall alignment 98.50–99.39 %; no sample below 90 %.
- Pairs aligned concordantly exactly once: 65.6–83.1 %; the rest are mostly multi-mapped
  (probably rRNA operons; not checked).
- Assigned at -s 2: 90.1–93.0 % (at -s 0: 91.7–94.5 %).

## 3. Reproduction of the earlier Colab run
- New -s 0 vs `prev_indep_s0_log2fc`: 54 targets, max |Δlog2FC| 0.159 (tssB2), median 0.001.
- Recount at the old settings (`-s 0 -t gene`): max |Δ| 0.0005 over the 54 targets
  (`checks/reproduction_check.tsv`), so the earlier run is reproduced exactly.
- All remaining differences come from counting pseudogenes. Pairs that also overlap a
  neighbouring pseudogene are now ambiguous (featureCounts without -O):
  tssB2 104 → 88 pairs (it ends 18 bp before the tssC2 pseudogene), hcp2 283 → 269 (75 bp before
  the vgrG2 pseudogene), Hcp6 579 → 446 (9 bp before the PP_5726 pseudogene).

## 4. K2 / K3: unstranded (s0) vs stranded (s2)
Antisense reads are a large share of the counts for most K2/K3 genes (`SUMMARY.md` → sense /
antisense table; `checks/strand_by_group.tsv`). Changes in significance (padj < 0.05) or direction:

| gene | s0 log2FC (padj) | s2 log2FC (padj) | what happened |
|---|---|---|---|
| tssM3 PP_2627 | +1.41 (2.4e-15) | +0.03 (0.92) | significance lost: the s0 signal was antisense (see below) |
| tssF3 PP_2621 | −0.75 (0.032) | −1.33 (0.125) | significance lost: 85 % antisense, sense reads very few |
| tssC3 PP_2623 | −0.52 (0.18) | −0.81 (0.048) | significance gained (borderline) |
| tssB2, tssC2\*, tssG2, tssJ2, PP_2611, PP_2613, tssL3, tssK3 | | | sign flipped; not significant at either setting |
| tssE2, PP_4084, tssE3 | | | not tested at s2 (< 10 sense pairs in total); n.s. at s0 |

Same direction, stronger at s2 (the antisense background diluted the s0 fold change):
hcp2 −1.26 → −2.41, hcp3 −1.42 → −2.63, Tke4 (PP_4085) −0.76 → −1.53 (all padj ≤ 1.1e-7 at s2).

Newly counted pseudogenes: tssC2 (PP_4075) s0 +0.06 (0.88), s2 −0.21 (0.61);
vgrG2 (PP_4083) s0 +0.20 (0.75), s2 +0.12 (0.91), s2 MAPQ ≥ 10 −0.07 (0.95). Both are low and
show no change.

### tssM3 (PP_2627)
- Sense counts do not change: 120.7 in WT vs 123.3 in the mutant (mean normalised pairs).
- Antisense counts rise 5.8-fold: 91.1 → 524.8.
- The antisense reads sit at the 3′ end (`checks/PP_2627_strand_bins.tsv`, R1 reads summed per
  group): 182 → 1,249 in the last 600 bp of tssM3, and 64 → 454 in the 77 bp gap to PP_2628.
  The 5′ half of tssM3 carries almost none.
- PP_2628 (ABC transporter ATP-binding protein, − strand) is convergent with tssM3 and is itself
  strongly up in ppGpp0: log2FC +2.58, padj 3.9e-65 (514 → 3,077 normalised pairs).
- This pattern fits transcriptional read-through past the PP_2628 stop codon. It is inferred from
  coverage only and was not tested further.
- Either way, the "tssM3 up in ppGpp0" result is not tssM3 sense transcription. That holds for
  our earlier s0 value (+1.41) and for the GEO authors' value (+1.41), which suggests their count
  was unstranded too (inference).

## 5. hcp2 / hcp3 at MAPQ ≥ 10
- Pairs kept at MAPQ ≥ 10 (at s2): hcp2 46.1 %, hcp3 55.0 %.
- With all reads, the per-sample counts of the two paralogs are almost identical (e.g. 36/37,
  45/44, 37/39), as expected when multi-mapped pairs are placed at random.
- log2FC barely changes at MAPQ ≥ 10:
  - hcp2 −2.41 → −2.49 (padj 1.2e-4)
  - hcp3 −2.63 → −2.48 (padj 3.8e-5)
- Both paralogs are down in ppGpp0 on uniquely placed pairs too. Counts are small, though:
  16–25 MAPQ ≥ 10 pairs per WT sample and 3–4 per mutant sample.
- With `-p`, featureCounts `-Q` keeps a pair if at least one mate passes.

## 6. Outside K2/K3 (not requested; for completeness)
- K1 targets: log2FC changes by at most 0.05 between s0 and s2. Antisense share is ≤ 25.5 %
  (Tke1); the core K1 genes have 1–8 %.
- Orphan targets that become significant at s2: Tke9 PP_3388 −0.44 → −1.27 (padj 6.5e-4),
  VgrG4 PP_3386 −0.59 → −0.82 (0.031), Tke13 PP_2076 −0.47 → −1.17 (0.047).
- Hcp4 PP_0655 (pseudogene, counted now): s0 −3.36, s2 −4.00 (padj 2.3e-17).

## 7. Caveats / not done
- Many K2/K3 genes have very few sense reads (e.g. tssF2: 27 sense pairs over six samples), so
  their s2 fold changes are imprecise.
- The read-through explanation for tssM3 is inferred from coverage, not tested.
- Downloads for five of the six samples hit transient connection resets (and once an HTTP 500
  from the ENA API). `run_sample.sh` was simply re-run (resume + md5 check); all 12 FASTQ files
  passed md5. The pipeline itself was not changed for this.

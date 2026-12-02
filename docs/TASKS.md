# Tasks

## T1 — GSE281821 recount with strandedness check  (DONE 2026-12-02)

Result: `results/GSE281821/SUMMARY.md` and `results/GSE281821/NOTES.md`. Library is reverse
stranded (-s 2); the earlier -s 0 run is reproduced exactly at `-t gene`; the tssM3 'up' signal
was antisense (read-through from the convergent PP_2628). Follow-up checks:
`pipeline/strand_checks.py results/GSE281821 config/GSE281821_samples.tsv`.

**Why.** The earlier independent count used `featureCounts -s 0` without checking the library
type, and `-t gene`, which dropped RefSeq pseudogenes (tssC2 PP_4075, vgrG2 PP_4083, hcp4
PP_0655). In GSE333645 most hcp3 reads were antisense, so unstranded counts of low-expressed
K2/K3 genes may be measuring antisense transcription. hcp2/hcp3 also need a MAPQ ≥ 10 check.

**Steps**
1. `bash setup/cloud_setup.sh` (if needed), then `bash tests/run_test.sh` → all PASS.
2. `bash pipeline/get_reference.sh` → md5 ok, index built.
3. For each SRR in `config/GSE281821_samples.tsv`:
   `bash pipeline/run_sample.sh <SRR> results/GSE281821` → md5 ok, Bowtie2 overall alignment
   reported. Flag any sample below 90 %.
4. `bash pipeline/run_all.sh` → counts at -s 0/1/2, strandedness call, MAPQ ≥ 10 count at the
   called strandedness, PyDESeq2 for s0 / s<call> / s<call>_Q10, `results/GSE281821/SUMMARY.md`.
5. Check the "Reproduction" line in SUMMARY.md: the new `log2fc_s0` should be close to
   `prev_indep_s0_log2fc` (small shifts are expected because pseudogenes are now counted).
   Investigate anything above ~0.2 before going on.
6. Commit `results/GSE281821/` and push.

**Report to the owner (Turkish, short)**
- Strandedness call and the per-sample fractions behind it.
- QC: read pairs, alignment rate, assigned rate.
- Whether the s0 run reproduces the earlier numbers.
- K2 and K3 genes: old (s0) vs new (called strandedness) log2FC and padj. Name every gene
  whose significance (padj < 0.05) or direction changed; always include hcp2, hcp3, tssM3,
  tssF3, Tke4 (PP_4085), and the newly counted pseudogenes tssC2 and vgrG2.
- hcp2 / hcp3: fraction of reads kept at MAPQ ≥ 10 and whether their log2FC changes.
- Anything that looks wrong or was not done.

## Backlog (not started)
- T2 — hcp2/hcp3 mappability on the GSE333645 BAMs: run by the owner in Colab with
  `notebooks/hcp2_hcp3_mappability_GSE333645.ipynb`; results (summary.txt, PNG) come back here.
- T3 — Email to João: SRX2012748 bookkeeping, ALE cross-study contrast (A6-specific signal),
  GSE281821 provenance, hcp2/hcp3 cross-mapping result.
- T4 — Heatmap from the GSE333645 BigWigs after QC; compare with João's heatmap.
- T5 (proposed) — tssM3 / PP_2628 antisense: check whether the tssM3 signal in GSE333645 and in
  João's 126-sample package (unstranded TPM?) is also antisense read-through from PP_2628.
  Add to the T3 email.

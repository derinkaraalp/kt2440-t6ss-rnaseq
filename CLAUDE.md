# KT2440 T6SS — K2/K3 expression (project brief for Claude)

## Working agreement
- The owner is an MSc student continuing an Erasmus project (Molecular Microbiology, Univ. of
  Sevilla) remotely. Collaborator: João (Sevilla), who built the 126-sample TPM / log2FC package.
- **Talk to the owner in Turkish.** Write code, comments, commit messages and files in English
  (João reads them).
- Report numbers only from files you produced or read in this session; quote the file path.
  If something failed or was skipped, say so plainly.
- The owner works from a browser on Windows 11 in S mode: nothing can be installed locally.
  Give results as committed files and short Turkish summaries, not as local commands to run.

## Biology in one screen
- *Pseudomonas putida* KT2440, chromosome NC_002947.4 (RefSeq assembly GCF_000007565.2).
- Three T6SS clusters (legacy locus tags):
  - K1 PP_3088–PP_3110: the functional system.
  - K2 PP_4071–PP_4085: tssC2 (PP_4075) and vgrG2 (PP_4083) carry premature stop codons,
    so K2 is considered non-functional (Bernal et al. 2017, ISME J).
  - K3 PP_2610–PP_2627: reported silent / not functional under lab conditions.
  - K2 and K3 are syntenic (group 1.2, no clpV), 64–99 % protein identity.
- K3 is two divergently transcribed units with a 326 bp intergenic region
  (PP_2624 ends 3,000,995; PP_2625 starts 3,001,322):
  - Unit A, + strand: vasI3 → tssA3 → tssM3 (PP_2625 → PP_2627)
  - Unit B, − strand: tssB3 → … → hcp3 → vgrG3 → tap3 → tke5 → tki5 → tsp5 (PP_2624 → PP_2610)
  - K2 is organised the same way (274 bp gap between PP_4073 and PP_4074).
- **hcp2 (PP_4082, 4,610,523–4,611,038, +) and hcp3 (PP_2615, 2,991,554–2,992,069, −) are
  99.4 % identical at protein level, both 516 bp.** Reads can multi-map between them.
  Bowtie2 does not set NH; featureCounts does not filter MAPQ by default. Always report
  hcp2/hcp3 with a MAPQ ≥ 10 count next to the all-reads count.
- In GSE333645 (stranded RF), hcp3 reads were mostly **antisense** (e.g. sense/antisense R2
  counts 5/127 in one RBDO replicate). Unstranded counting can therefore mostly measure
  antisense transcription for low-expressed K2/K3 genes.
- In GSE281821 the tssM3 "up in ppGpp0" signal is antisense, at the tssM3 3′ end next to the
  convergent PP_2628 (− strand, 3,007,118–3,008,971; itself up +2.58). Working hypothesis:
  read-through past the PP_2628 stop into tssM3 (inferred from coverage; tested in T3).

## Reference and annotation
- `pipeline/get_reference.sh` downloads GCF_000007565.2 FASTA + GFF from NCBI (md5-checked)
  into `data/reference/` and builds the Bowtie2 index `data/reference/KT2440`.
- GFF `locus_tag` = PP_RSxxxxx (current RefSeq); `old_locus_tag` = PP_xxxx (used in papers and
  in all our tables). Some RefSeq genes have no old_locus_tag.
- RefSeq annotates tssC2, vgrG2, hcp4 (PP_0655) … as feature type `pseudogene`, not `gene`.
  Count with `-t gene,pseudogene` (the earlier Colab run used `-t gene` and lost them).

## Datasets
- **GSE333645** — 6 samples (Gluconate, RBDO, R3HB × 2). Stranded reverse (RF): RSeQC
  95.8–98.4 %; R2 is the sense read. Its BAMs live in the owner's Google Drive and are analysed
  in Colab (`notebooks/hcp2_hcp3_mappability_GSE333645.ipynb`), not in this repo.
- **GSE281821** — ppGpp0 mutant vs WT_KT2440tel, 3 v 3, paired-end, ~200–260 MB per FASTQ mate
  on ENA. Samples: `config/GSE281821_samples.tsv`. Earlier independent run (Colab): fastp →
  Bowtie2 --very-sensitive → `featureCounts -p --countReadPairs -B -C -s 0 -t gene -g locus_tag`
  → PyDESeq2 0.5.2. Its results are in `config/t6ss_targets.tsv` (prev_indep_s0_*), with the
  GEO authors' values (prev_geo_*). Recounted on 2026-12-02 (T1): reverse stranded (RF,
  -s 2); results in `results/GSE281821/`.
- João's package (126 samples, log2FC = log2((mean TPM cond + 1)/(mean TPM ctrl + 1)) minus the
  genome-median shift) is not in this repo yet.

## Repository layout
```
config/      sample sheets; t6ss_targets.tsv (59 T6SS genes/effectors + earlier results)
pipeline/    get_reference.sh, fetch_fastq.sh, run_sample.sh (paired/single-end, SRR or SRX),
             count.sh, infer_strand.py, deseq2.py, summarize.py, run_study.sh, run_all.sh
             (orchestrator; every step is resumable); strand_checks.py, readthrough.py,
             tssM3_only.py + run_tssM3_only.sh (T2), describe_study.py (T4),
             t7_signals.py (T7), unit_ratio.py (T8), remaining_patterns.py (T9),
             controls.py + coverage_shape.py + antisense_ceiling.py + gap_promoter.py (T10),
             cache_locus.py, stress_panel.py (T13), solvent_panel.py (T14),
             algu_regulon.py + ale_variants.py (T12), naps_panel.py (T11),
             seqhub_tracks.py (strand-split coverage tracks over the regions
             proposed to Joao; reads data/cache, so it survives the BAMs)
setup/       cloud_setup.sh (apt: bowtie2 samtools subread fastp; venv /opt/t6ss-venv)
tests/       run_test.sh: offline synthetic end-to-end test, paired + single-end (~2 min)
results/     committed outputs (small tables, QC, SUMMARY.md)
notebooks/   Colab notebooks (run by the owner)
docs/        TASKS.md (current task and backlog); T11_prereg.md, T13_prereg.md,
             T14_prereg.md (pre-registrations, committed before their data existed);
             T15_wetlab_request.md; email_to_joao_draft.md
data/, logs/ large or temporary files — git-ignored, never commit
```

## Rules for running in a cloud session
1. Start of session: if `bowtie2` or `/opt/t6ss-venv` is missing, run `bash setup/cloud_setup.sh`.
   Then `bash tests/run_test.sh` — all checks must PASS before touching real data.
2. The VM has 4 vCPU, 16 GB RAM, 30 GB disk and is temporary. Process one sample at a time
   (`pipeline/run_sample.sh` deletes FASTQ after its BAM is done). Everything is resumable:
   if the VM was reclaimed, rerun the same command.
3. Avoid one huge blocking command. Run `bash pipeline/get_reference.sh`, then
   `bash pipeline/run_sample.sh <SRR> results/GSE281821` once per sample (each ~5–20 min), then
   `bash pipeline/run_all.sh` to finish counting, DESeq2 and the summary (it skips finished samples).
4. Network: needs `ftp.sra.ebi.ac.uk`, `www.ebi.ac.uk`, `ftp.ncbi.nlm.nih.gov`. If a request
   fails with "host not allowed" / 403 from the proxy, stop and tell the owner (in Turkish)
   which domain to add under the environment's network settings. Do not look for mirrors.
5. Never commit FASTQ, BAM, indexes or `data/`. Commit `results/` tables, QC text/JSON and
   SUMMARY.md. Push when a task is finished; if pushing to `main` is not allowed, push the
   session branch and open a pull request.
6. Keep the pipeline's parameters unless a task says otherwise; if you change one, record why
   in the commit message and in SUMMARY.md.

## Current task
See `docs/TASKS.md`.

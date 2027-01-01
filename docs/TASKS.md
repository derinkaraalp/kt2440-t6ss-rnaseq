# Tasks

Active: **none**. T2, T3 and T4 were done on 2026-12-02, T7 and T6 (heatmap) on 2026-12-13,
T8 and T9 on 2026-12-17, T10 on 2026-12-21, T13 on 2026-12-22, T14 on 2026-12-23 (see Done); the task
descriptions are kept below for reference.
Commit and push after each task, so finished work is saved even if the session stops. If one
dataset or step cannot be done (download blocked, data not on ENA, unexpected format), write
down why, skip it, and continue with the rest. One short Turkish report per task to the owner.

Background for all three: in GSE281821 the tssM3 (PP_2627) "up in ppGpp0" signal turned out to
be antisense, concentrated over the 3′ end of tssM3 and the 77 bp gap to the convergent gene
PP_2628 (− strand, 3,007,118–3,008,971), which is itself strongly up (log2FC +2.58). Working
hypothesis: transcription read-through past the PP_2628 stop codon into tssM3. In João's
126-sample package (unstranded, TPM-based) six contrasts show tssM3 up on its own; his package
contains no PP_2628 values. See `results/GSE281821/NOTES.md`.

Confirmed by João on 2026-12-17 (email, forwarded by the owner): he ran featureCounts **without
strand information** (-s 0) because he took the libraries to be unstranded. T2 showed that all
four studies behind the tssM3-only contrasts are in fact stranded, so that assumption does not
hold for them. Until then the repo treated his package as unstranded by inference; it is now
stated by the author. He also confirmed the K3 strand layout we read from the GFF
(PP_2610-PP_2624 minus, PP_2625-PP_2627 plus, PP_2628 minus, 77 bp from the end of tssM3) and
noted that, because the two K3 units are on opposite strands, any ratio between them (his
"downstream/upstream" metric) has to be built from sense reads only. The same holds for K2
(PP_4071-PP_4073 minus, PP_4074-PP_4085 plus).

## T2 — the "tssM3-only" contrasts: is PP_2628 up as well?  (DONE 2026-12-02)

Contrasts and João's values: `config/tssM3_only_contrasts.tsv` (P013, P016, P020, P021, P025,
P026; 26 distinct SRX). P016 and P020 share the same four controls. João's log2FC is
log2((mean TPM cond + 1)/(mean TPM ctrl + 1)) minus the genome-median shift, so compare
direction and rough size with ours, not exact values.

**Steps**
1. Resolve each SRX to its runs and library layout with the ENA portal API
   (`filereport?accession=<SRX>&result=read_run&fields=run_accession,library_layout,read_count,fastq_ftp,fastq_md5`).
   Write `config/tssM3_only_samples.tsv` (one row per SRX: study, runs, layout, read count).
   An SRX with several runs is one sample (concatenate its runs).
2. Extend the pipeline only as far as needed, keeping paired-end behaviour unchanged:
   single-end support in `run_sample.sh` (fastp single, `bowtie2 -U`) and in counting
   (no `-p --countReadPairs -B -C` for single-end); several runs per sample. `tests/run_test.sh`
   must still PASS; add a small single-end case to the test if it is straightforward.
3. Process study by study into `results/<GSE>/` (one sample at a time; FASTQ deleted after the
   BAM). Count at -s 0/1/2 and call strandedness per study (all samples of a study must agree).
   GSE287362 is known to contain non-KT2440 reads: a low alignment rate there is expected —
   report it, do not stop.
4. PyDESeq2 per contrast (same settings as T1) at -s 0, and also at the called strandedness when
   the study is stranded.
5. Write `results/tssM3_only/SUMMARY.md` with one row per contrast: layout · strandedness ·
   João's tssM3 · our tssM3 log2FC (s0) · PP_2628 log2FC (s0) and padj · vasI3 and tssA3 (s0).
   For stranded studies add: tssM3 sense and antisense log2FC, tssM3 antisense %.
   Also the raw and normalised PP_2627 / PP_2628 counts per sample.

**Reading the result** (state it per contrast, plainly): tssM3 up together with PP_2628 up
(log2FC > 1) fits read-through; tssM3 up while PP_2628 is flat argues against it for that
contrast. If a study is stranded, the sense/antisense split decides it directly.

## T3 — test read-through directly in GSE281821  (DONE 2026-12-02)

BAMs from T1 were on a temporary VM; regenerate them with `bash pipeline/run_sample.sh <SRR>
results/GSE281821` (resumes, md5-checked; QC files will be rewritten — keep the committed ones
if they are identical). Region: NC_002947.4:3,002,000–3,010,500. tssM3 3,003,420–3,007,040 (+);
gap 3,007,041–3,007,117; PP_2628 3,007,118–3,008,971 (−, its stop codon is at the left end).

**Steps** (properly paired, primary, MAPQ ≥ 10 fragments; library is RF, so the fragment's
strand = the strand of R2; minus-strand fragments = PP_2628 sense = tssM3 antisense)
1. Classify minus-strand fragments by their span: inside PP_2628 · crossing the PP_2628 stop
   (left end < 3,007,118 ≤ right end) · inside the gap or crossing into tssM3 (left end
   ≤ 3,007,040) · entirely inside tssM3. Count per sample; same classes for plus-strand
   fragments as a comparison. → `results/GSE281821/checks/readthrough_fragments.tsv`
2. Strand-specific fragment coverage in 25 bp bins across the region, per sample, divided by the
   DESeq2 size factors from `de/de_s2.tsv` → `checks/readthrough_coverage.tsv` and a PNG
   (WT and ppGpp0 means, both strands; mark tssM3, the gap and PP_2628).
3. Add a short section to `results/GSE281821/NOTES.md`: does minus-strand coverage fall off
   continuously from PP_2628 into tssM3, and are there fragments spanning the PP_2628 stop in
   proportion to PP_2628 expression (supports read-through)? Or does the signal start sharply at
   a point inside tssM3 (suggests a separate antisense promoter)? Say which way the data point
   and what remains uncertain.

## T4 — GSE333645 through the same pipeline  (DONE 2026-12-02)

Samples: `config/GSE333645_samples.tsv` (Gluconate, RBDO, R3HB × 2; stranded RF by RSeQC
95.8–98.4 %). FASTQ from ENA. n = 2 per condition: descriptive only, no significance tests.
This replaces the Colab notebook `notebooks/hcp2_hcp3_mappability_GSE333645.ipynb` (mark it as
superseded in its first cell or in the README if the results agree).

**Steps**
1. Run the pipeline into `results/GSE333645/` (the strandedness call must come out as -s 2;
   if not, stop and report). The two-group DESeq2 step does not fit three conditions: produce
   counts and DESeq2-normalised counts per sample instead, and skip the test.
2. hcp2 (PP_4082) and hcp3 (PP_2615): per sample, sense and antisense, all reads vs MAPQ ≥ 10.
   Reproduction check against the earlier audit (R2 reads, MAPQ ≥ 10, proper pairs;
   sense/antisense for hcp3): SRR38883650 1/42, SRR38883649 4/59, SRR38883648 5/127,
   SRR38883647 4/121, SRR38883646 0/56, SRR38883645 0/92. Use the same read definition when
   comparing.
3. tssM3 / PP_2628: the T3 fragment classes and coverage profile per sample, plus sense and
   antisense counts for PP_2627 and PP_2628. Is there antisense signal at the tssM3 3′ end here,
   and does it follow PP_2628 expression across the six samples?
4. `results/GSE333645/SUMMARY.md` with these tables and a few plain sentences.

**Report to the owner (Turkish, short, after T4)**
- T2: per contrast, whether PP_2628 rises with tssM3; which studies turned out stranded.
- T3: what the fragment classes and the coverage profile say about read-through.
- T4: hcp2/hcp3 multi-mapping and sense/antisense; whether the tssM3/PP_2628 pattern is there.
- Anything skipped, failed or uncertain.

## T9 — the other two K3 patterns: do they survive strand-aware counting?  (DONE 2026-12-17)

**Why.** Of the three K3 patterns in João's package, the "tssM3 only" one turned out not to be
tssM3 mRNA (T2, T3). Two patterns are left, and both rest on the same unstranded counts:
- **both units up** — ALE GalactoseA6 and HNS_protein ΔturA. These are the main support for an
  internal promoter around PP_2624/PP_2625.
- **unit B only** — NaCl, in two independent studies (GSE85475 at 7 and 60 min, GSE322955),
  with the peak at tssB3 (PP_2624) itself.

K3 unit A (PP_2625–2627, + strand) and unit B (PP_2610–2624, − strand) are on opposite strands,
and in GSE333645 8 of the K2/K3 genes look expressed only through antisense reads (T6), so an
unstranded count can produce either pattern without any sense transcription. T8 did the
sense-only unit ratio for the six datasets already processed; these studies were not among them.

Contrasts, their SRX and João's values: `config/remaining_patterns_contrasts.tsv`.
19 new samples: GSE85475 9 (SRX2012748–2012756), GSE322955 4 (SRX32368478, 32368479, 32368486,
32368487), ALE 2 (SRX8894565, SRX8894566), HNS_protein 4 (SRX7584765, 7584773, 7584775,
7584787). João's log2FC is log2((mean TPM cond + 1)/(mean TPM ctrl + 1)) minus the genome-median
shift: compare direction and rough size, not exact values.

**Steps**
1. Resolve each SRX to runs and library layout with the ENA portal API, as in T2, and write
   `config/remaining_patterns_samples.tsv`. An SRX with several runs is one sample.
2. Process study by study into `results/<study>/` with the existing pipeline (one sample at a
   time; FASTQ deleted after the BAM). Count at -s 0/1/2 and call strandedness per study.
   **If a study really is unstranded, say so and stop there for that study**: sense and antisense
   cannot be separated, so its pattern can be neither confirmed nor refuted. That is a result,
   not a failure.
3. PyDESeq2 per contrast (settings as in T1/T2) at -s 0, and at the called strandedness when the
   study is stranded.
4. For every stranded study: sense and antisense counts for all 18 K3 genes, the 15 K2 genes and
   PP_2628; `pipeline/unit_ratio.py` for both clusters (extend `results/unit_ratio/`, don't
   overwrite the six studies already there); `pipeline/readthrough.py` where paired-end; and
   `pipeline/t7_signals.py`, to see whether the antisense RNA at ~3,005.2–3,005.5 kb is present
   here too.
5. `results/remaining_patterns/SUMMARY.md`: per contrast, João's value next to ours at -s 0 and
   at the called strandedness, per gene and per unit, with the antisense share; the unit ratio
   unstranded vs sense only; and for the NaCl contrasts tssB3 (PP_2624) separately, since that is
   where their peak sits.

**Two things to be careful about**
- **SRX2012748** is the shared control of both GSE85475 contrasts and is a known bad run:
  45.77 % alignment in João's processing, 48.05 % in the owner's. João excluded it, so his
  GSE85475 contrasts are 3 v 2. Report its alignment rate from our own run, and give the
  contrasts both with and without it.
- **ALE1 is a cross-study contrast**: a galactose-evolved isolate (SRX8894565/66) against the
  GSE149827 WT glucose M9 samples (SRX8245718–21), which are already processed in
  `results/GSE149827/`. Reuse those counts rather than re-running them, and state in SUMMARY.md
  that condition and control come from different studies and differ in carbon source as well as
  in strain, so the contrast is confounded.

**Reading the result** (state it per contrast): both units up in sense reads → the internal
promoter reading holds; up only in unstranded counts and flat in sense → it was antisense, like
tssM3. Same for unit B and for tssB3 in the NaCl contrasts.

**Report to the owner (Turkish, short)**
- Which studies are stranded and which are not.
- Per contrast: does the pattern survive in sense reads?
- What this leaves of the internal-promoter idea at PP_2624/PP_2625.
- Anything skipped, failed or uncertain.

## T10 — controls for the two "both units up" supports  (DONE 2026-12-21)

**Why.** T9 left the "both units up" pattern resting on two contrasts that cannot carry it:
ALE1 is cross-study, and HNS1 is unstranded. Both of João's contrasts also turn out to be
mis-designed in a way that is fixable from the same BioProjects, at the cost of 16 more samples.

**What the metadata says** (ENA, 2026-12-19):
- **PRJNA655507 (ALE)** has **no wild-type sample at all**. All 14 runs are engineered,
  adaptively evolved isolates in two backgrounds: `KT2440 galETKM` (lineages A5, A6, A8) and
  `KT2440 xylD` (lineages A1-A4). So T9's ALE1 — A6 against GSE149827 WT glucose M9 — differs in
  strain engineering, evolution, carbon source *and* study/batch: four variables, not three.
  There is no same-study WT control to be had. What the study does offer is **sister lineages in
  the same batch**, which controls everything except the evolution trajectory.
- **PRJNA602340 (HNS)** has 28 runs covering turA, turB and pmr deletions, with and without
  pCAR1, in log and stationary phase. João's HNS1 compares KT2440(pCAR1) ΔturA against KT2440
  **without the plasmid**, so it changes the plasmid and the deletion at once. The study contains
  the missing arms, giving a **2x2 factorial in log phase** (turA x pCAR1, n = 2 each).

**New samples** (`config/controls_samples.tsv`, 22 rows = 6 already processed + 16 new):
ALE 12 (SRX8894553-560, 8894563, 8894564, 8894567, 8894568); HNS_protein 4 (SRX7584771,
7584777, 7584789, 7584791). Contrasts: `config/controls_contrasts.tsv`.

**Steps**
1. Process the 16 new samples with the existing pipeline into the two existing study
   directories; recount each study at -s 0/1/2 and re-call strandedness with the larger n.
2. PyDESeq2 (settings as in T1/T2) for the seven contrasts:
   - **H1** turA_pCAR1 vs WT_pCAR1 - the turA effect with the plasmid in both arms.
   - **H2** turA_noplasmid vs WT_noplasmid - the turA effect with no plasmid in either arm.
   - **H3** WT_pCAR1 vs WT_noplasmid - the plasmid effect alone.
   - **H4** turA_pCAR1 vs WT_noplasmid - João's HNS1, the diagonal, for comparison.
   - **L1** galETKM_A6 vs galETKM_A5+A8 - is K3 specific to the A6 lineage?
   - **L2** galETKM vs xylD - the two engineered backgrounds against each other.
   - **L3** galETKM_A6 vs xylD - A6 against the other background.
3. Per gene and per unit for K3 and K2, as in T9, plus the unit ratio where the study is
   stranded. HNS_protein is unstranded, so report it at -s 0 only and say so.
4. **Coverage-shape test for the unstranded library.** Strand cannot be recovered, but position
   can: a sense transcript covers the gene body, while the two known antisense sources sit at
   fixed places - PP_2628 read-through over the tssM3 3' end, and the ~200 nt antisense RNA at
   3,005,230-3,005,455 (T7). Bin coverage over the K3 region, take the condition/control ratio
   per bin, and ask where the gain sits. **Validate the test on GSE281821 with the strand
   hidden**, where the answer is known from T3: if the method does not call that case antisense,
   it is not trustworthy on HNS_protein either.

**Reading the result** (state it per contrast): if the K3 rise survives H1 and H2, turA
represses K3 and the "both units up" pattern has a real cause; if it only appears in H3 or H4,
it was the plasmid or the mis-matched control. For ALE: if K3 is up in L1, it belongs to the A6
lineage; if it is flat in L1 but up in L2/L3, it belongs to the galETKM background; if flat in
both, T9's ALE1 was a cross-study artefact.

**Report to the owner (Turkish, short)**
- What the two mis-designed contrasts were actually comparing.
- Per contrast: does the K3 rise survive a matched control?
- What this leaves of "both units up" and of the internal-promoter idea.
- Anything skipped, failed or uncertain.

**Result** (`results/controls/`: SUMMARY.md, NOTES.md, gap/GAP.md, shape/SHAPE.md,
ceiling/CEILING.md). The two halves answer opposite ways, so the decision rule above has no
single branch for them.

**Revised 2026-12-21 after an adversarial check** (4 agents over the tables, the ALE half, the
new tools and completeness). Four claims in the first write-up were wrong or overstated and are
corrected in `results/controls/NOTES.md` section 5; two pipeline bugs were found and fixed. What
changed in substance:
- Three ALE contrasts were missing and are now run. **L4** (galETKM_A5+A8 vs xylD, i.e. the
  background with A6 taken out) is flat at K2/K3, which closes L2 and L3: neither was evidence
  independent of A6. **L5** (A5 vs A8) and **L6** (xylD_A1 vs A2+A3) are the matching placebos
  and are flat at K2/K3 while moving 33.2 % and 11.6 % of the genome.
- **The gap argument was replaced by a direct measurement.** `pipeline/gap_promoter.py` profiles
  both gaps by strand: in A6, minus-strand coverage is confined to the K3 gap's left third and
  plus-strand coverage to its right third, turning over at 3,001,024 and 3,001,314. K2's 274 bp
  gap repeats it in the same samples (4,601,904 and 4,602,144).
- **Unit B's promoter is salt-inducible in a wild type.** GSE85475 NaCl reaches K3 unit B 0.689
  x the median gene at 0.82 sense share (A6: 0.708 at 0.81) and turns over at the same position;
  GSE322955 NaCl repeats it. What distinguishes A6 is **unit A**, not unit B.
- **K1 is now in every table.** It rises in L1 too (+3.80, 18/22), so A6 is a trans-acting
  change, not "an activation at the K3 gap". L6 lifts K1 while leaving K2/K3 flat.
- The HNS ceiling test was broken (two different denominators) and is rebuilt; the interaction
  term, said to be unresolvable, is estimable and is a trend (+0.84 on K3 unit B, 1/15 genes).

- **ALE: survives, and larger than T9 could see.** In L1 — A6 against its own sister lineages,
  same engineered background, same batch — every one of the 18 K3 genes is significantly up on
  *sense* reads (+3.18 to +6.85; unit A median +5.85 3/3, unit B +4.80 15/15), and K2 with it.
  K3's excess over its 25-gene flanks is +2.80, the 99.9th percentile of all 18-gene blocks.
  Only A6 of the seven lineages does this: K3 unit B sense level 0.68-0.79 x the median gene
  against 0.023-0.036 in the other six, with the sense share rising from 0.15-0.27 to 0.79-0.84.
  The 326 bp divergent gap gains +6.19, more than either unit it separates, while PP_2628 moves
  +0.50 - an activation at the shared intergenic region, not read-through.
- **HNS: does not survive; the plasmid carries it.** ΔturA alone (H2) leaves unit B flat
  (-0.05, 0/15). Fitted as the 2x2 it is (`~turA + plasmid`, factorial.tsv), the plasmid main
  effect on K3 is +1.48 unit A / +1.07 unit B against turA's +0.72 / +0.46. H4 = H1 + H3 by
  construction (Pearson 1.0000), so Joao's contrast is the two effects added, not a third
  observation. K3's excess over its flanks is only the 78th-91st percentile, against 43 % and
  62 % of the genome being significant in H1 and H4. Everything here is unstranded.
- **Strand, for the unstranded study**: `r53` (shape) now calibrates over 28 groups from 9
  studies, Spearman +0.96, leave-one-study-out RMSE 0.075; the four HNS arms sit at 0.24-0.41
  sense share but their bands overlap, so they cannot be ordered. The new level bound
  (`ceiling/`) does not decide HNS: every arm is at 0.07-0.20 of the antisense-only ceiling.
- **Pipeline fixes found on the way**: `count.sh` reused a count table when a study gained
  samples (results/HNS_protein kept the four T9 samples after four new arms were aligned);
  `coverage_shape.py` took its calibration studies from a hard-coded contrast list, so GSE85475
  never calibrated it; the T7 fragment-end test was published against a uniform null, which is
  the wrong one - the measured sense/antisense rates (1.1 % and 30.0 % on both ends) put the T7
  RNA at ~2 % of the HNS window, 33 % of ALE's and 68 % of GSE333645's.

## Done


- **SeqHub tracks — strand-split coverage over the regions proposed to Joao.** (2026-12-30)
  Joao agreed the three regions in `docs/email_to_joao_draft.md` were the right places to look,
  but there was nothing to load. The BAMs of six of the nine studies behind them are gone from
  this VM; `data/cache/` (written by `cache_locus.py`) turned out to hold exactly what a track
  needs, so nothing was re-downloaded. `pipeline/seqhub_tracks.py` -> `results/seqhub/`:
  82 bedGraphs (9 stranded studies, 95 samples, 41 groups), per-base tables, an overview and a
  focus figure per window, and five computed audits.
  **What the tracks show.** (1) R1: minus-strand depth crosses the 77 bp gap into tssM3 in all
  nine studies, and the step at the PP_2628 boundary splits exactly by layout — the 4 sharpest
  are the 4 single-end studies (0.212-0.429), the 5 smoothest are the 5 paired ones
  (0.021-0.055), so a smooth crossing is partly fragment depth, not biology. (2) R2: the
  plus-strand block at 3,005,146 is in GSE287362 alone; the minus-strand 5' edge recurs at the
  same two clusters across independent studies. (3) R3: in GSE333645 both hcp genes are read
  almost entirely antisense (0.958-1.000) — but that is the most extreme of the nine, and
  GSE214391 is sense-dominant over hcp3 in every group (0.297-0.350). The CLAUDE.md warning is
  about the studies where it applies, not a property of the locus.
  **Audited by four lenses with adversarial verifiers: 13 confirmed, 19 overstated, 6 refuted.**
  Fixed: all 82 bedGraphs stepped backwards twice (regions written in declaration order, so
  bedGraphToBigWig/tabix/igvtools would refuse them); `:g` cost the third decimal on 235 values
  and would have emitted scientific notation above 1e6; the README claimed a GFF check it never
  ran; "only roughly comparable between studies" was wrong (a within-study size factor applies
  no cross-study correction at all); "would need the BAMs back" ignored the three studies whose
  BAMs survive; the one-gene strand check was replaced by one over every sample and all 94 genes
  in the cached windows, both strands (worst sense fraction 0.669, no inversion anywhere);
  R2 was widened to 3,005,060-3,005,620 so T7's own flanking windows are on screen; the single
  mark at 3,005,450 became the two real end clusters. `tests/check_seqhub_tracks.py` holds both
  bedGraph conventions and was confirmed to fail on each reverted defect.
  **Corrected elsewhere:** `results/t7_signals/NOTES.md` said the antisense RNA is raised
  "1.15-4.13x" when its own table showed 1.0 (true group-mean minimum 0.965, and 4 of 38 samples
  sit below 1), and that plus-strand coverage stays raised "up to about 3,005,600, at roughly
  10x" when past 3,005,500 only the 24 h solid group holds (2.9x; the 12 h group falls to 0.4x).
  Both corrections also went into the unsent email draft.
  **Still open:** the tracks are MAPQ >= 10 only, so the unfiltered half of the hcp argument is
  not in them, and the filter blanks up to 227 nt of the 259 nt the two hcp genes share exactly
  (computed from the genome here; GSE333645, GSE149827 and ALE have long enough fragments that
  it blanks nothing). No deduplication anywhere, so the R2 block's duplicate origin is still
  open. No study in the set is paired-FR, so that limb of `strand_of` has no data behind it.

- **T11 — does pCAR1 raise K3 through Pmr, or through its mass?** (2026-12-28) All 28 runs of
  PRJNA602340 processed; strandedness called `-s 0` from the counts (every sample's s1/s2 split
  0.498-0.501). Pre-registered in `docs/T11_prereg.md` before any run was downloaded; scored by
  `pipeline/naps_panel.py` into `results/plasmid_nap/`.
  **Verdict on P1 (Delta-pmr(pCAR1) vs WT(pCAR1), log phase): M2.** Unit B median +0.524 over
  all 15 genes, +0.636 over the 9 that survive independent filtering — far above the M2
  threshold of -0.30 and above addendum 1's like-for-like -0.345, so both readings agree.
  Deleting pmr does not undo the plasmid's effect on K3. The verdict survives every deflation
  tried (local baseMean window +0.242, protein-coding renormalisation +0.534, excess over the
  matched band +0.269, all four single-replicate pairings +0.254 to +0.944). The
  pre-registration had discounted an M2 reading in advance as the expected one.
  **What it does not establish.** The unit does not merely fail to fall, it rises — but that
  reading is post-hoc and does not survive an honest error model: competitive p 0.063 against
  baseMean-matched 15-gene windows, and +0.544 with 95% CI [-0.30, +1.39], p = 0.11 at the real
  unit of replication (n = 2 vs 2, unit B as one feature). The log-phase arms also differ in
  growth state (r-protein share of mRNA 10.5 % in WT_pCAR1_log against 6.5 % in pmr_pCAR1_log),
  and P1's control arm clears the antisense ceiling on only one of four set/read-filter
  combinations. Stated as a lead, not a result.
  Other findings: turB identified from the counts alone as **PP_3765**; host silencers are DOWN
  in the Delta-pmr arm (turA -1.05, padj 4e-05) but without the paralogue surge the
  pre-registration fixed as the readout for a TurA deficit; L1s has the largest unit B median in
  the matrix (+1.371) but its plasmid-free arm is sub-ceiling, so control 3 forbids a conclusion
  from it. Audited by six independent lenses (29 confirmed defects); see
  `results/plasmid_nap/NOTES.md` for every correction and what it changed.
- **T15 — the wet-lab request. DONE 2026-12-25** (`docs/T15_wetlab_request.md`). Written, then
  audited by four adversarial lenses: 52 findings, 35 survived a refutation pass, and every
  consequential one was reproduced by hand before being applied. The first draft did not
  survive its own audit, and the errors all ran one way - they made the case look stronger.
  The framing changed, not just the numbers. The draft asked the bench to distinguish an
  elongation wave from a short terminated transcript, on the strength of a "promoter-proximal
  end up 13-28x, distal flat" gradient. Per gene there is no gradient: tssB3 is +4.865 and
  PP_2623, 626 bp downstream, is -0.151 at baseMean 3.1. Nine of fifteen unit B genes have no
  padj at all. The "proximal 12.6x" was a two-gene bin in which tssB3 was diluted by a flat
  neighbour. The draft also asserted there is no time point between 7 and 60 min with K1 flat,
  three lines under its own table showing a 30-minute arm with K1 at 0.90x and the distal genes
  at 1.2x - so the public data already has that point, and it argues the operon does not come
  up. Unit B is 16.7 kb, not 13, so a wave crosses it in ~7 min and reaches the first distal
  gene in ~1 min: by any practical sampling time it would have passed. The request is now built
  on three questions the data cannot answer - is the signal a real transcript or amplification
  of a few molecules (no UMIs; the 7-minute reads sit on the 0th-3rd percentile of distinct 5'
  positions), is the gap a start site or a processing site, and does anything past tssB3 ever
  transcribe. 39 libraries as specified (51 with a no-salt sample at every time point), 15 in
  the minimum version. *(Corrected 2027-01-01 from "36 ... 12": the request's own §5 and §9
  were re-counted after it was written, when the vehicle controls were separated out and the
  Northern blot was made the first item of the minimum version. This entry had the pre-
  correction totals.)* Numbers corrected: the
  toluene arm's level is 0.1522, not 1.467 (that was the contrast's standard error quoted as a
  level, and it was the stated justification for a 12-library arm); GSE85475 is single-end at
  11-16 M reads, not 5-7 M pairs, so the depth advice built on it was too low for the question
  it was for; the eleven negatives run 0.007-0.125, since 0.152 is the toluene arm the same
  draft called positive; the 5' position is good to 56 bases, not ten; A6's 1.5641 is second to
  the 60-minute arm's 1.9588, an error this repository had already corrected once. Restored
  caveats it had dropped: 60-69 % of reads credited to tssB3 at 7 min have their midpoint
  outside the gene (stricter counting takes 1.044 to ~0.39), no UMIs, and "promoter" is
  shorthand. Protocol fixes: sealing the toluene flask would oxygen-limit an obligate aerobe
  and would not define the dose anyway; the medium is specified as M9 + glucose because LB
  carries ~170 mM NaCl and its control sits at 0.2897; 7 min is back in the grid so a new point
  matches the public arm; TAP was discontinued ~2017, so RppH or template-switching is named.
  Section 10 of the document lists every change; section 11 says what still would not be
  settled, including that a negative on the third question means RNA-seq has gone as far as it
  usefully can and the next step is protein.
### T12 — why does the A6 lineage switch K2 and K3 on? (2026-12-23)

**Not answered, but narrowed, and one half of an earlier claim in this file was wrong.** This
entry said "no structural evidence is reachable from these BAMs (bowtie2 ran end-to-end, so
there are no soft clips)" and "a variant is therefore a wet-lab question (or a request to the
authors)". The first half still stands and this scan does not overturn it: no rearrangement,
insertion element, duplication or large deletion is visible here either. The second half was
mistaken, and that was my own conclusion: the RNA-seq reads cover point mutations in expressed
genes. `pipeline/ale_variants.py` pileups the six
galETKM libraries and calls positions where one lineage is near-fixed for a non-reference
allele and both others are reference. 4,014,414 positions had usable depth in all six — 65 % of the chromosome, and **the missing
third sits on the loci this task is about**: 13.2 % of K3 and 23.3 % of K2 were scannable, and
ZERO bases of the K3 unit-B promoter gap (0/326), tssB3 (0/504) or the K2 gap (0/275). mvaT, by
contrast, is 100 % scannable (`results/algu/ale_scan_footprint.json`).

**But that is a limit of the scan, not of the data, and I first wrote it as both.** The filter
needs ≥10 reads in all SIX libraries, and A5/A8 have none there because the locus is off in
them. A6's own libraries read the whole 326 bp gap and all 504 bp of tssB3 (minimum depth 5 and
18 across every base) and find them **reference** — worst non-reference fraction 0.053 and
0.061. So a fixed point mutation or small indel in A6's K3 unit-B promoter is **excluded by
data already on disk**, not merely undetected. Caveats: RNA-seq reads only what A6 transcribes,
so this says nothing about A5/A8's silent promoters, and a large structural variant further
upstream would still be invisible.

**The scan is credible, for a reason nobody designed.** 5 of the 19 differences across the
three lineages fall within 5.5 kb of each other, inside **PP_1015-PP_1019** (all plus strand),
a carbohydrate ABC transporter and porin — and all three lineages are in them, A5 with a
nonsense codon. They were counted in the wider band 1,150,000-1,170,000, which also holds *edd*,
*gltR*, *zwf*, *pgl* and, convergent with PP_1020 on the minus strand, the regulator **HexR**.
The window was found rather than predicted, so the Poisson tail on it is not a p-value;
permuting the 19 positions — drawn from the scannable footprint, not the chromosome — gives
p = 5e-06 for "any 20 kb window collects five" and p = 0.007 for "all three lineages coincide". Lineages evolved on sugars converging on a sugar uptake operon is adaptive
evolution, not a mapping artefact.

**The lead: mvaT (PP_1366) missense G99D in A6, in neither sister.** MvaT is an H-NS-family
silencer of horizontally acquired AT-rich DNA; K2 and K3 are that kind of locus. Four strands of
support were assembled and three failed their own controls. The 46 gained genes rise in the mvaT
deletion (+0.186 against all genes) but NOT against an expression-matched null (p = 0.053) —
the set was selected for being off in six lineages, i.e. for low expression. The 46 genes are
also 23 runs of adjacent same-strand genes (20 allowing a one-gene gap), not 46 independent
points; **that collapse alone does NOT kill H2** (p = 0.016). Nor does the expression matching
resolve it: under both controls H1 (<1e-4) and H3 (0.0003-0.0006) survive at either threshold
but **H2 straddles 0.05** — 0.119 on adjacent runs, 0.0215 allowing a gap, and nothing in the
biology picks between the two groupings. I have been wrong on this row twice in opposite
directions; the second time because the null drew single genes while the target was a median
over blocks, making the test too conservative.
mvaT's own transcript is ~2.6x up in A6, which looks like lost autorepression until you notice
it is only the 92nd percentile of shifts in that lineage, with 786 genes moving further. What
survives: the gained genes are genuinely AT-rich (median GC 59.9 % vs 62.6 %, p = 0.0030 against
an expression-matched null; expression and GC correlate at only +0.066 here). That says A6's new
genes are the kind of DNA an H-NS-family protein silences - it does not name mvaT, and KT2440
has others, turB included.

**For it, once the right contrast is used — I first read this backwards.** The HNS study's
`turA` IS PP_1366. I drew a negative from H2 (deletion, no plasmid) and called it decisive.
H1 is equally a single-variable turA contrast (the plasmid is in BOTH arms, so it cancels), and
there the deletion RAISES K3 unit B: +0.786 median, 9/15 significant, tssB3 +1.07 at padj 0.0042.
H2's silence is not a result: its unit-B genes sit at baseMean 29 against 105, tssB3's 95 % CI
is 0.75-3.29x (it cannot exclude a 3x rise), and — decisively — both H2 arms sit BELOW this
repo's own K3 unit B antisense ceiling (0.73-0.89x of the 95th percentile 0.1607; 0.63-0.77x of
the strict maximum 0.1853), so antisense alone accounts for everything it measures. H1's arms
clear it (WT 1.10-1.30x, ΔturA 2.10-2.11x).

**Only ONE of the five contrasts passes both controls, though.** Priced against the rate of
up-significant genes in unit B's own baseMean band, and against K1 (the functional cluster A6
does not switch on): H1 passes both — 9/15 beats a 23 % background at p = 0.002, and unit B
beats K1 at p = 0.0004. **The turA main effect passes neither** (3/15 IS its 15 % background,
p = 0.40; indistinguishable from K1 at p = 0.67), so quoting its tssB3 +0.918 as a second
supporting analysis was wrong — it is a single-gene result. The plasmid's own effect passes
both, more strongly than turA. And the **turA × plasmid interaction**, on disk since T10 and
never cited, is the contrast that would say whether turA's effect needs the plasmid — which
matters because A6 carries none. At padj 0.58, CI -0.57 to +1.54, it settles nothing:
plasmid-dependence is neither shown nor excluded, and the inference to A6 rests on it.

**The magnitude gap is real but was overstated threefold.** I compared A6's 27x against the
knockout's ~2x — but 27x is a SENSE-only ratio (fc_s2) and the HNS study is unstranded, so ~2x
is all-reads. Like for like, A6's unit B is **5.4x**, not 27x. This is the same sense/antisense
confusion the antisense-ceiling argument above turns on, made one paragraph later.

**And mvaT is not alone.** The plasmid's own main effect on this unit is larger than turA's
(+1.07 vs +0.46), and **KT2440 carries five MvaT/MvaU-family silencers** (PP_0017, PP_1366, PP_2947,
PP_3693, PP_3765). Deleting turA makes three of the others rise 3.3-5.9x (padj 3e-13, 2e-15,
1e-05) in both deletion contrasts, so even H1 measures "one silencer gone, three surging" — a
floor on what losing the family does. A6's family levels (1.06-2.56x) show no such compensation,
which is what a still-transcribed missense able to join a complex would look like. Hypothesis,
not result.

**mutS V671G is a second lead and it does not hold up.** A6 carries 10 differences against 5
and 4. I first quoted Poisson P(X>=10 | lambda=4.5) = 0.017, which treats a lambda estimated
from two sisters as known and is anti-conservative — its tell is that cleaning the data made
the p-value smaller. The exact conditional test, binomial(19, 1/3), gives **P(X>=10) = 0.065**:
not significant, before even charging for picking the test after seeing the number. Every lineage fixes a handful, so
one of A6's ten landing in an interesting gene is not by itself surprising.

Also in A6: gacA/uvrY M20K and PP_2907 G188R (the response regulator that is 8.9x up in A6
with its kinase PP_2906 10.7x up). Neither was pursued.

What would settle it is a clean experiment, not more of this data: the A6 mvaT allele moved
into a wild-type background, or vice versa. `results/algu/REGULON.md`, `ale_variants.tsv`.

Reachable without wet lab, and now worth doing (see T11): PRJNA602340's four log-phase `turB`
runs. turB is the second MvaT/MvaU-family paralogue perturbed in that study, so a turA/turB
comparison is the closest this data gets to asking whether removing more of the family does
what removing one does not.

### T14 — is the toluene response of unit B a solvent response? (2026-12-23)

**No.** The arm mounted no solvent response at all, and neither did the salt arms, so unit B
is not downstream of a membrane-stress signal shared between them: T13's osmotic-specific
verdict is not threatened by this arm. Rules fixed in `docs/T14_prereg.md` before any efflux,
solvent or membrane number was read; scored by `pipeline/solvent_panel.py`; written up in
`results/solvent/NOTES.md`.

- Rule A does not fire: ttgABC is +0.183 in the toluene arm, padj 0.998 for all three
  subunits. Not a detection failure - every subunit is detected in all 95 stranded libraries,
  minimum 21 reads, no zeros.
- Rule B fires in no salt arm. GSE85475's pump goes significantly DOWN (-0.680, -0.870);
  GSE322955's rises 1.74x, significant in all three subunits but short of the 2x cut. So the
  rule turns on sign disagreement between labs plus insufficient magnitude, not on flatness.
- Rule C is borderline and unstable: rho 0.384, a leave-one-study-out range of 0.322-0.508,
  0.41 at MAPQ>=10 (would fire), 0.038 under Pearson. Its pre-registered null was also the
  wrong size, so the percentile fell from 99.25 to 98.65-98.79 when matched.
- Rule D does not fire: citrate level 0.076 against the 0.30 cut, on exactly the 16-read
  floor; its +2.552 log2FC is not significant (CI [-0.54, +5.65]) and was not blind.
- The arm itself is a nutrient shift: the quietest contrast of the four (3.2 % of genes),
  ribosomal proteins flat, largest movers the fructose PTS operon PP_0793-0795. The succinate
  leg did not survive verification. KT2440 carries no toluene catabolic route at all.
- Two independent arguments against a membrane reading: the panel already contains an arm the
  submitters themselves call "membrane (IP-imipenem) stress", and unit B is flat in it; and
  the salt arms' own membrane response is a different one (clsB +7.155).
- A four-lens adversarial pass (8 agents) found 16 surviving issues, including two false
  statements of mine - that GSE85475 records no salt dose (it records 3 %, ~513 mM) and a
  wrong ttgABC level range - plus corrections reaching back into T13's notes. All folded in.

**Open afterwards:** the exposure geometries are not matched (the toluene arm is a grow-through
harvested at mid-log, the salt arm a 30-minute shock), so rule A tested the steady state only;
and the evolved ALE GalactoseA6 lineage sits at level 1.5641 with no challenge at all, which
no rule here can address.

Original task description:

- **T14 — is the toluene response of unit B a solvent response?** T13 found the mixed-carbon
  arm (succinate + fructose + toluene, 2 g/L each) firing the same unit B promoter at the same
  base, 3,001,084, at about half the level salt reaches - rank 2 of 5605 on log2FC, the largest
  rule-3 margin in the panel, but level 0.1522 against a 0.30 cut. P. putida's solvent response
  is well characterised (ttgABC and the other RND efflux pumps), so the cheap test is whether
  that arm's transcriptome looks like a solvent response and whether unit B tracks the efflux
  regulon across the studies already on disk. If it does, "osmotic-specific" becomes
  "membrane-stress-specific", which is a different and more interesting claim. Nothing new to
  download. `results/stress_panel/NOTES.md`.

- T13 — is the K3 unit B promoter osmotic-specific? (2026-12-22). **CONFIRMED.** 16 arms from
  two independent studies, pre-registered in `docs/T13_prereg.md` before the data landed and
  scored in code by `pipeline/stress_panel.py`. 3 of 3 osmotic arms meet the rule; 0 of 11
  non-osmotic stress arms do, and all eleven have an exact Poisson 95 % upper bound below the
  0.30 cut, so they are negative whatever their depth. Both arms that double as a control
  (trace-element-free M9 0.0210, CAMHB 0.0499) stayed quiet, so nothing is uninterpretable and
  the MEDIUM alternative is out. The claim rests on the 7-minute arm and the independent-lab
  arm: there unit B rises 28x and 23x while K1 (0.98x, 0.90x) and unit A do not move. At 60
  minutes the whole T6SS locus is up (K1 6.62x, unit A 5.15x), so that arm cannot carry the
  promoter claim alone. The gap transition sits at 3,001,044-3,001,084 in all four arms that
  show one, across two labs and two methods. At 7
  minutes tssB3 is the 2nd most up-regulated gene of 5615, while the whole compatible-solute
  regulon is flat and rpoS is down - not a general osmotic or RpoS response. "Mixed carbon"
  turned out to be succinate + fructose + **toluene**.
  *(Two corrections, 2027-01-01, both of claims this entry still carried after the files behind
  it had moved on. (1) "and is blank in every quiet condition" is removed: those groups were
  never examined and found blank, they were never examinable - 32 of the 41 K3 groups record
  `minus_turn_why = too few fragments` against a floor of 20, and only one records `profile
  never rises` (`results/stress_panel/NOTES.md` lines 140-149, itself corrected at T14). The
  defensible sentence is "of the groups with enough fragments to measure, the turn appears in
  the salt arms and the mixed-carbon arm". (2) The mixed-carbon arm was described here as "a
  solvent exposure, a real weaker input to the same promoter". T14 then tested exactly that and
  it does not hold: ttgABC mean log2FC +0.183, no member over the cut, and the arm's level is
  0.1522 against a 0.30 cut - see `results/solvent/PANEL.md`. The clause is removed rather than
  softened, because T14 is the test of it.)* `results/stress_panel/{PANEL.md,NOTES.md}`.
- T1 — GSE281821 recount with strandedness check (2026-12-02). Reverse stranded (-s 2); the
  earlier -s 0 run reproduced exactly at `-t gene`; tssM3 'up' was antisense; hcp2, hcp3, Tke4
  down more strongly at -s 2. `results/GSE281821/SUMMARY.md`, `NOTES.md`.
- T2 — tssM3-only contrasts (2026-12-02). All four studies are stranded (GSE287362 forward,
  the others reverse). P013, P016, P020, P021: tssM3 up with PP_2628 up (+1.4 to +3.9), and the
  rise is antisense (sense +0.25 to -0.44) -> read-through. P025, P026 (GSE287362): PP_2628 flat;
  the tssM3 rise is one sense read stack at 3,005,146 (66-68 % of reads; without it +0.31/+0.50).
  `results/tssM3_only/SUMMARY.md`. Pipeline now handles single-end and multi-run samples.
- T3 — read-through test in GSE281821 (2026-12-02). Minus-strand coverage continues across the
  PP_2628 stop and fades within ~1 kb of tssM3; stop-crossing fragments scale with PP_2628
  (ratio 0.107 WT vs 0.102 ppGpp0) -> read-through. `results/GSE281821/NOTES.md` section 8.
- T4 — GSE333645 (2026-12-02). -s 2; audit reproduced exactly; hcp2/hcp3 ~98 % antisense,
  ~40 % of antisense pairs kept at MAPQ >= 10; tssM3 antisense follows PP_2628 (highest in RBDO),
  plus a PP_2628-independent antisense component. `results/GSE333645/SUMMARY.md`, `NOTES.md`.
  The Colab notebook is marked as superseded.
- T9 — the other two K3 patterns (2026-12-17). The sense signal is real — nothing collapses the
  way "tssM3 only" did — but the patterns are not what their labels say. tssB3 (PP_2624) is the
  one robust result: up +4.86 to +6.29 on sense reads in all three NaCl contrasts (antisense
  3-12 %), in two independent studies, and the most responsive K3 gene in three of the four
  testable contrasts. Per contrast, genes significantly up on sense reads out of those tested:
  P011 unit A 3/3, unit B 15/15 (the whole locus, and K2 rises as much; 48 % of all genes move
  more than twofold); P012 0/3 and 2/11 (tssB3 and PP_2611 only); P031 1/3 and 2/13 (tssB3,
  tssC3, tssM3 only); ALE1 3/3 and 15/15, but cross-study and again not K3-specific; HNS1
  untestable, HNS_protein is unstranded. PP_2628 is flat or falling on sense reads in all four
  testable contrasts, so there is no read-through inflation; in ALE1 it shows the mirror effect
  (+0.96 at -s 0, antisense +4.19, sense +0.02). hcp2 in P011 does not survive MAPQ >= 10
  (+2.64 -> +0.91, ns), hcp3 does. SRX2012748 confirmed bad on a second axis (48.07 % alignment
  and no strand preference); excluding it changes little. The divergent internal-promoter reading
  at PP_2624/PP_2625 is now poorly supported (its two supports are untestable and confounded);
  a promoter just upstream of tssB3 on the B side gains support. `results/remaining_patterns/`.
- T7 — two signals inside tssM3, checked in all six stranded datasets (2026-12-13; chosen by
  the owner from the backlog). The sense stack at 3,005,146 occurs only in GSE287362 (solid
  surface; weaker in 24 h liquid). The minus-strand signal is a discrete ~185-225 nt antisense
  RNA (5' ends 3,005,438 / 3,005,451-456, 3' ends 3,005,229-233 / 3,005,270-273), present in all
  six datasets and not following PP_2628. `results/t7_signals/SUMMARY.md`, `NOTES.md`.
- T8 — sense-only unit ratio for K2 and K3 (2026-12-17; raised by João). log2(unit A per kb /
  unit B per kb) across the six stranded datasets, unstranded vs sense only. K2: the condition
  effect is stable (no sign flips in 9 contrasts). K3: 3 of 9 contrasts flip sign, the largest
  change being GSE149827 evolved vs WT (+1.56 unstranded -> -0.42 sense). **Corrected by T9**:
  with the four contrasts T9 added, K2 has no sign flips in 13 contrasts and K3 flips 3 of 13;
  the PP_2628 correlation reported here (Spearman -0.75 on the signed change, n = 7, not on its
  size) does not survive them (Spearman -0.05, Pearson -0.42, n = 11), because the antisense
  background over unit B shifts the ratio on its own. What holds is the direction: in 11 of the
  13 K3 contrasts an unstranded ratio overstates "unit A up". `results/unit_ratio/`.
- T6 — T6SS heatmap for GSE333645 (2026-12-13): 59 targets, João-style log2FC from unstranded
  and sense-only counts, sense TPM and antisense share. K1 is the only expressed cluster (RBDO:
  tssB1/C1/E1 up, Tke2/Tke3 down); K2/K3 are sense-silent and 8 of their genes look expressed
  only through antisense reads. `results/GSE333645/t6/`. Comparison with João's heatmap: open.

## Backlog (not started)

- T5 — Email to João (owner, with chat Claude). Sent, and he replied on 2026-12-17: he agrees
  with the T2-T4 interpretation, confirms -s 0 counting and the K3/K2 strand layout, and accepts
  the suggested SeqHub regions. The sense-only unit ratio he raised is now done (see Done).
  Still open from his reply: his GSE333645 values for the T6 comparison (not attached), and his
  own definition of the unit ratio, so ours can be aligned with it.
  Older open points: SRX2012748 bookkeeping, ALE cross-study control, HNS control, DESeq2 offer.
- T6 — comparison with João's heatmap still open (his GSE333645 values are not in the repo or
  the owner's Drive). The heatmap itself is done (see Done).

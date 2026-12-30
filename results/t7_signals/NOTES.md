# T7 — two signals inside tssM3, checked in all six stranded datasets (2026-12-13)

`pipeline/t7_signals.py` on the BAMs of GSE281821, GSE333645, GSE149827 (paired-end, RF),
GSE214391, GSE118554 (single-end, RF) and GSE287362 (single-end, FR). No new data were
downloaded.

Tables: `SUMMARY.md` (group means, RNA ends, correlations, sequences), `per_sample.tsv`,
`ends.tsv`. Figure: `profiles.png`.

Which RNA ends a protocol can show:
- paired-end: both ends
- single-end RF: 3′ ends only
- single-end FR: 5′ ends only

Depths are divided by each study's size factors, so compare them within a study only.

Positions in tssM3 (PP_2627, + strand, 3,003,420–3,007,040, 1,207 codons):
- the plus-strand stack at 3,005,146–3,005,196 is tssM3 nt 1,727–1,777 (codons 576–593);
- the minus-strand RNA at 3,005,230–3,005,455 is tssM3 nt 1,811–2,036 (codons 604–679).

## Signal 1 — plus-strand (tssM3-sense) stack at 3,005,146: specific to GSE287362
- **GSE287362, all four solid-surface samples.**
  - Plus-strand depth over the 51-nt stack is 82–103 × the depth just upstream.
  - 257–594 reads per sample start at 3,005,143–3,005,148: most at 3,005,146, then 3,005,144.
  - The reads are 51 nt (the full read length) and end at 3,005,196.
- **GSE287362, liquid culture.** At 24 h both replicates carry it at a lower level (ratio 7.6
  and 16.3; 7 and 40 reads starting there). At 12 h neither does (0.6 and 1.3).
- **GSE287362, downstream.** In the solid-surface samples plus-strand coverage stays raised
  downstream of the stack at 4.1 × (12 h) and 5.8 × (24 h) the upstream level over
  3,005,200–3,005,500. A longer plus-strand RNA may start at the same 5′ end.
  *(Corrected 2026-12-30 from "up to about 3,005,600, at roughly 10 ×". Past 3,005,500 only the
  24 h group stays raised, at 2.9 ×; the 12 h group falls to 0.4 × — below its own upstream
  flank. Recomputed from `results/seqhub/perbase/R2_tssM3_internal.tsv` against the same
  upstream window this file uses, 3,005,060–3,005,140.)*
- **The other five datasets: no stack.** Depth over the stack is 0.6–1.8 × upstream. In the
  paired-end data only 0–7 fragments per group start at 3,005,143–3,005,148. The 7 in GSE333645
  Gluconate all have identical ends (3,005,146–3,005,403), so they are probably copies of one
  molecule. The two single-end RF studies cannot show 5′ ends, but their depth over the stack is
  not raised either.
- **Reading.** This is a sharp 5′ end that appears only in this study and depends on surface and
  time. It is reproducible across independent libraries (four solid, two 24 h liquid), which
  argues against random PCR duplication. With single-end data, though, duplicates cannot be
  excluded. Whether it is a transcription start, a processing site, or something specific to
  this study's library preparation cannot be decided with these data.

## Signal 2 — minus-strand (tssM3-antisense) RNA at ~3,005,230–3,005,455: present everywhere
- **Present in all six datasets, in 15 of their 16 groups.** Minus-strand depth inside the RNA
  (3,005,280–3,005,420) is 0.96–4.13 × its flanks (group means):
  *(Corrected 2026-12-30 from "1.15–4.13". The lower bound contradicted this file's own table,
  which already shows GSE287362 at 1.0; the exact group-mean minimum is 0.965, GSE287362
  solid-surface 24 h. Across the 38 individual samples the range is 0.62–4.55 and four samples
  sit below 1. Recomputed from the committed `results/t7_signals/per_sample.tsv`.)*

  | dataset | inside / flanks |
  |---|---|
  | GSE333645 | 3.3–4.1 |
  | GSE281821 | 2.3–2.6 |
  | GSE118554 | 1.8–2.8 |
  | GSE149827 | 1.2–1.9 |
  | GSE287362 | 1.0–1.8 |
  | GSE214391 | 1.2–1.4 |

- **The same ends in every study and protocol** (`ends.tsv`):
  - 5′ ends at 3,005,438 and 3,005,451–3,005,456: seen in all three paired-end studies and in
    GSE287362.
  - 3′ ends at 3,005,229–3,005,233 and 3,005,270–3,005,273: seen in the paired-end studies and in
    both single-end RF studies.
- **A discrete molecule, about 185–225 nt.** In paired-end data whole fragments run from one end
  to the other. In GSE333645, the 257 fragments with a 5′ end at 3,005,436–3,005,458 mostly end
  at 3,005,271, 3,005,230 or 3,005,231.
- **Independent of PP_2628 and of read-through.** Across the samples of each study (Spearman,
  descriptive), its level does not follow PP_2628:
  - between −0.14 and 0.26 in five studies;
  - 0.80 in GSE214391 (n = 4), where selenite raises both PP_2628 (4.8 ×) and the RNA's 3′-end
    count (3 ×).

  Nor does it follow the minus-strand level just upstream of its 5′ end, i.e. the read-through
  (−0.49 to 0.20). In GSE333645 it is lowest in RBDO, where PP_2628 is highest.
- **Reading.** A short antisense RNA (~0.2 kb) lies inside tssM3 and is made in every condition
  and laboratory examined. It is a separate species from the PP_2628 read-through described in
  T3.
- **Effect on counts.** It adds to every tssM3 antisense count and, without strand information,
  to tssM3 "expression".

## Sequences (quick look, not a motif analysis)
- No clear σ70 (TTGACA…TATAAT) or σ54 (GG…GC) consensus is visible at the usual distance
  upstream of either 5′ end.
- There is no T-rich stretch at the antisense RNA's 3′ ends, so no classic intrinsic terminator.
- Whether these ends are transcription starts / terminations or processing sites is therefore
  open. Sequences are in `SUMMARY.md`.

## Caveats
- Single-end data show only one end type, and the coverage shape follows the protocol: RF reads
  pile up at 3′ ends (visible in GSE214391).
- Six studies only. The stack cannot be tested elsewhere without other solid-surface or
  late-growth datasets.
- No experimental validation (Northern blot, 5′/3′ RACE, dRNA-seq) is available here.

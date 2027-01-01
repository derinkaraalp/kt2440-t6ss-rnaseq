# Draft mail to João — compiled, 2027-01-01

**Not sent. The owner sends it.**

This supersedes `docs/email_to_joao_draft.md`, which was written on 2026-12-17 as a reply to
João's mail of the same day and was never sent. Its unit-ratio section is carried forward here
with its numbers refreshed — the underlying table gained four contrasts after that draft was
written, so several of its figures are now stale (nine contrasts became thirteen; the K2 range
widened from −0.10…+0.56 to −0.65…+0.56).

Every number below was read from a committed file in this session, and the path is given beside
it. Nothing is quoted from a paper we have not recounted ourselves, and nothing is quoted from
memory. Sources used:

- `results/*/strandedness_call.txt`, `results/seqhub/groups.tsv`
- `results/unit_ratio/NOTES.md`, `per_contrast.tsv`
- `results/GSE333645/SUMMARY.md`
- `results/stress_panel/PANEL.md`
- `results/solvent/PANEL.md`
- `results/algu/REGULON.md`
- `results/plasmid_nap/NOTES.md`
- `docs/T15_wetlab_request.md`, `docs/TASKS.md`

**The repository is public** (`github.com/derinkaraalp/kt2440-t6ss-rnaseq`), so every file named
below can be opened with a link and nothing large needs attaching.

---

**Subject:** K2/K3 since your last mail — the ratio on sense reads, a salt-specific promoter,
and one experiment worth doing

Hi João,

Thank you for the last mail — it settled the strand question and everything below is built on
it. Quite a lot has accumulated since, so this is one compiled update rather than six
instalments. It is long; here is the whole of it in six lines, and the detail is below if and
when you want it.

> 1. **Nine of the eleven studies we have counted are stranded.** Unstranded counting over
>    K2/K3 is mostly measuring the opposite strand, and the error is *largest where the locus is
>    silent* — i.e. in the control arm that anchors every fold change.
> 2. **The sense-only unit ratio is done.** K3's condition effect changes sign in 5 of 16
>    contrasts; K2's in 2 of 16. Definition in §2 so you can align it with yours.
> 3. **Of sixteen challenges across two laboratories, only the osmotic ones switch K3 unit B
>    on** — but what fires is a ~161 bp RNA in the intergenic gap, not tssB3 mRNA and not the
>    operon. (Not the same as "the locus is otherwise silent"; see §3 and point 4.)
> 4. **One evolved lineage has both clusters on with no stress at all**, along with the whole
>    alginate regulon. Best lead is a missense in *mvaT*, an H-NS-family silencer; the lead is
>    real but thin, and §4 says exactly how thin.
> 5. **Three hypotheses died**: Pmr, the solvent reading of the toluene arm, and our own
>    (inverted) AlgU headline.
> 6. **What I need from you:** your 126-sample sheet and contrast list; your unit-ratio
>    definition; your GSE333645 values; and — if Sevilla has any capacity — one Northern blot
>    that costs no libraries and would change what we call this whole signal (§7).



## 1. How much of the package this touches

We have now counted **ten distinct sample sets end to end, 123 distinct samples** (eleven
study directories, but one of them reprocesses a subset of another). **Nine of the eleven are
stranded** — eight reverse (dUTP) and one forward — and only two are unstranded
(`results/*/strandedness_call.txt`; the nine stranded ones are 95 samples in 41 condition
groups, `results/seqhub/groups.tsv`). I should be careful about what that does and does not
mean: we chose these studies because they bear on T6SS, not at random, so this is a statement
about our set and not a survey of public KT2440 RNA-seq. But it does say that an unstranded
count is the exception rather than the rule in the data we have both been reading, and that
`-s 0` over K2/K3 is therefore usually counting the wrong strand.

One practical warning before any of the numbers below, because it is the easiest way to misread
them. Our two thresholds sit on **different scales**. The antisense ceiling for K3 unit B —
**0.1853** at the outright maximum over 68 of 77 stranded samples, 0.1593 at the 95th percentile
(`results/controls/ceiling/per_set.tsv`) — is a level of the *antisense* component. The 0.30
induction cut in §3 is a *sense-only* level. An unstranded number is the sum of both. So a
number from your package can be read against 0.1853 — above it, antisense alone cannot account
for the signal — but it must **not** be read against 0.30, or every rich-medium sample you have
will look borderline-induced. Clearing the ceiling also never shows the sense part dominates;
for that you need the strand.

How badly, in one study: in GSE333645 **hcp3 carries 953 antisense read pairs against 20 sense**
(98 % antisense) and hcp2 **874 against 21** (`results/GSE333645/SUMMARY.md`). I should scope that
rather than let it sound general — across the nine stranded studies the antisense fraction over
hcp3 runs from 0.048 to 1.000, and GSE214391 is *sense*-dominant over hcp3 in every one of its
groups (`results/seqhub/r3_antisense.tsv`). GSE333645 is the most extreme of the nine, not the
typical case. Over the whole of
K3 unit B, **11 of its 15 genes carry more antisense than sense in the unchallenged control** of
the salt study (`docs/T15_wetlab_request.md` §8). So for these genes an unstranded TPM is not a
noisy version of the right number — it is mostly a measurement of the opposite strand.

Two practical notes on the same locus. hcp2 and hcp3 are **511/516 identical at nucleotide
level, with a run of 259 nt that is identical base for base**
(`results/seqhub/README.md`), so they exchange reads. In GSE333645 MAPQ ≥ 10 keeps only **29 % of hcp2's
sense pairs and 40 % of hcp3's** (`results/GSE333645/SUMMARY.md`) — it is better in
GSE281821, 46 % and 55 % — and because the two genes lie
on opposite strands, a read placed on the wrong paralogue is also counted on the wrong strand —
the two errors compound rather than cancel. We now report these genes with a filtered and an
unfiltered count side by side, never one alone. One consequence worth knowing if you ever plot
coverage there. I have to scope that too: in four of the nine studies (GSE287362, GSE214391,
GSE85475, GSE118554) the filter's longest zero run inside the shared stretch is 186–227 nt, so a
flat middle in those panels is the filter and not the transcript — but in ALE, GSE149827,
GSE281821 and GSE333645 the longest zero run is **0**, nothing is blanked, and the two hcp
figures I am attaching are GSE333645 ones (`results/seqhub/hcp_mappability.tsv`).

## 2. The unit ratio, rebuilt on sense reads

Done. The table now covers the nine stranded studies (`results/unit_ratio/`). The definition, spelled out so you can line it up against yours — this
is the part that does not cancel:

- **K3**: unit A = PP_2625–PP_2627 (your downstream group, + strand); unit B = PP_2610–PP_2624 (−).
- **K2**: unit A = PP_4071–PP_4073 (−); unit B = PP_4074–PP_4085 (+). Note that the A unit sits
  at the *lower* coordinate in K2 and the *higher* one in K3, so "downstream" means opposite
  things in the two clusters — we name the units by their genes for that reason.
- Value = log2(unit A reads per kb ÷ unit B reads per kb) **within one sample**, so library size
  cancels and no size factor is needed. Reads are pooled over each unit and divided by the pooled
  annotated length; one read is added to each unit before dividing.

Per-kb against TPM makes no difference to a within-sample ratio, so that part does not matter.
What matters is the gene membership, whether you sum per-gene TPMs or pool reads, and the
pseudocount.

The result, recomputed from the committed table for this mail
(`results/unit_ratio/per_contrast.tsv`, 16 contrasts per cluster):

- **The absolute level moves a lot.** Sense-only minus unstranded runs from **−0.89 to +3.80
  log2 units** across groups.
- **K3's condition effect is not stable: 5 of 16 contrasts change sign**, and the change reaches
  **1.98**. Dropping the one near-floor and the one cross-study contrast still leaves 4 of 14.
- **K2's is steadier but not immune: 2 of 16 flip**, with a range of −1.42 to +0.56. Both flips
  are the same comparison — one evolved lineage against its sisters, §4 — where unstranded says
  unit A rose and sense says it fell. In the ordinary condition-versus-control contrasts K2 does
  not flip. I would not call that safe by construction, though: K2 has the same architecture,
  with PP_4070 convergent on the tssM2 3′ end 133 bp away, the counterpart of PP_2628. It simply
  moves less.

I should say plainly that our own notes had the K2 figure wrong until I checked it for this
mail — the prose said "no sign flips in 13 contrasts" while the table underneath it had grown to
16 and contained two. Corrected in place.

The reason it is not a constant offset, and so does not cancel between condition and control, is
that two errors pull opposite ways. Unit B's antisense share runs **17.9–94.0 % in K3 and
18.8–88.9 % in K2** across the 28 groups of each — high nearly everywhere, which inflates B and
pushes the ratio down. Unit A's share rises sharply **only where PP_2628 is active** — 79–85 %
there, against 2.6–64.3 % (K3) and 1.9–58.5 % (K2) elsewhere — which inflates A and pushes it up.
Which one dominates depends on the condition. The low ends of both ranges are the one lineage in
which the locus is actually on, which is the next paragraph.

A caution on that, since it is the obvious thing to try next: PP_2628 marks where the bias is
worst but does not predict how bad it is. I had a Spearman of −0.75 over the seven contrasts we
had at the time; over all eleven it is **−0.05**, and in the four contrasts added since, PP_2628
is flat or falling while the ratio still shifts by up to −1.25. Read-through is one source of the
antisense background, not the only one.

No test was applied to any of this: the groups are 2–4 samples and two of the studies are n = 2,
so it is descriptive throughout.

**One more thing fell out of this that I think is the most useful single point in the mail.**
The ALE study has seven lineages from one laboratory, one protocol, one medium, differing only
in that one of them has K2 and K3 switched on (§4). Comparing that one against the other six
(`results/unit_ratio/per_group.tsv`):

| | the lineage with the locus on | its six sisters |
|---|---|---|
| K3 unit B antisense share | **18.6 %** | 77.4 – 85.0 % |
| K3 unit A antisense share | **2.6 %** | 31.0 – 40.3 % |
| shift, sense minus unstranded, K3 | **0.30** | 1.58 – 2.13 |
| shift, sense minus unstranded, K2 | **0.31** | 1.30 – 1.89 |

So the antisense is background, and when the locus is genuinely transcribed it is swamped: the
share falls from about 80 % to about 19 % and the unstranded error falls from about 1.8 log2
units to about 0.3. **The error is largest exactly where the locus is silent** — which is the
control arm of nearly every contrast either of us has run. That is an uncomfortable property,
because it means an unstranded K2/K3 fold change is least trustworthy in the very sample that
anchors it, and it is not something more replicates would fix.

## 3. What actually switches K3 on

This is the part that is new to you, and I think the most interesting thing we have.

**Of sixteen challenges, only the osmotic ones switch K3 unit B on**, scored against a rule
fixed in advance
(`docs/T13_prereg.md`, scored in `results/stress_panel/PANEL.md`). Sixteen arms from two
independent laboratories: **3 of 3 osmotic arms fire, 0 of 11 non-osmotic stress arms do** —
H₂O₂, imipenem, copper, zinc, iron starvation, a nitrogen shift, ceftazidime and others. All
eleven negatives have an exact Poisson 95 % upper bound below the induction cut, so they are
negative whatever their depth rather than merely too shallow. In the cleanest arm — 3 % NaCl,
7 minutes (≈ 513 mM) — tssB3 is **+4.865 log2, padj 6×10⁻¹⁶, rank 2 of 5,615 genes** in the
transcriptome.

I am deliberately not writing "the promoter is osmotic-specific" flat out, because the panel does
not support that much. It says which of sixteen challenges crosses the cut. It does not say the
locus is otherwise silent: the evolved lineage in §4 reaches a higher level than the 7-minute
shock with no challenge at all, an unchallenged LB culture sits at 0.2897, and two further arms
sit several-fold over M9 glucose while staying under the cut. The cut itself is worth one line —
0.30 is **1.036× that LB control** and sits inside its own Poisson interval [0.2469, 0.3377], so
anything landing in that band is reported as not separable from it, whatever the other rules say.

And in that arm it is genuinely one-sided: **K1, the functional cluster, is flat (0.98×) and K3
unit A is flat (0.96×)**. Both of those were pre-registered as ways the result could fail, and
neither fires. The 60-minute arm is a different story — there K1 is up 6.6× and unit A 5.15×, so
that arm cannot carry a promoter claim whatever its tssB3 level.

One qualification on "pre-registered", because it is not uniform across the panel: the libraries
of the arms that score induced were already on disk and counted when the rule was written, so
*their* levels were not blind. What was blind is everything processed afterwards — all eleven
non-osmotic arms, both medium arms, and the DESeq2 statistics of every arm whose control was
counted later. The negative half of the result is the pre-registered half, which is the half
that matters here.

**But it is not the operon coming on, and I want to be plain about that.** At 7 minutes **92–94 %
of the stranded, MAPQ ≥ 10 sense coverage over this kilobase sits inside a 161 bp window in the
intergenic gap, and 0–1 % lies in tssB3's own body** (`docs/T15_wetlab_request.md` §3). The gene
is credited only because the reads clip its 5′ end — **60–69 % of the reads featureCounts gives
to tssB3 have their midpoint outside it**. tssC3, the gene immediately downstream, does not move
at all in that arm (−0.151, 626 bp away), and 9 of the 15 unit B genes carry too few reads for
DESeq2 to return a statistic. That last point is arm-specific and I should not overstate it: in
the *other* clean arm, the second laboratory's, tssC3 does move — +1.752 at padj 0.0014,
consistent across both replicates and flat in all ten other arms of that study. The two clean
arms do not have the same per-gene shape, which is itself part of what needs settling. Under a stricter midpoint-plus-deduplication rule the level falls from 1.044 to about
0.39 — still above the cut, but at 1.3× rather than 3.5×. The libraries have no UMIs, so PCR
duplication is not excluded.

So what we have is a **sharp, salt-specific, reproducible short RNA starting about 100 bp inside
the 326 bp gap** — two independent methods in two laboratories put its 5′ end within about fifty
bases of each other — and nothing yet showing that anything downstream of tssB3 is transcribed.
That last part is a depth limit before it is a biological one: 9 of the 15 genes sit below the
depth at which DESeq2 returns a statistic at all. Whether that RNA is a transcription start or a
processing site, and whether the operon ever comes up, is exactly what the public data cannot
answer.

One caveat on the 161 bp figure before I go on: it was measured from the BAMs and written down,
but there is **no committed table or figure behind it** — the VM that held those alignments is
gone, so if you want the underlying coverage I would have to re-run those three libraries. Treat
it as a measurement we recorded, not as a file you can open.

One more line of evidence, and it is the one I trust most because it uses none of the machinery
above — no DESeq2, no induction cut, no level statistic. It is the unit ratio from §2, which just
asks how unit A and unit B move relative to each other. In GSE85475's two salt arms the sense-only
ratio moves **−1.68 at 7 minutes and −3.59 at 60 minutes** — i.e. unit B rises about three-fold and
then twelve-fold *more* than unit A (`results/unit_ratio/per_contrast.tsv`; the unstranded ratio
gives −0.97 and −2.34, understating it). Salt moves one of the two divergent units and not the
other, which is what a single promoter firing looks like and not what a locus-wide change looks
like.

**There is one figure that carries this whole section**, and I have attached it:
`results/controls/gap/gap_K3.png`, strand-split coverage across the 326 bp gap for 45 groups
from ten studies (the per-base values are in `profiles.tsv` beside it). Reading down it: the
7-minute salt arm has a minus-strand peak that rises into the gap and stops dead; its own
time-zero control, and the imipenem and H₂O₂ arms beside it, are flat noise at 6–26 fragments;
the second laboratory's NaCl arm shows the same rise against its own glucose control. It is also
where §4 becomes visible — see below.

One boundary on all of this, which every file in the project ends with and I will repeat here:
this is transcription of one operon. Nothing in it says the protein is made, or that K3
assembles.

## 4. The thing neither of us was looking for: the A6 lineage

In a laboratory evolution set of seven galactose/xylose-adapted isolates, **one lineage (A6) has
both silent clusters on, with no stress applied at all**. tssB3 sits at level **1.564 on 751
sense reads** against **0.009–0.028 in its six sister lineages** — 112.7× the median of the
others (`results/algu/REGULON.md`). For scale, that is above the 7-minute salt shock (1.044) and
just below the 60-minute one (1.959).

There is a one-line version of §1 hiding in this lineage, and it is the most useful sentence I
can give you for reading your own K3 numbers. The measured **sense share** of K3 unit B is
**0.79 in A6 against 0.15–0.22 in its six sisters** (`results/controls/ceiling/per_sample.tsv`).
Everywhere else, the little signal there is, is mostly antisense; in A6 it is transcription. That
is what the strand correction is *for* — not to shrink numbers, but to tell those two states
apart.

Two things have to be said in the same breath as that number. **A6 is one isolate sequenced
twice** — the two libraries are sequencing replicates, not independent cultures, so nothing here
carries lineage-level variance. And **A6 lifts K1 as well** (+3.80, 18 of 22 genes): everywhere
else in this project the diagnostic for a real unit-B event is "unit B up while K1 stays flat",
and A6 fails it. All three clusters firing at once points at a *trans*-acting regulatory change,
not at something acting at the K3 gap — which is why A6 is a lead about regulation and not the
genetic twin of the salt result.

It is not only the T6SS. Taking every gene that is at most 0.10 in all six sisters and at least
0.30 in A6, the list is K2 and K3 structural genes **plus the entire 12-gene alginate operon,
every member up 7.6× to 179×**, and the **algU–mucABCD operon** with it. AlgU is the σ22
envelope-stress sigma factor, so the obvious reading was that A6 has an activated AlgU and the
clusters follow.

**That reading does not hold, and I would rather tell you than have you find it.** A 7-minute
salt shock fires K3 with no AlgU response at all, so AlgU is not necessary; an independently
evolved lineage switches AlgU and alginate on while K3 stays within a 2.8-fold bound, so it is
not sufficient at anything like A6's effect size. Our own file carried the opposite headline for
a while and has been corrected in place.

Reading A6's fixed differences out of the RNA-seq reads gives a better lead: a private missense
in **mvaT** (PP_1366, G99D) — called from the RNA-seq reads themselves, since the 2026-12-21 ENA
sweep found no DNA-seq for any of these isolates, so agreement between a lineage's two libraries
rules out a sequencing error but not a mixed culture — a MvaT/MvaU-family xenogeneic silencer — the class of protein that
keeps horizontally acquired AT-rich DNA switched off, which is what K2 and K3 are. We already
had a knockout of that gene in another dataset, and deleting it does raise K3 unit B. At the real
unit of replication — unit B summed to one feature, two cultures against two — that is
**+0.857, 95 % CI [+0.37, +1.34], p = 0.017**. Against a null that respects the fact that unit B
is a single operon (expression-matched 15-gene windows) it sits at **p = 0.0501**, i.e. 5 % of
ordinary loci in this genome move as far.

Two deflations belong with that number. The per-gene headline is +0.786, but the whole
expression band that unit B sits in moves **+0.323** in the same contrast, so the locus-specific
excess is **+0.464** — roughly 60 % of the headline, and our own file says plainly that about
half of every log-phase headline here is a band-wide shift. And measured against its own 25
flanking genes, K3's excess in that contrast sits at the **77.8th genome percentile** — against
A6's **99.9th**. The knockout and the lineage are not the same size of event.

And one piece of independent mechanistic evidence holds up: **the genes A6 newly switches on are
AT-rich**, which is the DNA an H-NS-family protein binds. Median GC 59.9 % against 62.6 %
genome-wide (Mann-Whitney p = 2.5×10⁻⁵), and against a coverage-matched null redrawn 10,000
times, p = 0.0030. K2 and K3 themselves sit near 60.4 %; K1, the functional and presumably
ancestral system, sits at the genome average.

**Now the parts that stop this being a result**, because they are worse than the usual hedging:

- The effect is **about two-fold against A6's 5.4-fold**, comparing like with like.
- It is **one contrast, in log phase only, and the sign inverts in stationary** (+0.786 → −0.073).
- It has **never been independently re-measured**. What we first wrote up as a replication in a
  28-sample matrix turned out to be the identical four sequencing runs through the identical
  code — the agreement was arithmetically guaranteed. That is recorded in the file.
- **Both arms of that contrast carry the pCAR1 plasmid, and A6 does not.** Whether the effect
  needs the plasmid is neither shown nor excluded — the turA × plasmid interaction on unit B is
  +0.843 with 1 of 15 genes significant and p = 0.69 against its own background, and there is no
  padj or interval for the unit anywhere (the padj 0.58 I would have quoted is tssB3's alone) —
  and it cannot be
  settled in that dataset: **all six plasmid-free arms sit below our antisense ceiling**, so
  nothing in the entire 28-sample matrix measures K3 transcription in a cell without the plasmid
  — which is exactly the state A6 is in. The inference from knockout to lineage rests on this gap.
- **KT2440 has five of these silencers, and deleting one makes three of the others surge**
  (+1.73 to +2.57 log2), so a single knockout is a floor on what losing the family does, not a
  measure of it.

**The same figure shows something about the gap itself**, though less than I first wrote. In A6
both gaps carry a clean divergent pair: at K3 the minus strand turns over at 3,001,024 and the
plus at 3,001,314, both inside the 326 bp gap; at K2's 274 bp gap, 4,601,904 and 4,602,144. In
the silent sister lineages the picture is only half visible — at K2 their minus-strand turnover
sits at **the same base, 4,601,904**, but their plus-strand profile never rises at all, and at K3
they have too few fragments to place either transition
(`results/controls/gap/transitions.tsv`). So one of the two promoters demonstrably sits at the
same coordinate whether the locus is on or off, and the other simply cannot be located in a
silent cell. That is consistent with a silencer being released rather than a promoter being
created — but it is one transition, not two, and I had it as two until I checked.

What is excluded: a simple *cis* lesion. A6's own libraries read all 326 bp of the gap and all
504 bp of tssB3 end to end and find them reference sequence. And none of this was pre-registered
— the hypothesis was read off the discovery data.

## 5. One loose end that may be the most useful thing in this mail

We asked which operon's fold changes best follow tssB3 across the nineteen held-out contrasts,
hoping for a regulator. We did not get a regulator. We got **PP_2225–PP_2230, a complete
Mrp-type monovalent cation / H⁺ antiporter** — six subunits on one strand with overlapping
stop/start codons, operon median rho **+0.807**, every subunit correlating on its own (0.52–0.79).

The reciprocal test is the part that needs no null and is why I am mentioning it. Rank all
**5,486 genes against the operon's median** instead of the other way round: **tssB3 comes third**,
at +0.807, ahead of four of the operon's own six subunits. The best gene that is neither a
subunit nor tssB3 is PP_2592 at +0.692, against a permutation null whose 99th percentile is
0.495. So the operon is not a promiscuous correlator — apart from its own subunits, the gene in
this genome whose fold changes best follow it is the one we have been chasing.

Two honesty notes, because the committed table is the *other* direction and you would open it
first. `results/algu/coexpression_rank.tsv` ranks 5,477 genes against **tssB3**, and there the
0.495 above is not a genome percentile at all — the genome-wide 99th percentile in that
direction is 0.5475, and PP_2592 itself reads 0.495. And in that direction the second-ranked gene
is **not** an antiporter subunit: it is PP_3238, a pyr-operon transcriptional regulator, at
0.775, sitting between two Mrp subunits. Four of the top five are Mrp subunits, which is the
pattern I am reporting — but this operon is not the only strong correlator, and I have no account
of the pyrimidine one.

For a locus whose promoter fires on salt and on nothing else (§3), its best genome-wide
correlate being a **cation/H⁺ antiporter** is at least suggestive of a shared input.

I want to be honest about how much that is worth, because our own file is hard on it. The
correlation is about **rank, not amplitude**: the antiporter's median log2FC runs only −0.87 to
+0.81 and stays within ±0.5 in 16 of 19 contrasts, while tssB3 swings −1.83 to +5.99. Both nulls
we built for it are bad — one is expression-matched but not coherence-matched, which is a straw
man for an operon, and the positional one is circular. And A6 does **not** use this route
(t = −0.77, p = 0.47), so it is not the explanation for §4 either. It is a lead worth testing,
not a measured response. If it means something to you from the Sevilla side I would like to know;
it is the one thing here I cannot take further from public data.

## 6. Three things that did not survive, for completeness

- **pCAR1's effect on K3 is not Pmr's.** Pre-registered, 28 libraries: deleting *pmr* while
  keeping the plasmid leaves unit B at **+0.524** instead of dropping it
  (`results/plasmid_nap/NOTES.md`). The plasmid does something to K3; the regulator we suspected
  is not how.
- **The toluene arm is not a solvent response.** Its tssB3 log2FC is large (+4.438) but
  **ttgABC, the toluene efflux pump, has a mean log2FC of +0.183** and no member clears the cut
  (`results/solvent/PANEL.md`). Its tssB3 *level*, 0.1522, is half the induction cut and below
  every salt arm. The fold change is also control-dependent: that study has two unchallenged
  glucose groups, and against the other one the same arm is +2.661 rather than +4.438 — though
  more significant, padj 0.00095 against 0.054. The large headline came partly from a control
  carrying 0 and 1 reads. The negative is bounded, though: that arm grew *through* toluene from
  inoculation while the salt arms are 30-minute shocks, so an acute response that had resolved by
  harvest would be invisible.
- **Our AlgU headline was inverted** for several weeks, as above. It is corrected in the file with
  the error left on the record rather than removed.

## 7. One thing about your own HNS contrast, then what I would like to ask you

Before the asks, one observation that is about your analysis rather than ours, and that we only
found because we built the 2×2 around it. Your HNS1 contrast — the one comparing the *turA*
deletion carrying pCAR1 against wild-type without the plasmid — changes **two things at once**,
the gene and the plasmid. When we fitted the full four-arm design it turned out that HNS1 is the
sum of the two single-factor contrasts by construction: across 5,707 genes the two agree at
**Pearson 0.99999**, median difference +0.026, maximum 0.050
(`results/controls/NOTES.md`). So HNS1's K3 numbers (+2.96 on unit A, +1.51 on unit B) are real
measurements, but they cannot be attributed to *turA* or to pCAR1 separately — and in the split,
the plasmid's own main effect is the larger of the two (+1.07 against +0.46 on unit B).

That is not a criticism of the contrast; it is the obvious one to run with those four arms, and
it is *more* precise than the two single-factor ones (its own lfcSE is 0.220 against a propagated
0.320). It is redundant, not powerless. But if any K3 conclusion in your package rests on HNS1,
it currently rests on "*turA* deletion **or** plasmid", and the data to separate them is already
in the same BioProject.

**Four things on the data side.** The first is the one that would change the most:

1. **Your sample sheet for the 126 samples** — sample or SRX, study, condition — and the contrast
   list with its pair IDs. I hold six of your contrasts and cannot tell which of the rest sit on
   stranded libraries. With the study list I can report the strandedness of each from ENA metadata
   and a small counting run, before anything is recounted in bulk. Given §1 this is probably worth
   doing for your own package independently of K2/K3.
2. **Your definition of the unit ratio** — which genes in each unit, summed per-gene TPMs or
   pooled reads over pooled length, and whether there is a pseudocount. Ours is in §2; I would
   rather match yours than have two numbers that differ for a bookkeeping reason.
3. **Your GSE333645 values**, as gene × contrast log2FC or per-sample TPM. Ours use Gluconate as
   reference, the contrasts RBDO and R3HB against it, the 59-gene panel, and your formula
   including the genome-median shift. If your reference or panel differs, tell me and I will match
   it rather than guess. This is the one thing still blocking the heatmap comparison.
4. **Are any of your studies paired-end *and* forward-stranded?** Of our nine stranded studies,
   eight are reverse and the one forward study is single-end — so we have **no paired-FR library
   at all**, and that limb of our strand-assignment rule has never been exercised on real data.
   If your 126 include paired-FR studies, I cannot tell you our handling of them is checked.

**Three of the four older points I can now answer myself**, which I would rather do than ask you
to re-derive them:

- **SRX2012748.** Its alignment rate is bad — 45.77 % in your processing, ~48 % in ours — and
  that is its only real defect. We had also described it as unstranded, and **that was our
  mistake**: the 0.476 strand fraction was an rRNA artefact of calling strandedness on all
  assigned reads, and on protein-coding genes the same library reads 0.963, reverse-stranded like
  the other twenty (`docs/T13_prereg.md` §3 of the corrections). We keep it and run each GSE85475
  contrast both ways; excluding it changes tssB3's sense log2FC by at most 0.03 and the control
  level from 0.0375 to 0.0379. Two of our own files still carried the old wording until today —
  corrected in place. If the superseded description reached you in an earlier mail, please drop it.
- **The ALE cross-study control.** There is no same-study wild type to be had: PRJNA655507
  contains no wild-type sample at all, all 14 runs being engineered or adaptively evolved
  isolates. We therefore replaced the A6-versus-GSE149827-WT contrast with A6 against its own
  sister lineages from the same batch, which is a better comparison anyway. Do you want that
  contrast flagged or retired in your table?
- **The HNS control.** Your HNS1 changes the plasmid and the *turA* deletion at the same time.
  PRJNA602340 has the missing arms, so we ran it as the 2×2 it is; the plasmid main effect on K3
  is larger than *turA*'s. Say the word and I will send those numbers.

**The DESeq2 offer is the one that is still open, and it still stands.** Our pipeline takes a
sample sheet, makes the strandedness call itself, and runs PyDESeq2 0.5.2 with design `~group`
and no shrinkage. Send either the sheet or your count matrices and I will refit any subset of
your contrasts.

**Two things on the bench side**, if there is any capacity in Sevilla. There is a full written
request at `docs/T15_wetlab_request.md`; the short version:

5. **If only one thing can be run, run a Northern blot** with a probe over
   NC_002947.4:3,000,900–3,001,100 on RNA from a single 7-minute salt culture. It costs no
   libraries, and it is the single assay that most changes what we would call this signal: a
   discrete band says a stable short RNA, a smear says a decay product of something longer. After
   that, **15 libraries** — 0, 7, 20, 60 min under 3 % NaCl in M9-glucose plus an untreated
   60-minute point, three replicates, ≥ 30 M reads, with UMIs if the kit allows — would settle
   whether the signal is real rather than amplification, and whether anything past tssB3 ever
   comes up. The full design is 39 libraries; the request says which parts are worth dropping
   first and why. In flasks rather than libraries — which is how bench time actually gets
   costed, and which the document did not state until I added it — that is **six cultures for
   the minimum version and nine for the full one**, assuming one culture is sampled serially at
   every time point. Worth settling with whoever owns the bench before anyone budgets it.
   One detail worth repeating: **do not substitute LB**, which already carries
   ~170 mM NaCl and whose unchallenged control sits close to our induction band with no salt added.
6. **Do you have access to the evolved galactose isolates, or to an *mvaT* (turA) mutant in
   KT2440?** A6 is the largest unexplained effect in the project, and moving its *mvaT* allele
   into the wild type is the one experiment that would turn that lead into a result. If those
   strains are not in Sevilla, knowing who holds them would already help.

Everything above is in the repository, which is public:
`github.com/derinkaraalp/kt2440-t6ss-rnaseq`. The files behind each section are
`results/unit_ratio/`, `results/stress_panel/PANEL.md`, `results/algu/REGULON.md`,
`results/plasmid_nap/NOTES.md`, `results/solvent/PANEL.md` and `docs/T15_wetlab_request.md`.
I have attached the two figures that carry the most in one look.

Best regards,
Derin

---

## Attachments suggested

| file | what it shows |
|---|---|
| `results/controls/gap/gap_K3.png` | **the best single figure in the project.** Strand-split coverage over the K3 gap, 45 groups, ten studies: the salt peak, the flat negative controls, the second laboratory, and the A6 lineage with both units on — all readable in one column |
| `results/controls/gap/per_group.tsv` | the table behind that figure: mean depth over each third of the gap, by strand, per group. It is the only committed artefact that *shows* the gap geometry rather than asserting it, and it survives the loss of the alignments |
| `results/stress_panel/levels.png` | all 16 arms on one axis; the three osmotic bars cross the induction cut and nothing else comes near it |
| `results/unit_ratio/unit_ratio.png` | unstranded against sense-only, per group |
| `docs/T15_wetlab_request.md` | the wet-lab request in full, if he is willing to take it to the bench |
| `results/seqhub/figures/*.png` | only if he asks about the tssM3 read-through or the hcp paralogues |

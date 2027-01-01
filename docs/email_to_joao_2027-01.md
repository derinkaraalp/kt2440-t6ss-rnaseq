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
it. Quite a lot has accumulated since, so this is a single compiled update rather than another
instalment. Four sections: what the strand problem costs your package, the ratio you asked for,
what we found switches K3 on, and what I would like to ask of you.

## 1. How much of the package this touches

We have now counted **eleven studies end to end, 131 samples**. **Nine of them are stranded** —
eight reverse (dUTP) and one forward — and only two are unstranded
(`results/*/strandedness_call.txt`; the nine stranded ones are 95 samples in 41 condition
groups, `results/seqhub/groups.tsv`). I should be careful about what that does and does not
mean: we chose these studies because they bear on T6SS, not at random, so this is a statement
about our set and not a survey of public KT2440 RNA-seq. But it does say that an unstranded
count is the exception rather than the rule in the data we have both been reading, and that
`-s 0` over K2/K3 is therefore usually counting the wrong strand.

How badly, in one study: in GSE333645 **hcp3 carries 953 antisense read pairs against 20 sense**
(98 % antisense) and hcp2 **874 against 21** (`results/GSE333645/SUMMARY.md`). Over the whole of
K3 unit B, **11 of its 15 genes carry more antisense than sense in the unchallenged control** of
the salt study (`docs/T15_wetlab_request.md` §8). So for these genes an unstranded TPM is not a
noisy version of the right number — it is mostly a measurement of the opposite strand.

Two practical notes on the same locus. hcp2 and hcp3 are **511/516 identical at nucleotide
level, with a run of 259 nt that is identical base for base**
(`results/seqhub/README.md`), so they exchange reads. MAPQ ≥ 10 keeps only **29 % of hcp2's
sense pairs and 40 % of hcp3's** (`results/GSE333645/SUMMARY.md`), and because the two genes lie
on opposite strands, a read placed on the wrong paralogue is also counted on the wrong strand —
the two errors compound rather than cancel. We now report these genes with a filtered and an
unfiltered count side by side, never one alone. One consequence worth knowing if you ever plot
coverage there: the filter blanks up to 227 nt of the shared stretch in the shorter-fragment
libraries, so a flat middle in an hcp coverage track is the filter, not the transcript.

## 2. The unit ratio, rebuilt on sense reads

Done, across the six stranded datasets we had counted at the time
(`results/unit_ratio/`). The definition, spelled out so you can line it up against yours — this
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
that two errors pull opposite ways. Unit B is **43–94 % antisense almost everywhere**, which
inflates B and pushes the ratio down. Unit A's antisense share rises sharply **only where PP_2628
is active** — 79–85 % there against a 7–59 % background — which inflates A and pushes it up.
Which one dominates depends on the condition.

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
| unstranded-minus-sense error, K3 | **0.30** | 1.58 – 2.13 |
| unstranded-minus-sense error, K2 | **0.31** | 1.30 – 1.89 |

So the antisense is background, and when the locus is genuinely transcribed it is swamped: the
share falls from about 80 % to about 19 % and the unstranded error falls from about 1.8 log2
units to about 0.3. **The error is largest exactly where the locus is silent** — which is the
control arm of nearly every contrast either of us has run. That is an uncomfortable property,
because it means an unstranded K2/K3 fold change is least trustworthy in the very sample that
anchors it, and it is not something more replicates would fix.

## 3. What actually switches K3 on

This is the part that is new to you, and I think the most interesting thing we have.

**K3 unit B has an osmotic-specific promoter**, scored against a rule fixed in advance
(`docs/T13_prereg.md`, scored in `results/stress_panel/PANEL.md`). Sixteen arms from two
independent laboratories: **3 of 3 osmotic arms fire, 0 of 11 non-osmotic stress arms do** —
H₂O₂, imipenem, copper, zinc, iron starvation, a nitrogen shift, ceftazidime and others. All
eleven negatives have an exact Poisson 95 % upper bound below the induction cut, so they are
negative whatever their depth rather than merely too shallow. In the cleanest arm — 3 % NaCl,
7 minutes — tssB3 is **+4.865 log2, padj 6×10⁻¹⁶, rank 2 of 5,615 genes** in the transcriptome.

And in that arm it is genuinely one-sided: **K1, the functional cluster, is flat (0.98×) and K3
unit A is flat (0.96×)**. Both of those were pre-registered as ways the result could fail, and
neither fires. The 60-minute arm is a different story — there K1 is up 6.6× and unit A 5.15×, so
that arm cannot carry a promoter claim whatever its tssB3 level.

**But it is not the operon coming on, and I want to be plain about that.** At 7 minutes **92–94 %
of the stranded, MAPQ ≥ 10 sense coverage over this kilobase sits inside a 161 bp window in the
intergenic gap, and 0–1 % lies in tssB3's own body** (`docs/T15_wetlab_request.md` §3). The gene
is credited only because the reads clip its 5′ end — **60–69 % of the reads featureCounts gives
to tssB3 have their midpoint outside it**. tssC3, the gene immediately downstream, does not move
at all in that arm, and 9 of the 15 unit B genes carry too few reads for DESeq2 to return a
statistic. Under a stricter midpoint-plus-deduplication rule the level falls from 1.044 to about
0.39 — still above the cut, but at 1.3× rather than 3.5×. The libraries have no UMIs, so PCR
duplication is not excluded.

So what we have is a **sharp, salt-specific, reproducible short RNA starting about 100 bp inside
the 326 bp gap** — two independent methods in two laboratories put its 5′ end within about fifty
bases of each other — and no evidence that anything downstream of tssB3 is ever transcribed.
Whether that RNA is a transcription start or a processing site, and whether the operon ever
comes up, is exactly what the public data cannot answer.

## 4. The thing neither of us was looking for: the A6 lineage

In a laboratory evolution set of seven galactose/xylose-adapted isolates, **one lineage (A6) has
both silent clusters on, with no stress applied at all**. tssB3 sits at level **1.564 on 751
sense reads** against **0.009–0.028 in its six sister lineages** — 112.7× the median of the
others (`results/algu/REGULON.md`). For scale, that is above the 7-minute salt shock (1.044) and
just below the 60-minute one (1.959).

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

Reading A6's fixed differences out of the RNA-seq reads gives a better lead: a missense in
**mvaT**, a MvaT/MvaU-family xenogeneic silencer — the class of protein that keeps horizontally
acquired AT-rich DNA switched off, which is what K2 and K3 are. We already had a knockout of
that gene in another dataset, and in the one contrast that can measure the locus and passes its
controls, deleting it **raises K3 unit B by +0.79 median, tssB3 +1.07 at padj 0.004**. The
qualifiers matter: that is about two-fold against A6's 5.4-fold, it is one contrast in one growth
phase and the sign inverts in stationary, and **KT2440 has five of these silencers — deleting one
makes three of the others surge**, so a single knockout does not measure what losing the family
does. A6's own libraries read the gap and tssB3 end to end and find them reference sequence, so a
simple cis lesion is excluded there. None of this was pre-registered; the hypothesis was read off
the discovery data.

## 5. Three things that did not survive, for completeness

- **pCAR1's effect on K3 is not Pmr's.** Pre-registered, 28 libraries: deleting *pmr* while
  keeping the plasmid leaves unit B at **+0.524** instead of dropping it
  (`results/plasmid_nap/NOTES.md`). The plasmid does something to K3; the regulator we suspected
  is not how.
- **The toluene arm is not a solvent response.** Its tssB3 log2FC is large (+4.438) but
  **ttgABC, the toluene efflux pump, has a mean log2FC of +0.183** and no member clears the cut
  (`results/solvent/PANEL.md`). Its tssB3 *level*, 0.1522, is half the induction cut and below
  every salt arm. The negative is bounded, though: that arm grew *through* toluene from
  inoculation while the salt arms are 30-minute shocks, so an acute response that had resolved by
  harvest would be invisible.
- **Our AlgU headline was inverted** for several weeks, as above. It is corrected in the file with
  the error left on the record rather than removed.

## 6. What I would like to ask you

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
4. **A yes/no on the four older points**: the SRX2012748 bookkeeping (it is a bad run — 45.77 %
   alignment in your processing, 48.05 % in ours — you excluded it, so your GSE85475 contrasts are
   3 v 2; we now report both with and without it), the ALE cross-study control, the HNS control,
   and the standing offer to run DESeq2 on anything you would like refitted.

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
   first and why. One detail worth repeating: **do not substitute LB**, which already carries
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
| `results/stress_panel/levels.png` | all 16 arms on one axis; the three osmotic bars cross the induction cut and nothing else comes near it |
| `results/unit_ratio/unit_ratio.png` | unstranded against sense-only, per group |
| `docs/T15_wetlab_request.md` | the wet-lab request in full, if he is willing to take it to the bench |
| `results/seqhub/figures/*.png` | only if he asks about the tssM3 read-through or the hcp paralogues |

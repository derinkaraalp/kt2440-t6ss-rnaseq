# T12 - why does the A6 lineage switch K2 and K3 on?

**A6 has an activated AlgU, the sigma-22 / RpoE-family envelope stress sigma factor, and its alginate regulon is on with it.** That is the finding. It is not an explanation of the K2/K3 switch, and the rest of this file is mostly the record of it failing to become one.

A 7-minute salt shock fires K3 with no AlgU response at all, so AlgU is **not necessary**. An independently evolved lineage switches AlgU and alginate on while K3 stays within a 2.8-fold bound, so AlgU is **not sufficient** at anything like A6's effect size. Eight held-out tests fail to couple K2/K3 to AlgU, though they are underpowered and so cannot establish the absence either.

Until the T12 audit this headline said the opposite - "AlgU is sufficient for this state and not necessary for the early one" - directly contradicting the file's own conclusion further down, and the figure carried the same inverted title. Both are corrected; the error is recorded rather than quietly removed.

**The DNA was then read, and it moved the answer rather than settling it.** `pipeline/ale_variants.py` recovers each galETKM lineage's fixed differences from the RNA-seq reads. A6 carries ten against five and four in its sisters, and one is a missense in **mvaT** - a MvaT/MvaU-family xenogeneic silencer, the class of protein that keeps horizontally acquired AT-rich DNA switched off, which is what K2 and K3 are. This repository already contains a knockout of that gene, and **in the one contrast that can measure the locus and passes its controls, deleting it raises K3 unit B**: +0.79 median, tssB3 +1.07 at padj 0.004, in the arm whose libraries clear this project's own antisense ceiling. I first drew the opposite conclusion from the one arm that is too underpowered to see it and in which antisense alone accounts for the whole signal. The qualifiers are load-bearing: of the five contrasts this 2x2 affords, only that one and the plasmid's own effect beat BOTH the background significance rate and K1, the functional cluster A6 leaves alone; the turA main effect beats neither; and the interaction that would say whether any of this needs the plasmid - which A6 does not carry - is not significant. The section below has it, mistakes left in view.

So the allele is a real lead at a magnitude a few times short of A6's - about two-fold on K3 unit B against A6's 5.4-fold, comparing all reads with all reads - and it is not the only thing moving K3 in that experiment. Two hard limits stay: KT2440 has five of these silencers and deleting one makes three others surge, so no single knockout measures what losing the family does; and the SCAN could not look at the K2/K3 promoters at all - zero of the 326 bp unit-B gap - because it needs coverage in all six libraries and the locus is silent in the sisters. The data are less blind than the scan: A6's own libraries read that gap and tssB3 end to end and find them reference, so the simple cis lesion is excluded there rather than merely unexamined.

**This was not pre-registered.** The hypothesis was read off the discovery data below. Discovery and test are separated as far as the data allow, but nothing here has the standing of T13's or T14's pre-registered rules.

## Discovery: the seven ALE lineages

| set                        |   galETKM_A5 |   galETKM_A6 |   galETKM_A8 |   xylD_A1 |   xylD_A2 |   xylD_A3 |   xylD_A4 |   A6 / median(others) |
|:---------------------------|-------------:|-------------:|-------------:|----------:|----------:|----------:|----------:|----------------------:|
| algU operon (PP_1427-1430) |        5.288 |       19.113 |        6.254 |     4.714 |     4.542 |     5.268 |     5.484 |                   3.6 |
| alginate (PP_1277-1288)    |        0.052 |        1.285 |        0.062 |     0.046 |     0.051 |     0.054 |     0.048 |                  25   |
| K3 unit B                  |        0.023 |        0.851 |        0.03  |     0.034 |     0.035 |     0.028 |     0.038 |                  26.9 |
| K3 unit A                  |        0.157 |        3.723 |        0.167 |     0.132 |     0.155 |     0.18  |     0.156 |                  23.8 |
| K2 unit B                  |        0.035 |        1.431 |        0.043 |     0.039 |     0.04  |     0.033 |     0.044 |                  36.3 |
| K1                         |        1.667 |        5.921 |        1.332 |     3.504 |     1.957 |     1.364 |     2.272 |                   3.3 |
| tssB3 (PP_2624)            |        0.015 |        1.564 |        0.017 |     0.013 |     0.011 |     0.009 |     0.028 |                 112.7 |
| tssB2 (PP_4074)            |        0.033 |        4.34  |        0.072 |     0.031 |     0.025 |     0.019 |     0.038 |                 134.4 |

Only A6 moves. Every other lineage - two sister galETKM lineages from the same ancestor and the same selection, and four xylD lineages - sits flat.

### What is on in A6 and in none of the other six

Unbiased: every gene whose level is at most 0.10 in all six other lineages and at least 0.30 in A6.

| old_locus_tag   |       A6 |   max_others |   raw_A6 | product                                                   |
|:----------------|---------:|-------------:|---------:|:----------------------------------------------------------|
| PP_4075         | 4.89674  |   0.0844025  |     6952 | type VI secretion system contractile sheath large subunit |
| PP_4074         | 4.33958  |   0.0718074  |     2087 | type VI secretion system contractile sheath small subunit |
| PP_1288         | 3.96616  |   0.0288342  |     4979 | nucleotide sugar dehydrogenase                            |
| PP_2626         | 2.26142  |   0.0563071  |     3155 | type VI secretion system protein TssA                     |
| PP_0101         | 1.71806  |   0.0846038  |     2510 | SulP family inorganic anion transporter                   |
| PP_2623         | 1.63698  |   0.0388203  |     2329 | type VI secretion system contractile sheath large subunit |
| PP_2624         | 1.56414  |   0.027617   |      751 | type VI secretion system contractile sheath small subunit |
| PP_4409         | 1.22423  |   0.0913678  |     1666 | tyrosine-type recombinase/integrase                       |
| PP_0037         | 1.07089  |   0.0897908  |     1335 | OprO/OprP family phosphate-selective porin                |
| PP_0035         | 1.04018  |   0.0336323  |      415 | GtrA family protein                                       |
| PP_1286         | 0.864445 |   0.0342347  |      962 | PilZ domain-containing protein                            |
| PP_0731         | 0.826478 |   0.0983171  |     1447 | CDP-alcohol phosphatidyltransferase family protein        |
| PP_1283         | 0.80923  |   0.0519406  |     1204 | mannuronan 5-epimerase AlgG                               |
| PP_1947         | 0.785168 |   0.0657739  |      742 | aminopeptidase                                            |
| PP_1284         | 0.777997 |   0.0198599  |     1098 | alginate export family protein                            |
| PP_5669         | 0.771178 |   0.0636194  |      516 | ATP-binding cassette domain-containing protein            |
| PP_5668         | 0.694643 |   0.0622732  |      492 | hypothetical protein                                      |
| PP_0034         | 0.680451 |   0.0856707  |      638 | glycosyltransferase family 2 protein                      |
| PP_1285         | 0.660621 |   0.0353453  |      905 | alginate biosynthesis TPR repeat lipoprotein AlgK         |
| PP_2611         | 0.656252 |   0.0459751  |      559 | DUF6708 domain-containing protein                         |
| PP_2614         | 0.638154 |   0.0412108  |     1322 | type VI secretion system Vgr family protein               |
| PP_2610         | 0.620563 |   0.0571691  |      152 | PAAR domain-containing protein                            |
| PP_4080         | 0.607858 |   0.0300856  |      777 | type VI secretion system baseplate subunit TssK           |
| PP_1279         | 0.574292 |   0.0462108  |      635 | alginate O-acetyltransferase                              |
| PP_1280         | 0.569506 |   0.0386554  |      793 | MBOAT family O-acyltransferase                            |
| PP_0033         | 0.547311 |   0.0901466  |      759 | phospholipid carrier-dependent glycosyltransferase        |
| PP_1282         | 0.538105 |   0.0309441  |      738 | alginate O-acetyltransferase AlgX-related protein         |
| PP_1287         | 0.516723 |   0.0287578  |      731 | glycosyltransferase family 2 protein                      |
| PP_4081         | 0.515969 |   0.0373061  |      432 | type IVB secretion system protein IcmH/DotU               |
| PP_4096         | 0.478577 |   0.0805636  |      309 | DsbA family protein                                       |
| PP_4077         | 0.476701 |   0.0193857  |      805 | type VI secretion system baseplate subunit TssF           |
| PP_4348         | 0.464519 |   0.0413648  |      515 | PLP-dependent transferase                                 |
| PP_2616         | 0.463259 |   0.038452   |      385 | type IVB secretion system protein IcmH/DotU               |
| PP_2621         | 0.432554 |   0.0179309  |      728 | type VI secretion system baseplate subunit TssF           |
| PP_2617         | 0.416514 |   0.0265862  |      532 | type VI secretion system baseplate subunit TssK           |
| PP_3618         | 0.406713 |   0.0812591  |      347 | DUF6708 domain-containing protein                         |
| PP_3616         | 0.40333  |   0.0749607  |     1149 | T6SS effector BTH_I2691 family protein                    |
| PP_2612         | 0.392733 |   0.0454525  |     1121 | T6SS effector BTH_I2691 family protein                    |
| PP_2810         | 0.373339 |   0.0822887  |      505 | DUF1329 domain-containing protein                         |
| PP_2613         | 0.365416 |   0.0453955  |      323 | DUF4123 domain-containing protein                         |
| PP_1829         | 0.360484 |   0.0481858  |      331 | alpha/beta hydrolase                                      |
| PP_2075         | 0.351324 |   0.0975831  |      379 | DUF6708 domain-containing protein                         |
| PP_2620         | 0.350445 |   0.0222349  |      340 | type VI secretion system baseplate subunit TssG           |
| PP_1748         | 0.328815 |   0.088358   |      371 | osmoprotectant NAGGN system M42 family peptidase          |
| PP_4076         | 0.326182 |   0.00797305 |      128 | type VI secretion system baseplate subunit TssE           |
| PP_3617         | 0.313598 |   0.0675067  |      268 | DUF6708 domain-containing protein                         |

Besides the T6SS genes themselves, the list is dominated by one coherent block: 9 of the 12 genes of the alginate biosynthesis operon (PP_1277-PP_1288), the longest unbroken run being PP_1282-PP_1288. Taking the whole operon, every one of its 12 genes is up, 7.6x to 179x. The gene above them, PP_1289, does not move (1.5x).

### What A6 switched off

A deleted or disrupted repressor would read as expression present in all six other lineages and absent in A6. This file first reported **0** such genes and concluded that A6 abolishes no transcript. That was an artefact of an asymmetric rule, and the conclusion is withdrawn.

The strict rule used then - a 20-fold drop *and* at most 5 raw reads - returns 0 genes, and returns 0 for every one of the seven lineages when each is made focal in turn, so it carries no information about A6. The exact mirror of the gain rule (at least 0.30 in all six others, at most 0.10 in the focal lineage) returns **1**, and only for A6:

| old_locus_tag   |   galETKM_A6 |   galETKM_A5 |   galETKM_A8 |   xylD_A1 |   xylD_A2 |   xylD_A3 |   xylD_A4 |
|:----------------|-------------:|-------------:|-------------:|----------:|----------:|----------:|----------:|
| PP_0369         |        0.068 |        1.464 |        1.833 |     0.639 |     1.074 |     0.991 |     0.751 |

results/controls/NOTES.md already recorded genes 40-50x down in A6 against both sisters, so the '0' contradicted the repository's own earlier finding.

### Is the rule specific to A6?

It was asserted that only A6 moves, without running the rule the other way round. Doing that is less tidy and more informative:

| lineage    |   gained |   lost |   highest gained level |
|:-----------|---------:|-------:|-----------------------:|
| galETKM_A5 |        0 |      0 |                   0    |
| galETKM_A6 |       46 |      1 |                   4.9  |
| galETKM_A8 |        0 |      0 |                   0    |
| xylD_A1    |        0 |      0 |                   0    |
| xylD_A2    |        0 |      0 |                   0    |
| xylD_A3    |        0 |      0 |                   0    |
| xylD_A4    |       12 |      0 |                   0.62 |

A6 is not unique in having a lineage-specific set, only in its size and content. xylD_A4 returns 12 genes, but all of them sit between 0.30 and 0.62 - just over the threshold - and they are mostly hypothetical proteins plus a run through a prophage region (PP_3871-PP_3916). A6's 46 reach 4.9 and include complete annotated operons. So '46 against 0' is really '46 against 12 marginal ones and five zeros', which is still a clear difference but a calibrated one.

### hcp2 and hcp3 at MAPQ >= 10

CLAUDE.md requires these two to be reported with a MAPQ >= 10 count beside the all-reads count, because they are 99.4 % identical over 516 bp and reads multi-map between them. That was missing from the first version of this file, and it is not a formality: the gain rule returns 46 genes on all reads and 45 at MAPQ >= 10, with hcp2 and hcp3 entering the list once the multi-mappers are dropped.

| old_locus_tag   |   level_all |   level_Q10 |   reads_all_A6 |   reads_Q10_A6 |   level_all_others |   level_Q10_others |
|:----------------|------------:|------------:|---------------:|---------------:|-------------------:|-------------------:|
| PP_4082         |       4.894 |       1.802 |           2408 |            886 |              0.159 |              0.051 |
| PP_2615         |       4.663 |       1.537 |           2295 |            756 |              0.157 |              0.041 |

## The AlgU operon itself

AlgU transcribes its own operon, so algU-mucABCD reads out AlgU activity. In A6 all four genes are up and in no other lineage is any of them:

| old_locus_tag   |   galETKM_A5 |   galETKM_A6 |   galETKM_A8 |   xylD_A1 |   xylD_A2 |   xylD_A3 |   xylD_A4 |
|:----------------|-------------:|-------------:|-------------:|----------:|----------:|----------:|----------:|
| PP_1427         |        9.043 |       20.235 |        9.474 |     7.283 |     6.997 |     7.92  |     8.821 |
| PP_1428         |        3.587 |       12.925 |        4.338 |     3.038 |     3.393 |     4.711 |     4.404 |
| PP_1429         |        2.704 |        7.985 |        3.371 |     3.09  |     2.627 |     2.944 |     3.49  |
| PP_1430         |        5.816 |       35.306 |        7.833 |     5.446 |     5.151 |     5.496 |     5.22  |

## Held out: everything the hypothesis did not come from

Two designs, because they fail differently. The first correlates LEVELS across the 81 stranded libraries outside the discovery study; the second correlates FOLD CHANGES across independent contrasts, which is the better-posed question because a level is dominated by which study it came from. Both compare against a null of same-sized, expression-matched gene sets - the comparison T14 found the pre-registered rule C had got wrong.

| set                      | target   |   n_libraries |   reporter_n |   rho |   null_p95 |   null_n |   band_n |   percentile | above_null_p95   | design                        |   n_contrasts |
|:-------------------------|:---------|--------------:|-------------:|------:|-----------:|---------:|---------:|-------------:|:-----------------|:------------------------------|--------------:|
| tssB3 vs algU operon     | PP_2624  |            81 |            4 | 0.18  |      0.328 |     2000 |      373 |         81.2 | False            | levels across libraries       |           nan |
| tssB2 vs algU operon     | PP_4074  |            81 |            4 | 0.029 |      0.44  |     2000 |      373 |         35.5 | False            | levels across libraries       |           nan |
| tssB3 vs alginate operon | PP_2624  |            81 |           12 | 0.215 |      0.262 |     2000 |      720 |         90.6 | False            | levels across libraries       |           nan |
| tssB2 vs alginate operon | PP_4074  |            81 |           12 | 0.173 |      0.324 |     2000 |      720 |         80.3 | False            | levels across libraries       |           nan |
| tssB3 vs algU operon     | nan      |           nan |          nan | 0.212 |      0.36  |     2000 |      582 |         82.3 | False            | fold changes across contrasts |            19 |
| tssB2 vs algU operon     | nan      |           nan |          nan | 0.266 |      0.424 |     2000 |      582 |         82.8 | False            | fold changes across contrasts |            23 |
| tssB3 vs alginate operon | nan      |           nan |          nan | 0.123 |      0.412 |     2000 |      963 |         56.1 | False            | fold changes across contrasts |            19 |
| tssB2 vs alginate operon | nan      |           nan |          nan | 0.246 |      0.439 |     2000 |      963 |         69.2 | False            | fold changes across contrasts |            23 |

**Every one of the eight tests fails to reject its null.** No reporter set tracks K2 or K3 better than expression-matched random sets of the same size.

That is a failure to demonstrate coupling, which is not the same as demonstrating its absence, and the earlier wording here ('K2/K3 are not generally coupled to AlgU activity') overstated it. These tests are underpowered: rejection needs rho above the null's 95th percentile, so the minimum detectable correlation is 0.26 to 0.44 across the eight, and the 95 % confidence interval on the headline 0.212 runs from about -0.27 to +0.61. A real moderate coupling of rho 0.3 would be missed more often than not. What the tests do establish is that nothing strong enough to carry the A6 effect is visible, and that the hypothesis gets no support from them.

Two further limits of this design, found by the audit and not yet fixed in the data: 3 of the 19 contrasts take tssB3 from unstranded (-s 0) libraries, which CLAUDE.md warns measures mostly antisense for low-expressed K2/K3 genes; and `controls:H4_allQ10` was in the list until the audit although it equals H1 + H3 at r = 0.999991, being the interaction arm of one 2x2 factorial. It has been removed, which is why these numbers differ slightly from the first committed version.

One number here is a correction rather than a result. Globbing every DESeq2 table instead of naming one per contrast counts the same experiment up to five times (`P011_sense`, `P011_senseQ10`, `P011_noBad_sense`, `P011_noBad_senseQ10` and the panel's own `S02` are all the 60-minute salt arm). Done that way the contrast-space correlation reads rho 0.388 at p 0.023, which looks like support. Deduplicated it is 0.192, below its null. The inflated version was computed and discarded in this session; it is recorded here because it is the kind of number that survives into a result if nobody writes down that it was wrong.

## What actually tracks K3 unit B, genome-wide

docs/TASKS.md asked for operons whose expression tracks K2/K3, as the route to a candidate regulator that needs no new data. Ranking all 5,477 genes by how their fold change follows tssB3 across the 19 held-out contrasts gives an answer, though not the kind the task expected. After the K3 cluster itself, the best-correlated neighbourhood in the genome is **PP_2225-PP_2230, a complete Mrp-type monovalent cation/H+ antiporter** (subunits G, F, E, D, C, A). It is one operon: six genes on the minus strand, with stop and start codons overlapping by 4 bp at four junctions and 1 bp at the fifth.

Every subunit correlates on its own (rho 0.52 to 0.79) and the operon median is +0.807. It is robust to how the contrasts are chosen: leave-one-contrast-out and leave-one-study-out both stay in the high 0.7s to low 0.8s.

**The reciprocal test is the strongest thing here, and it needs no null.** Turn the question round and rank the whole genome against the *operon's* median instead of against tssB3. Of 5,486 genes, tssB3 comes 3rd, at rho +0.807 - ahead of four of the operon's own six subunits. The best gene that is neither a subunit nor tssB3 is PP_2592 at +0.692, and the genome-wide 99th percentile of |rho| against the operon is 0.495. The operon is not a promiscuous correlator: apart from its own subunits, the gene in this genome whose fold changes best follow it is tssB3.

| contrasts                  |   n |   rho |   null_p95 |   null_p99 |   percentile | above_null_p99   |
|:---------------------------|----:|------:|-----------:|-----------:|-------------:|:-----------------|
| all held-out contrasts     |  19 | 0.807 |      0.325 |      0.495 |        100   | True             |
| salt contrasts dropped     |  16 | 0.788 |      0.362 |      0.556 |         99.9 | True             |
| stress panel only, no salt |   8 | 0.833 |      0.571 |      0.762 |         99.7 | True             |
| no stress panel at all     |   8 | 0.881 |      0.69  |      0.786 |         99.9 | True             |

|   rho | from    | to      | from_product                                   | to_product                                     |
|------:|:--------|:--------|:-----------------------------------------------|:-----------------------------------------------|
| 0.825 | PP_2624 | PP_2629 | type VI secretion system contractile sheath sm | BcsE family c-di-GMP-binding protein           |
| 0.807 | PP_2225 | PP_2230 | Na+/H+ antiporter subunit G                    | monovalent cation/H+ antiporter subunit A      |
| 0.795 | PP_2226 | PP_2231 | K+/H+ antiporter subunit F                     | DMT family transporter                         |
| 0.74  | PP_2224 | PP_2229 | hypothetical protein                           | Na+/H+ antiporter subunit C                    |
| 0.733 | PP_2228 | PP_2233 | monovalent cation/H+ antiporter subunit D      | cysteine hydrolase family protein              |
| 0.726 | PP_2622 | PP_2627 | type VI secretion system baseplate subunit Tss | type VI secretion system membrane subunit TssM |
| 0.714 | PP_2620 | PP_2625 | type VI secretion system baseplate subunit Tss | type VI secretion system-associated protein Va |
| 0.705 | PP_2227 | PP_2232 | Na+/H+ antiporter subunit E                    | helix-turn-helix domain-containing protein     |

**What the two nulls are worth, which is less than the first version of this file claimed.** The expression-matched null is size- and expression-matched but not coherence-matched: a random six-gene draw does not co-vary, while any real operon does, so it is a straw man for an operon. The positional null is worse than weak, it is circular - this operon was *selected* as the top-ranked non-K3 neighbourhood by the very scan the window test then grades it against, and the one window that beats it contains tssB3 itself. Neither null supports a p-value. What they do support is the weaker and still useful statement that the operon is the top non-T6SS hit of an unbiased genome-wide ranking.

A caution on that ranking: about 5,480 genes were scored, so roughly 55 sit above any 99th percentile by chance. A single high gene means nothing. This one is worth reporting because its six members agree and because they form one annotated operon, not because it cleared a null.

**It reaches K3 unit B and nothing else.** The same ranking applied to every T6SS cluster separates them cleanly, and K1 is the internal negative control - if this were just 'T6SS genes drift together under stress', the functional system would show it too:

| cluster   |   n_genes |   median_rho |   max_rho |
|:----------|----------:|-------------:|----------:|
| K3 unit B |        13 |        0.406 |     0.807 |
| K3 unit A |         3 |        0.292 |     0.346 |
| K2 unit B |         9 |        0.241 |     0.429 |
| K2 unit A |         3 |        0.218 |     0.301 |
| K1        |        22 |        0.07  |     0.309 |

Against a genome-wide |rho| 99th percentile of 0.495, five of K3 unit B's thirteen genes clear it and no gene of K3 unit A, K2 or K1 does. K1 sits at a median of about 0.07, which is nothing.

Inside unit B there is also a gradient. The unit is transcribed from the gap, so PP_2624 is promoter-proximal and PP_2610 distal, and the correlation falls away with distance: Spearman -0.615, p = 0.025 over 13 genes, from +0.81 at tssB3 to about +0.21 at the far end. That is the shape expected if the signal enters at that promoter, and it is not the shape of a genome-wide artefact.

**No regulator falls out of it.** The obvious local candidate is PP_2232, a helix-turn-helix protein transcribed divergently from the operon's distal end, which is where a dedicated regulator usually sits. It does not track tssB3: rho -0.219, the 17th percentile of the genome-wide ranking. Nor does PP_2234, the GlxA-family regulator beyond it, at -0.114. The A6 regulator candidates were tested the same way and also fail - PP_4464, a LysR regulator that goes from 0.11 to 15.97 in A6 alone, reaches only the 72nd percentile, PP_4424 the 89th, and the PP_2906/PP_2907 two-component pair the 29th and 6th. So this task's hoped-for output, a named candidate regulator, is not delivered by any route tried here.

**And the amplitude is small.** The earlier wording here, that the promoter 'rises and falls with' cation/proton homeostasis, overstated what is in the data. Across these contrasts the antiporter's median log2FC runs only -0.87 to +0.81 and stays within +/-0.5 in 16 of 19, while tssB3 swings -1.83 to +5.99. Even in the 60-minute salt arm it moves +0.339 log2 (1.26x), with two of six subunits significant and PP_2225 going the other way. The operon is one of the *stabler* gene sets in the genome. So the honest statement is about rank, not amplitude: among all genes, the small movements of this operon follow the large movements of tssB3 more closely than any other operon's do. That is a lead worth testing, not a measured response.

### Does A6 use that route? The data cannot say

| old_locus_tag   |    A6 |   median_others |   reads_A6 |   ratio | product                                 |
|:----------------|------:|----------------:|-----------:|--------:|:----------------------------------------|
| PP_2225         | 0.818 |           0.936 |        286 |    0.87 | Na+/H+ antiporter subunit G             |
| PP_2226         | 0.143 |           0.148 |         38 |    0.97 | K+/H+ antiporter subunit F              |
| PP_2227         | 0.232 |           0.255 |        108 |    0.91 | Na+/H+ antiporter subunit E             |
| PP_2228         | 0.443 |           0.44  |        710 |    1.01 | monovalent cation/H+ antiporter subunit |
| PP_2229         | 0.271 |           0.335 |         89 |    0.81 | Na+/H+ antiporter subunit C             |
| PP_2230         | 0.828 |           0.982 |       2300 |    0.84 | monovalent cation/H+ antiporter subunit |

This table was published with the reading that A6, which has the promoter fully on, leaves the antiporter untouched - and so that there must be two different routes to the promoter. **That reading is withdrawn.** It compared 0.81-1.01x against 'tssB3 113x up', which is a category error once the paragraph above is taken seriously: the antiporter never moves much anywhere, so its not moving in A6 carries no information.

Tested properly it is a non-result. Taking each lineage's antiporter level relative to its own genome-wide median, the six others give -1.200 +/- 0.215 (log2) and A6 gives -1.380: t = -0.77, p = 0.47. A6 sits inside the lineage scatter, and A8 at -1.573 is further from the mean than A6 is. The design also lacks the resolution to exclude salt-arm-level engagement, which would be a change of about +0.34 log2. A6's NAGGN induction is a fifth to a third of the salt arm's in log2, and scaled by that the predicted antiporter change is around 1.05-1.09x - below this panel's lineage scatter either way.

So 'two routes' is withdrawn as well. One isolate, sequenced twice, cannot carry it, and the second route was AlgU, which fails all eight of its own held-out tests.

## The mutation scan, and what this repository already knew about mvaT

`pipeline/ale_variants.py` piles up the six galETKM libraries already in data/bam/ALE/ - it aligns nothing itself - and looks for positions where both libraries of one lineage carry the same non-reference allele at >= 90 % of their reads while every library of the other two is >= 95 % reference AND carries that allele in <= 5 % of its reads. Each lineage is made focal in turn, because 'A6 carries N differences' means nothing without knowing what a lineage normally carries.

**It saw 4,014,414 positions - 65 % of the chromosome.** Each lineage's two libraries are two sequencing runs of ONE isolate, so agreement between them rules out a sequencing error, not a mixed culture.

**And the missing third is not spread evenly - it sits on exactly the loci this task is about.** The filter needs ten reads in all six libraries, and K2/K3 are about a hundredfold off in A5 and A8, so the genes whose switch we are trying to explain are the ones least visible to the scan (`results/algu/ale_scan_footprint.json`):

| region                  |     bp |   scannable bp |   % scannable |
|:------------------------|-------:|---------------:|--------------:|
| K3 cluster PP_2610-2627 | 25,001 |          3,310 |          13.2 |
| K3 unit B promoter gap  |    326 |              0 |           0   |
| tssB3 PP_2624           |    504 |              0 |           0   |
| K2 cluster PP_4071-4085 | 22,001 |          5,135 |          23.3 |
| K2 unit B promoter gap  |    275 |              0 |           0   |
| mvaT PP_1366            |    378 |            378 |         100   |
| convergence window      | 20,001 |         19,871 |          99.4 |

Read the K3 unit-B promoter gap row before taking anything below as a null result. **A cis lesion in the promoter T13 located could not have been detected by this SCAN at all.** Nor could one inside tssB3.

But that is a limit of the scan's lineage-specificity filter, not of the data, and I first wrote it as though it were both. The filter needs >= 10 reads in all six libraries; A5 and A8 have essentially none there because the locus is OFF in them. A6's own libraries read it deeply:

| region                 |   bp |   bp readable in A6 |   min depth across the region |   worst non-reference fraction |
|:-----------------------|-----:|--------------------:|------------------------------:|-------------------------------:|
| K3 unit B promoter gap |  326 |                 326 |                             5 |                          0.053 |
| tssB3 (PP_2624)        |  504 |                 504 |                            18 |                          0.061 |

So the simple version of the cis hypothesis - a fixed point mutation or small indel in A6's K3 unit-B promoter or in tssB3 - **is excluded by data already on disk**, not merely undetected. That cuts the other way from how I first framed it, and it raises what weight the mvaT lead can carry. Two caveats keep it from being decisive: this is RNA-seq, so it tests only sequence that is transcribed in A6 (it says nothing about A5 and A8, whose promoters are silent and therefore unreadable), and a large structural variant further upstream would still be invisible - though the per-base minimum depth across every one of the 326 bp argues against an insertion inside the gap itself.

The convergence window, by contrast, is 99 % scannable, which is why the permutation null below draws from the footprint rather than from the chromosome. That change is a matter of correctness, not of rescuing the number: drawing uniformly instead moves the scan statistic by less than Monte-Carlo noise. Where the footprint matters by about sevenfold is the naive single-window Poisson this replaced.

| focal lineage   |   fixed differences |   transitions |   transversions |   indels |   protein-changing |
|:----------------|--------------------:|--------------:|----------------:|---------:|-------------------:|
| A5              |                   5 |             2 |               2 |        1 |                  5 |
| A6              |                  10 |             6 |               4 |        0 |                  6 |
| A8              |                   4 |             2 |               2 |        0 |                  3 |

A6's differences, with the protein-level effect computed from the CDS:

|     pos | ref   | alt   | gene    | gene_name   | effect           | product                                        |
|--------:|:------|:------|:--------|:------------|:-----------------|:-----------------------------------------------|
| 1158166 | C     | T     | PP_1015 |             | missense A100V   | ABC transporter substrate-binding protein      |
| 1555518 | C     | T     | PP_1366 | mvaT        | missense G99D    | histone-like nucleoid-structuring protein MvaT |
| 1823242 | A     | C     | PP_1626 | mutS        | missense V671G   | DNA mismatch repair protein MutS               |
| 2128520 | C     | T     |         |             | non-coding       | (intergenic)                                   |
| 2668499 | C     | T     | PP_2338 | prpD        | synonymous N117N | 2-methylcitrate dehydratase                    |
| 3306267 | C     | G     | PP_2907 |             | missense G188R   | response regulator transcription factor        |
| 4440483 | T     | C     |         |             | synonymous V46V  | hypothetical protein                           |
| 4635697 | A     | T     | PP_4099 | uvrY        | missense M20K    | response regulator transcription factor GacA   |
| 5211755 | G     | A     | PP_4592 |             | synonymous A65A  | phosphoethanolamine transferase                |
| 5826138 | T     | G     | PP_5104 |             | missense T53P    | thiazole synthase                              |

### The scan works, and the evidence is not the T6SS

Of the 19 differences across all three lineages, **5 fall within 5.5 kb of each other** and **all three lineages are in them**. They sit in PP_1015, PP_1017, PP_1019 and the PP_1019/PP_1020 gap - all inside **PP_1015-PP_1019** (1,157,868-1,163,576, all plus strand, gaps of 133, -8, 3 and 40 bp), a carbohydrate ABC transporter and porin. The band they were counted in is wider, 1,150,000-1,170,000, and holds *edd*, *gltR*, *zwf*, *pgl* and - convergent with PP_1020 on the minus strand - the regulator **HexR**: the sugar uptake and central carbon catabolism neighbourhood, which is where lineages selected on sugars would be expected to adapt. The 20 kb band, not the 5.5 kb the variants occupy, is what the test below prices, so the p-value is the conservative one:

| focal   |     pos | gene    | effect         | product                                   |
|:--------|--------:|:--------|:---------------|:------------------------------------------|
| A5      | 1159146 | PP_1015 | missense A427T | ABC transporter substrate-binding protein |
| A5      | 1162785 | PP_1019 | NONSENSE Q185* | carbohydrate porin                        |
| A6      | 1158166 | PP_1015 | missense A100V | ABC transporter substrate-binding protein |
| A8      | 1160585 | PP_1017 | missense L133F | carbohydrate ABC transporter permease     |
| A8      | 1163641 |         | non-coding     | (intergenic)                              |

Spread uniformly over the 6.18 Mb chromosome, 0.06 variants would be expected there. A Poisson tail on that number gives p = 7e-09, and **that number is wrong**: the window was chosen after seeing where the variants fell, so it prices a single pre-specified window and this one was searched for. Permuting the positions and asking how often ANY 20 kb window collects five gives a fairer figure, **p = 5e-06** (1 of 200,000 permutations). The draws come from the scannable footprint, not the whole chromosome: a variant cannot be called where every position failed the depth filter, and this window is 99 % covered against 65 % genome-wide, so a uniform null would put mass where detection is impossible and flatter the clustering. Asking the biological question instead - how often all three lineages land in one window - gives **p = 0.007** (1498 of 200,000). The convergence is real at both, but far less extreme than the uncorrected tail suggests. These lineages were evolved on sugars - galETKM on galactose, xylD on xylose - so independent mutations in a sugar-uptake operon, one of them a nonsense codon, are what adaptive convergence looks like. That is the strongest evidence that this scan returns real mutations rather than mapping artefacts, and it arrived as a by-product rather than by design.

### Is A6 a mutator? Not on this evidence

A6 carries 10 fixed differences against 5 and 4 in its sisters, and one of A6's is a missense in **mutS**, the mismatch-repair protein - which would be a tidy explanation for carrying more. It does not reach significance on a test that is specified correctly.

I first wrote Poisson P(X >= 10 | lambda = 4.5) = 0.017. That treats lambda, estimated from two sisters, as a known constant, which throws away all the uncertainty in the null and makes the p-value anti-conservative. It has a tell: correcting the double-counted deletion made the data cleaner and the p-value *smaller* (0.032 to 0.017), which is not how a sound test behaves. Conditioning on the 19 differences the scan actually found and asking whether A6's share beats a third - the exact test here - gives binomial(19, 1/3), **P(X >= 10) = 0.065**. Not significant, and that is before charging for having picked the test after seeing the number.

A5 carries a frameshift and a nonsense codon of its own, so a handful of fixed changes is simply what these lineages do. If anyone ever sequences these isolates the mutS allele is worth a look; nothing here establishes a mutator phenotype.

It matters for how much weight the next finding can carry. If a lineage normally fixes about 4.5 differences, then one of A6's 10 landing in an interesting gene is not by itself surprising - which is the right prior to hold while reading what follows.

### The one that matters, and the experiment I first read backwards

**mvaT (PP_1366) carries a missense G99D in A6 and in neither sister.** MvaT is an H-NS-family nucleoid protein - the GFF calls it 'histone-like nucleoid-structuring protein MvaT' - and proteins of that family silence horizontally acquired, AT-rich DNA. K2 and K3 are exactly that kind of locus. The residue is 99 of 125; no domain assignment was retrieved (InterPro and the EBI Proteins API return nothing for this accession), so whether it falls in the DNA-binding region is NOT established here.

Three things in this repository bear on it, and they do not agree.

**1. For, in fact - and I had this backwards.** The HNS study's `turA` IS this gene: results/controls/NOTES.md records turA as PP_1366, mvaT, and the counts confirm it - 468 to 631 CPM in the four wild-type libraries against 0.22 to 9.01 in the four deletion libraries. So this project already contains a mvaT knockout, and it has four arms, not two.

I drew a negative from H2 and called it decisive. That was wrong twice over. H1 is equally a single-variable turA contrast - the plasmid is present in BOTH its arms, so it cancels exactly as its absence does in H2 - and in H1 the deletion raises K3 unit B:

| contrast                             |   unit B median log2FC | significant   | sig vs background   | vs K1           | tssB3          |   tssB3 padj |
|:-------------------------------------|-----------------------:|:--------------|:--------------------|:----------------|:---------------|-------------:|
| H1  turA deleted, pCAR1 in both arms |                  0.786 | 9/15          | 23% bg, p=0.002     | +0.36, p=0.0004 | +1.07 +/- 0.33 |       0.0042 |
| H2  turA deleted, no plasmid         |                 -0.046 | 0/15          | 4% bg, p=1.000      | +0.52, p=0.9999 | +0.66 +/- 0.54 |       0.6522 |
| turA main effect, all 8 libraries    |                  0.457 | 3/15          | 15% bg, p=0.403     | +0.48, p=0.6731 | +0.92 +/- 0.26 |       0.0047 |
| turA x plasmid interaction           |                  0.843 | 1/15          | 8% bg, p=0.693      | -0.33, p=0.0000 | +0.49 +/- 0.54 |       0.5765 |
| plasmid main effect (turA intact)    |                  1.071 | 11/15         | 40% bg, p=0.002     | +0.20, p=0.0001 | +0.93 +/- 0.26 |       0.0017 |

Two columns there are controls the first version of this section did not have, and they change how the rows read. **`sig vs background`** prices `significant` against the rate of up-significant genes in unit B's own baseMean band in that same contrast - H1 is a loud contrast, where 43 % of the genome moves, so 9 of 15 has to beat 23 %, not zero. **`vs K1`** is this file's own internal control for T6SS-wide drift: K1 is the functional cluster that A6 does not switch on.

They split the rows. H1 passes both - 9/15 against a 23 % background is p = 0.002, and unit B rises above K1 at p = 0.0004. The turA main effect passes neither: 3/15 is exactly its background, and its unit B is indistinguishable from K1 (p = 0.67), so I should not have called it one of 'the analyses that can see it' - its tssB3 result is a single-gene finding, not a unit-level one. And the plasmid's own effect passes both more strongly than turA does.

The interaction row is the one this section previously left out altogether, though the file has been on disk since T10. It is the contrast that would say whether turA's effect needs the plasmid - which matters, because A6 carries no plasmid. Its point estimate puts most of the turA effect inside the plasmid-bearing background, but at padj 0.58 with a 95 % interval from -0.57 to +1.54 it settles nothing. **Plasmid-dependence is neither demonstrated nor excluded, and the inference from this knockout to A6 rests on it not being the case.**

**Deleting mvaT raises K3 unit B, and H1 is the one contrast that shows it while passing both controls.** H2's silence is not a result either:

- H2's unit-B genes sit at baseMean 29 against 105 in H1, with median lfcSE 0.52 against 0.28. Its tssB3 estimate is +0.66 +/- 0.54, a 95 % interval of 0.75x to 3.29x. It cannot exclude a three-fold rise, so 0 of 15 is this contrast's detection limit, not an absence.
- Worse, the HNS study is unstranded, and by this repository's own K3 unit B antisense ceiling - 0.1593, the 95th percentile of the 68 of 77 stranded libraries in the pool, or 0.1853 at the outright maximum (results/controls/ceiling/) - **both H2 arms sit below it on either measure**: turA_noplasmid at [0.73, 0.89] and WT_noplasmid at [0.75, 0.8] times the 95th percentile, [0.63, 0.77] and [0.65, 0.7] times the maximum. Antisense alone accounts for everything H2 measures on this unit. H1's arms clear it: WT_pCAR1 at [1.1, 1.3] and turA_pCAR1 at [2.1, 2.11]. Against the strict maximum that weakens at one arm - WT_pCAR1 [0.96, 1.13], so its second library sits a hair below - while the arm the argument turns on, turA_pCAR1, is [1.82, 1.83] and clears either ceiling comfortably. The contrast I used for a negative is the one in which the signal is not measurable; the contrast I ignored is the one where it is - and there the deletion roughly doubles it.

Two things still stand against reading this as the answer, though the first is smaller than I first made it. The effect is a fraction of A6's - but the comparison has to be like for like, and my first version was not. **A6's 27x is a SENSE-only ratio (fc_s2); the HNS study is unstranded, so the knockout's ~2x is an all-reads number.** Putting A6 on the same footing, all reads, gives **5.4x**, not 27x. The gap is real but it is about threefold, not thirteenfold. (Either statistic is A6's mean over the unit's genes against the median of the six sister lineages' means. This is the same sense/antisense confusion the paragraph above uses to disqualify H2, and I walked into it one paragraph later.) And the plasmid's own main effect on this unit is larger than turA's (+1.07 against +0.46), so mvaT is not the only thing in that experiment moving K3. But the knockout no longer argues against the A6 allele. It argues for it - weakly, from one of the five contrasts, and at a magnitude a few times short of A6's rather than an order of magnitude short.

And KT2440 carries five MvaT/MvaU-family nucleoid proteins, not one (PP_0017, PP_1366/mvaT, PP_2947, PP_3693, PP_3765, by CDS product in the annotation). When turA is deleted the others surge:

| contrast   | gene                |   baseMean |   log2FC |   padj |
|:-----------|:--------------------|-----------:|---------:|-------:|
| H2         | PP_0017             |        252 |     0.5  | 0.5    |
| H2         | PP_1366 (mvaT/turA) |       1193 |   -10.05 | 8e-35  |
| H2         | PP_2947             |       1332 |     2.41 | 3e-13  |
| H2         | PP_3693             |       2289 |     2.57 | 2e-15  |
| H2         | PP_3765             |        861 |     1.73 | 1e-05  |
| H1         | PP_0017             |        237 |    -0.88 | 0.0003 |
| H1         | PP_1366 (mvaT/turA) |       2009 |    -7.55 | 6e-08  |
| H1         | PP_2947             |       1254 |     1.16 | 4e-08  |
| H1         | PP_3693             |       1518 |     0.8  | 2e-06  |
| H1         | PP_3765             |        734 |     1.06 | 1e-09  |

Three paralogues rise 3.3 to 5.9-fold in H2, at padj 3e-13, 2e-15 and 1e-05, and all three rise again in H1. So even H1 measures 'one silencer gone, three others surging', which is a floor on what losing MvaT-family silencing does, not a measure of it. A6's own family levels - PP_0017 1.95x, PP_1366 2.56x, PP_2947 1.89x, PP_3693 1.66x, PP_3765 1.06x - show nothing like that compensation, which is what a missense that is still transcribed, and still able to join a complex, would look like. That last step is a hypothesis, not a result.

**2. Not evidence, once the selection bias is removed.** A6's 46 gained genes do move up when mvaT is deleted - median log2FC +0.186 against -0.011 for every other gene, Mann-Whitney p = 0.003. That comparison is the wrong one. The set was selected for being OFF in six lineages, which is a selection on low expression, and it is being compared with genes expressed far higher (median baseMean 48 against 237). Replacing each gained gene with a non-gained gene of similar coverage, 10,000 times, prices that bias:

| contrast                     |   observed median |   expression-matched null |   p (matched) | survives   |
|:-----------------------------|------------------:|--------------------------:|--------------:|:-----------|
| H2  mvaT deleted, no plasmid |             0.186 |                      0.02 |        0.0528 | no         |
| H3  pCAR1 alone, mvaT intact |             0.66  |                      0.28 |        0.0002 | yes        |

The 46 genes are also not 46 independent observations: they form 23 runs of adjacent genes (20 allowing a one-gene gap), and operon members share a transcript. Collapsing each run to one value, with and without the expression matching, and at both thresholds so the choice cannot be made to suit the argument:

| contrast                          |   blocks (adjacent) |   p blocks only (adjacent) |   p blocks + matched (adjacent) |   blocks (gap<=2) |   p blocks only (gap<=2) |   p blocks + matched (gap<=2) |
|:----------------------------------|--------------------:|---------------------------:|--------------------------------:|------------------:|-------------------------:|------------------------------:|
| H1  turA deleted, pCAR1 both arms |                  23 |                     0      |                          0      |                20 |                   0      |                        0      |
| H2  turA deleted, no plasmid      |                  23 |                     0.0163 |                          0.119  |                20 |                   0.0149 |                        0.0215 |
| H3  pCAR1 alone, turA intact      |                  23 |                     0      |                          0.0006 |                20 |                   0      |                        0.0003 |

**The run-collapse alone does not kill H2** - it holds at p = 0.016 and 0.015 at the two thresholds - so the non-independence is not what sinks it. Nor, it turns out, does the expression matching sink it cleanly. Under both controls H1 (0.0000 and 0.0000) and H3 (0.0006 and 0.0003) survive at either threshold, but **H2 straddles 0.05**: 0.119 grouping only adjacent genes, 0.0215 allowing a one-gene gap. Nothing in the biology picks between those two groupings, so the honest reading is that this test does not resolve H2 either way.

I have now been wrong about this row twice in opposite directions, so it is worth saying what moved it. First I called it decisive evidence against; then I said the expression matching retired it, quoting 0.16 to 0.21. Those figures came from a null whose draws were single genes while the target was a median over blocks - a median over k genes varies less than one gene, so the null was too wide and the test too conservative. Rebuilding each null block from as many expression-matched genes as the real one holds gives the numbers above. The direction of that correction was predictable; its size was not, and it is what moves the looser threshold under 0.05.

**The mvaT deletion effect is not established here either way.** The plasmid effect is, comfortably - and the plasmid is not mvaT. T10 reached the same place from the other direction and its wording stands: fitted as the 2x2 it is, the plasmid dominates.

**3. For, very weakly.** mvaT's own transcript is 336 in A6 against 116 to 158 in the six other lineages - about 2.6 times up. The contrast that was actually fitted says the same with a p-value: in L1 mvaT is +1.264 log2 at padj 5e-13 on baseMean 36,010, while the sister placebo L5 gives -0.048 at padj 0.82. H-NS-family proteins repress their own promoters, so a non-functional allele being over-transcribed is the expected shape. But A6 is a lineage in which a great deal moves: +1.35 log2 puts mvaT at the 92nd percentile, with 786 genes (14 %) shifting further. That is an ordinary shift in this lineage, not a flag. And a transcript level cannot tell a broken protein from a regulated one.

**4. For, and this one holds up.** H-NS-family silencers bind AT-rich DNA, so their targets should be AT-rich. A6's gained genes are: median GC 59.9 % against 62.6 % for all 5,561 genes (Mann-Whitney p = 2.5e-05), and 22 % of them sit below 55 % GC against 8.1 % genome-wide. Low-expressed genes could be AT-rich by themselves, which would produce this for free - they are not: expression and GC correlate at Spearman +0.066 in this genome. Matching on coverage from an independent dataset and redrawing 10,000 times, the matched null sits at 62.3 % against the observed 59.9 %, **p = 0.0030**. For scale, K3 and K2 themselves sit near 60.4 % and K1 - the functional, presumably ancestral system - sits at the genome average. The effect is real and small, and it is the one piece of positive evidence here that survives its own control. Note what it does and does not say: A6's new genes are the kind of DNA an H-NS-family protein silences. It does not name mvaT, and KT2440 has other H-NS-family proteins - turB among them, in this repository's own HNS study.

## Two arms that break the link in opposite directions

The first version of this section called these a *double dissociation*. That label is withdrawn: a dissociation is a manipulation, and AlgU is never manipulated here. There is no algU or mucA mutant anywhere in this repository - both arms are observational contrasts in which AlgU happened to move or not. The two rows also share their control libraries. What follows is evidence, not a demonstration.

| experiment                                |   rpoE log2FC |   rpoE padj |   algD log2FC |   algD padj |   tssB3 log2FC |   tssB3 padj |   tssB2 log2FC | reading                                                 |
|:------------------------------------------|--------------:|------------:|--------------:|------------:|---------------:|-------------:|---------------:|:--------------------------------------------------------|
| 7 min salt (GSE85475)                     |         -0.27 |      0.2    |          0.11 |       0.9   |           4.86 |        6e-16 |           4.1  | T6SS on, AlgU flat -> AlgU is NOT NECESSARY             |
| 60 min salt (GSE85475)                    |          3.95 |      1e-124 |          5.91 |       3e-80 |           5.99 |        7e-26 |           4.45 | both on - the state A6 is in                            |
| independently evolved lineage (GSE149827) |          2.96 |      8e-63  |          6.29 |       5e-77 |           0.24 |        0.8   |           1.51 | AlgU and alginate on, K3 flat -> AlgU is NOT SUFFICIENT |

**Not necessary** is the stronger arm. A 7-minute salt shock drives tssB3 +4.86 (padj 6e-16) while rpoE sits at -0.27 with a tight interval (baseMean 1110, 95 % CI about -0.56 to +0.02) - a real exclusion. The algD half of that arm is not: its interval spans roughly -1.0 to +1.2 and 6 of the alginate genes are not testable there, so the arm rests on rpoE alone.

**Not sufficient** is weaker than it was written. An independently evolved KT2440 lineage switches rpoE +2.96 (padj 8e-63) and algD +6.29 (padj 5e-77) with tssB3 at +0.24, padj 0.81. But baseMean there is 7.95 with lfcSE 0.649 and no shrinkage, so the 95 % interval is about -1.04 to +1.51: the arm cannot exclude a 2.8-fold induction of tssB3, and 'K3 flat' should read 'excludes anything above ~2.8x'. What it does exclude is an A6-sized effect: tssB3 is +6.69 in log2 against A6's sisters, about 100-fold, roughly 37 times the bound this arm sets. K2 is weaker still: tssB2 is +1.51 (padj 9e-4) and tssC2 +1.03 (padj 4e-4), and tssB2 minus tssB3 is 1.28 +/- 0.77, z = 1.66, p = 0.10, so K2 and K3 are not statistically distinguishable in that contrast.

The three states are also not matched, which the table hides by not showing A6. In log2, rpoE moves +1.16 in A6 against its sisters, +2.96 in the evolved strain and +3.95 at 60-minute salt; mucD moves +2.41, +0.76 and +2.67. Calling them 'the same mucoid-like state' papers over threefold differences in opposite directions, in different genetic backgrounds.

So the AlgU finding describes the state A6 is in. It does not explain the switch.

## The stress panel

| arm   | condition              |   algU operon |   rpoE PP_1427 |   mucD PP_1430 |   alginate |   tssB3 |   tssB2 |   K1 median |
|:------|:-----------------------|--------------:|---------------:|---------------:|-----------:|--------:|--------:|------------:|
| S01   | NaCl 7 min             |         -0.06 |          -0.27 |           0.16 |       0.12 |    4.86 |    4.1  |       -0.19 |
| S02   | NaCl 60 min            |          4.13 |           3.95 |           2.67 |       4.99 |    5.99 |    4.45 |        3.05 |
| S11   | 0.35 M NaCl 30 min     |          0.96 |           1.45 |           0    |      -1.09 |    4.49 |    2.25 |        0.49 |
| S18   | toluene / mixed carbon |         -0.15 |          -0.16 |          -0.17 |      -0.01 |    4.44 |    1.03 |        0.74 |
| S03   | imipenem 7 min         |          0.31 |           0.58 |          -0.13 |      -0.13 |   -1.83 |  nan    |       -0.06 |
| S04   | imipenem 60 min        |          0.14 |           0.48 |          -0.22 |       0.04 |   -1.07 |  nan    |       -0.03 |
| S05   | H2O2 7 min             |          0.61 |           1.33 |          -0.57 |       0.06 |    0.14 |    1.89 |       -0.54 |
| S06   | H2O2 60 min            |         -0.02 |          -0.03 |          -0.05 |       0.31 |   -1.16 |  nan    |       -1.22 |
| S12   | H2O2 5 mM              |          0.76 |           0.79 |           0.43 |      -0.92 |    1.71 |   -2.07 |       -0.93 |
| S13   | Cu                     |         -0.67 |          -0.5  |          -1.6  |       0.04 |  nan    |   -1.13 |        0.12 |
| S14   | Zn                     |          0.29 |           0.38 |           0.2  |      -0    |  nan    |    0.4  |        0.67 |
| S15   | iron starvation        |         -0.1  |          -0.1  |          -0.46 |       0.57 |  nan    |   -0.45 |        0.68 |
| S16   | N-source shift         |         -0.17 |           0.07 |           0.68 |      -0.97 |    2.21 |    1.06 |       -0.92 |
| S17   | no trace elements      |         -0.03 |          -0.15 |          -0.75 |       1.16 |  nan    |    0.11 |        0.88 |
| S19   | CAMHB                  |          0.63 |           0.75 |           0.14 |       0.52 |  nan    |    0.01 |        0.83 |
| S20   | ceftazidime            |          0.31 |           0.34 |           0.21 |      -0.27 |   -1.71 |   -0.46 |       -0.2  |

## What this does not show

- **The mutation is not named.** The ENA sweep of 2026-12-21 found no DNA-seq for these isolates: PRJNA655507 holds 14 runs, all RNA-Seq, and its BioSamples carry no runs elsewhere. In *Pseudomonas* this state is usually a *mucA* lesion, but that is a guess from the phenotype, not a result. This file previously said the mutation 'cannot be' named; that was too strong, and it contradicted `pipeline/ale_variants.py` in the same commit. A point mutation inside a well-expressed shared gene IS visible in these reads, and the three galETKM lineages were piled up to look for one - the script aligns nothing, it reads the BAMs run_sample.sh had already produced. What the SCAN cannot see is anything lacking coverage in all six libraries, which includes the K2 and K3 promoters. But A6's own libraries DO read its K3 unit-B promoter and tssB3, and find them reference, so the simplest cis explanation is excluded rather than merely unexamined - see the coverage table in the scan section and `results/algu/ale_scan_footprint.json`.
- **A6's two libraries are two sequencing runs of one isolate**, so nothing here carries lineage-level biological replication on the A6 side.
- **Correlation across libraries is not a regulon.** Nothing here shows AlgU binds these promoters, or acts directly rather than through something it controls.
- **The 7-minute dissociation is one arm of one study.** It says AlgU is not needed for the early response; it does not say what is.

---

## Cross-reference, 2026-12-28: what T11 does to H1

The argument above turns on **H1** — turA deleted, pCAR1 in both arms, unit B median +0.786.
T11 refitted that same contrast as **A1** inside the 28-sample matrix of PRJNA602340
(`results/plasmid_nap/`). Three things follow, and they do not all point the same way.

- **It is the same four runs.** `pipeline/deseq2.py` subsets the counts to each contrast's own
  sheet, so A1 and H1 are the identical fit on the identical raw counts (max per-gene
  |Δlog2FC| 2e-4). T11's "replication" of H1 was arithmetic identity and is now labelled as a
  determinism check. **H1 has still never been independently re-measured.**
- **At the real unit of replication it holds.** Unit B summed into one feature and tested
  across the 2 vs 2 cultures gives **+0.857, 95 % CI [+0.37, +1.34], p = 0.017**
  (`results/plasmid_nap/design_level.tsv`) — the strongest of the five contrasts tested that
  way apart from L1s, and the only mutant contrast that clears it.
- **Against a correlation-respecting null it sits exactly on the line.** Sliding a 15-gene
  window along the genome and keeping those whose expression matches unit B's,
  **5.0 %** of ordinary loci move as far as unit B does in A1
  (`results/plasmid_nap/competitive_null.tsv`). The per-gene "9 of 15 significant against a
  23 % background" above is not wrong, but it is not 15 independent observations either.
- **The sign inverts in stationary phase.** A1s gives unit B **−0.073** against A1's +0.786
  (`results/plasmid_nap/per_contrast.tsv`). T11's pre-registration had assigned the stationary
  runs to replication rather than discovery, so this does not overturn H1 — but it means the
  turA effect on K3 is not a property of the cell, only of the cell in log phase.

Nothing here withdraws the mvaT lead. It narrows what the knockout arm is worth: one contrast,
in one growth phase, never independently re-measured, significant at the design level and
borderline against a null that respects the operon. The two limits already stated above — five
silencers in this family, and plasmid-dependence neither shown nor excluded — are unchanged.
T11 adds a third: **whatever pCAR1 does to K3, it is not done through Pmr** (verdict M2), so
the plasmid's own large effect in this matrix still has no mechanism.

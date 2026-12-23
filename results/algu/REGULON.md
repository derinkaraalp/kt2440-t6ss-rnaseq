# T12 - why does the A6 lineage switch K2 and K3 on?

**A6 has an activated AlgU, the sigma-22 / RpoE-family envelope stress sigma factor, and its alginate regulon is on with it.** The same state turns up, in a different experiment and a different lab, after 60 minutes of salt - where K2 and K3 are also on. But a 7-minute salt shock fires K3 with no AlgU response at all, so AlgU is sufficient for this state and not necessary for the early one.

**This was not pre-registered.** The hypothesis was read off the discovery data below. Discovery and test are separated as far as the data allow, but nothing here has the standing of T13's or T14's pre-registered rules.

## Discovery: the seven ALE lineages

| set                        |   galETKM_A5 |   galETKM_A6 |   galETKM_A8 |   xylD_A1 |   xylD_A2 |   xylD_A3 |   xylD_A4 |   A6 / median(others) |
|:---------------------------|-------------:|-------------:|-------------:|----------:|----------:|----------:|----------:|----------------------:|
| algU operon (PP_1427-1430) |        5.288 |       19.113 |        6.254 |     4.714 |     4.542 |     5.268 |     5.484 |                   3.6 |
| alginate (PP_1280-1288)    |        0.032 |        1.039 |        0.038 |     0.032 |     0.03  |     0.033 |     0.031 |                  32.5 |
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

Besides the T6SS genes themselves, the list is one coherent block: PP_1284-PP_1288, part of the alginate biosynthesis operon. Widening to the whole operon shows all nine genes up together, 7.6x to 179x. The gene above them, PP_1289, does not move.

### No gene was lost

A deleted or disrupted repressor would read as expression present in all six other lineages and absent in A6. There are **0** such genes. Whatever A6 carries, it does not abolish a transcript.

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

| set                      | target   |   n_libraries |   reporter_n |    rho |   null_p95 |   null_n |   band_n |   percentile | above_null_p95   | design                        |   n_contrasts |
|:-------------------------|:---------|--------------:|-------------:|-------:|-----------:|---------:|---------:|-------------:|:-----------------|:------------------------------|--------------:|
| tssB3 vs algU operon     | PP_2624  |            81 |            4 |  0.18  |      0.328 |     2000 |      373 |         81.2 | False            | levels across libraries       |           nan |
| tssB2 vs algU operon     | PP_4074  |            81 |            4 |  0.029 |      0.44  |     2000 |      373 |         35.5 | False            | levels across libraries       |           nan |
| tssB3 vs alginate operon | PP_2624  |            81 |            9 |  0.095 |      0.265 |     2000 |      635 |         67.4 | False            | levels across libraries       |           nan |
| tssB2 vs alginate operon | PP_4074  |            81 |            9 | -0.022 |      0.345 |     2000 |      635 |         38.6 | False            | levels across libraries       |           nan |
| tssB3 vs algU operon     | nan      |           nan |          nan |  0.192 |      0.293 |     2000 |      574 |         85.8 | False            | fold changes across contrasts |            20 |
| tssB2 vs algU operon     | nan      |           nan |          nan |  0.277 |      0.357 |     2000 |      574 |         90.8 | False            | fold changes across contrasts |            24 |
| tssB3 vs alginate operon | nan      |           nan |          nan |  0.232 |      0.438 |     2000 |      932 |         68.7 | False            | fold changes across contrasts |            20 |
| tssB2 vs alginate operon | nan      |           nan |          nan |  0.134 |      0.5   |     2000 |      932 |         29.9 | False            | fold changes across contrasts |            24 |

**Every one of the eight tests fails.** The reporter sets do not track K2 or K3 better than level-matched random sets of the same size. So K2/K3 are not generally coupled to AlgU activity: what A6 and the 60-minute salt arm share is a state, not a regulon relationship these data can demonstrate.

One number here is a correction rather than a result. Globbing every DESeq2 table instead of naming one per contrast counts the same experiment up to five times (`P011_sense`, `P011_senseQ10`, `P011_noBad_sense`, `P011_noBad_senseQ10` and the panel's own `S02` are all the 60-minute salt arm). Done that way the contrast-space correlation reads rho 0.388 at p 0.023, which looks like support. Deduplicated it is 0.192, below its null. The inflated version was computed and discarded in this session; it is recorded here because it is the kind of number that survives into a result if nobody writes down that it was wrong.

## What actually tracks K3 unit B, genome-wide

docs/TASKS.md asked for operons whose expression tracks K2/K3, as the route to a candidate regulator that needs no new data. Ranking all 5,483 genes by how their fold change follows tssB3 across the 20 held-out contrasts gives an answer, though not the kind the task expected. After the K3 cluster itself, the best-correlated neighbourhood in the genome is **PP_2225-PP_2230, a complete Mrp-type monovalent cation/H+ antiporter** (subunits G, F, E, D, C, A). It is one operon: six genes on the minus strand, consecutive stop/start codons overlapping by 3 bp.

Every subunit correlates on its own (rho 0.52 to 0.79) and the operon median is +0.789. Two nulls, and it clears both: no draw of 1,500 expression-matched 6-gene sets reaches it, and of 5,555 six-gene windows of genomic neighbours only 1 beats it - the window containing tssB3 itself.

|   rho | from    | to      | from_product                                   | to_product                                     |
|------:|:--------|:--------|:-----------------------------------------------|:-----------------------------------------------|
| 0.809 | PP_2624 | PP_2629 | type VI secretion system contractile sheath sm | BcsE family c-di-GMP-binding protein           |
| 0.789 | PP_2225 | PP_2230 | Na+/H+ antiporter subunit G                    | monovalent cation/H+ antiporter subunit A      |
| 0.777 | PP_2226 | PP_2231 | K+/H+ antiporter subunit F                     | DMT family transporter                         |
| 0.732 | PP_2228 | PP_2233 | monovalent cation/H+ antiporter subunit D      | cysteine hydrolase family protein              |
| 0.732 | PP_2224 | PP_2229 | hypothetical protein                           | Na+/H+ antiporter subunit C                    |
| 0.714 | PP_2622 | PP_2627 | type VI secretion system baseplate subunit Tss | type VI secretion system membrane subunit TssM |
| 0.713 | PP_4072 | PP_4077 | type VI secretion system protein TssA          | type VI secretion system baseplate subunit Tss |
| 0.71  | PP_2620 | PP_2625 | type VI secretion system baseplate subunit Tss | type VI secretion system-associated protein Va |

It is not an artefact of the salt arms that T13 was about:

| contrasts                  |   n |   rho |   null_p95 |   null_p99 |   percentile | above_null_p99   |
|:---------------------------|----:|------:|-----------:|-----------:|-------------:|:-----------------|
| all held-out contrasts     |  20 | 0.789 |      0.332 |      0.453 |        100   | True             |
| salt contrasts dropped     |  17 | 0.797 |      0.375 |      0.561 |        100   | True             |
| stress panel only, no salt |   8 | 0.833 |      0.571 |      0.715 |         99.8 | True             |
| no stress panel at all     |   9 | 0.867 |      0.733 |      0.833 |         99.8 | True             |

Dropping every salt contrast leaves it at +0.797, and the nine contrasts from outside the stress panel give +0.867 on their own. So this is not T13 restated.

What it does and does not say: the antiporter is an effector of cation and pH homeostasis, not a regulator, so this names no transcription factor and shows no causation. It says K3 unit B's promoter rises and falls with the cell's monovalent cation/proton homeostasis response specifically, across six studies and conditions that include no salt at all - which is a sharper statement of what the promoter responds to than 'osmotic' was, and a testable one.

A caution on the ranking as a whole: 5,483 genes were scored, so roughly 55 will sit above any 99th percentile by chance. A single high gene there means little. The operon survives because its six members agree and because the positional null - which keeps the co-regulation of neighbours - is the one it has to beat.

### A6 does not use that route

If the antiporter marks the path from a cation/proton signal to this promoter, the lineage with the promoter fully on should be on that path. It is not.

| old_locus_tag   |    A6 |   median_others |   reads_A6 |   ratio | product                                 |
|:----------------|------:|----------------:|-----------:|--------:|:----------------------------------------|
| PP_2225         | 0.818 |           0.936 |        286 |    0.87 | Na+/H+ antiporter subunit G             |
| PP_2226         | 0.143 |           0.148 |         38 |    0.97 | K+/H+ antiporter subunit F              |
| PP_2227         | 0.232 |           0.255 |        108 |    0.91 | Na+/H+ antiporter subunit E             |
| PP_2228         | 0.443 |           0.44  |        710 |    1.01 | monovalent cation/H+ antiporter subunit |
| PP_2229         | 0.271 |           0.335 |         89 |    0.81 | Na+/H+ antiporter subunit C             |
| PP_2230         | 0.828 |           0.982 |       2300 |    0.84 | monovalent cation/H+ antiporter subunit |

All six subunits sit between 0.8 and 1.0 times the other lineages while tssB3 is 113 times up. A6 does have NAGGN up - the osmoprotectant peptidase PP_1748 at 0.329 against 0.083, PP_1750 at 0.652 against 0.064 - so parts of an osmotic-flavoured programme are running, but the antiporter that tracks the promoter everywhere else is not among them.

So there are at least two routes to the same promoter output: the one visible across stress conditions, which engages cation/proton homeostasis, and whatever A6 did, which engages AlgU and alginate instead and leaves the antiporter alone. That is the sharpest answer this task's question has: **A6 does not switch K2/K3 on by the route everything else uses.**

## The double dissociation

This is what settles it, and neither half comes from the discovery data.

| experiment                                |   rpoE log2FC |   rpoE padj |   algD log2FC |   algD padj |   tssB3 log2FC |   tssB3 padj |   tssB2 log2FC | reading                                                 |
|:------------------------------------------|--------------:|------------:|--------------:|------------:|---------------:|-------------:|---------------:|:--------------------------------------------------------|
| 7 min salt (GSE85475)                     |         -0.27 |      0.2    |          0.11 |       0.9   |           4.86 |        6e-16 |           4.1  | T6SS on, AlgU flat -> AlgU is NOT NECESSARY             |
| 60 min salt (GSE85475)                    |          3.95 |      1e-124 |          5.91 |       3e-80 |           5.99 |        7e-26 |           4.45 | both on - the state A6 is in                            |
| independently evolved lineage (GSE149827) |          2.96 |      8e-63  |          6.29 |       5e-77 |           0.24 |        0.8   |           1.51 | AlgU and alginate on, K3 flat -> AlgU is NOT SUFFICIENT |

A 7-minute salt shock drives tssB3 +4.86 (padj 6e-16) with the algU operon at -0.06 and algD at +0.11: **AlgU is not necessary.** An independently evolved KT2440 lineage from another laboratory reaches the same mucoid-like state - rpoE +2.96 (padj 8e-63), algD +6.29 (padj 5e-77) - with tssB3 at +0.24 and padj 0.81: **AlgU is not sufficient.** (tssB2 does rise there, +1.51 at padj 9e-4, so K2 is not quite as clean a negative as K3.)

So the AlgU finding describes the state A6 is in. It does not explain the switch.

## The stress panel

| arm   | condition              |   algU operon |   rpoE PP_1427 |   mucD PP_1430 |   alginate |   tssB3 |   tssB2 |   K1 median |
|:------|:-----------------------|--------------:|---------------:|---------------:|-----------:|--------:|--------:|------------:|
| S01   | NaCl 7 min             |         -0.06 |          -0.27 |           0.16 |       0.14 |    4.86 |    4.1  |       -0.19 |
| S02   | NaCl 60 min            |          4.13 |           3.95 |           2.67 |       5.19 |    5.99 |    4.45 |        3.05 |
| S11   | 0.35 M NaCl 30 min     |          0.96 |           1.45 |           0    |      -1.16 |    4.49 |    2.25 |        0.49 |
| S18   | toluene / mixed carbon |         -0.15 |          -0.16 |          -0.17 |       0.21 |    4.44 |    1.03 |        0.74 |
| S03   | imipenem 7 min         |          0.31 |           0.58 |          -0.13 |      -0.21 |   -1.83 |  nan    |       -0.06 |
| S04   | imipenem 60 min        |          0.14 |           0.48 |          -0.22 |       0.04 |   -1.07 |  nan    |       -0.03 |
| S05   | H2O2 7 min             |          0.61 |           1.33 |          -0.57 |      -0.13 |    0.14 |    1.89 |       -0.54 |
| S06   | H2O2 60 min            |         -0.02 |          -0.03 |          -0.05 |       0.05 |   -1.16 |  nan    |       -1.22 |
| S12   | H2O2 5 mM              |          0.76 |           0.79 |           0.43 |      -0.96 |    1.71 |   -2.07 |       -0.93 |
| S13   | Cu                     |         -0.67 |          -0.5  |          -1.6  |       0.27 |  nan    |   -1.13 |        0.12 |
| S14   | Zn                     |          0.29 |           0.38 |           0.2  |       0.6  |  nan    |    0.4  |        0.67 |
| S15   | iron starvation        |         -0.1  |          -0.1  |          -0.46 |       1.32 |  nan    |   -0.45 |        0.68 |
| S16   | N-source shift         |         -0.17 |           0.07 |           0.68 |      -1.16 |    2.21 |    1.06 |       -0.92 |
| S17   | no trace elements      |         -0.03 |          -0.15 |          -0.75 |       1.53 |  nan    |    0.11 |        0.88 |
| S19   | CAMHB                  |          0.63 |           0.75 |           0.14 |       0.5  |  nan    |    0.01 |        0.83 |
| S20   | ceftazidime            |          0.31 |           0.34 |           0.21 |       0.1  |   -1.71 |   -0.46 |       -0.2  |

## What this does not show

- **The mutation is not named and cannot be.** The ALE BAMs are no longer on disk and the ENA sweep of 2026-12-21 found no DNA-seq for these isolates: PRJNA655507 holds 14 runs, all RNA-Seq, and its BioSamples carry no runs elsewhere. In *Pseudomonas* this state is usually a *mucA* lesion, but that is a guess from the phenotype, not a result. Re-aligning the 14 ALE libraries would allow variant calling over expressed genes and could test it.
- **A6's two libraries are two sequencing runs of one isolate**, so nothing here carries lineage-level biological replication on the A6 side.
- **Correlation across libraries is not a regulon.** Nothing here shows AlgU binds these promoters, or acts directly rather than through something it controls.
- **The 7-minute dissociation is one arm of one study.** It says AlgU is not needed for the early response; it does not say what is.

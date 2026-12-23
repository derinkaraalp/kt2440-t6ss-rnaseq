# T14 — is the toluene induction of K3 unit B a solvent response?

Short answer: **no, and the reason is cleaner than expected.** The arm mounted no solvent
response at all, and neither did the salt arms, so unit B is not sitting downstream of a
membrane-stress signal shared between them. T13's osmotic-specific verdict is not threatened by
this arm. What the arm *is* appears to be a carbon-source shift.

Rules, thresholds and the verdict table were fixed in `docs/T14_prereg.md` before any efflux,
solvent or membrane number was read. Scored by `pipeline/solvent_panel.py`; outputs in this
directory.

## Where this came from

T13 scored sixteen stress arms and found the K3 unit B promoter firing under osmotic stress and
under none of eleven other stresses. One arm did not fit. GSE322955's "mixed carbon" arm (S18)
reached level 0.1522 — half the 0.30 induction cut, so scored *not induced* — but it had the
largest fold-change margin in the whole panel (tssB3 ranked 2nd of 5,605 genes) and it fired the
same gap promoter at the same base, 3,001,084.

The condition turned out to be succinate + fructose + **toluene**, 2 g/L each. Since
*P. putida*'s solvent response is well characterised, the question was cheap to ask: does that
arm look like a solvent response, and does unit B track the efflux regulon?

## The rules, and what they returned

| rule | what it asks | result |
|---|---|---|
| A | does the toluene arm mount a solvent efflux response? | **does not fire** — ttgABC mean log2FC +0.183 |
| B | do the salt arms mount the same response? | **fires in 0 of 3** |
| C | does unit B track the efflux regulon across libraries? | **borderline, does not fire** |
| D | is a carbon shift alone enough to induce unit B? | **does not fire** |

Verdict assigned in code: *not a solvent response — the toluene arm is something else again.*

### Rule A — the toluene arm mounted no solvent response

ttgABC is the operon whose annotated product names this pump the toluene efflux pump:
PP_1386 (ttgA, "toluene efflux RND transporter periplasmic adaptor subunit TtgA"), PP_1385
(ttgB) and PP_1384 (the OprM-family outer membrane subunit). In the toluene arm the three move
+0.100, +0.170 and +0.280, every lower 95 % bound below zero. The wider set of 34 chromosomal
RND efflux genes, enumerated from the GFF at run time, has a mean of −0.110 with no member over
the cut.

This is not a failure to detect. ttgABC sits at level 2.1–5.4 in every M9 and CAMHB group on
disk and 9.24 under selenite (`condition_gradient.tsv`), so the operon is constitutively
expressed and the assay sees it perfectly well. It simply did not move.

### Rule B — and neither did the salt arms

This is the rule that settles T13's question. If unit B sat downstream of a membrane-stress
signal of which salt and solvent were both instances, the salt arms would have to mount the
response the toluene arm mounts.

| arm | ttgABC mean log2FC | per subunit |
|---|---|---|
| S01 NaCl 7 min | **−0.680** | −0.791, −0.701, −0.548 |
| S02 NaCl 60 min | **−0.870** | −0.974, −0.704, −0.932 |
| S11 0.35 M NaCl | +0.800 | +0.711, +0.994, +0.694 |

In GSE85475 the pump goes *down* under salt, significantly so. In GSE322955 it rises modestly
and no subunit clears the cut. Whatever switches unit B on, it is not the solvent efflux
pathway.

The salt arms do mount a membrane response, just a different one: **clsB** (PP_3264, cardiolipin
synthase) is **+7.155** at 60 min salt and +2.714 in the GSE322955 salt arm, against −0.076 in
the toluene arm. Cardiolipin accumulation is a known osmotic membrane adaptation. So the two
conditions do not share a membrane signature; they have different ones.

### Rule C — borderline, and reported as borderline

Spearman rho between tssB3's level and ttgABC's level across 95 stranded libraries is **0.384**.
That is the 99.25th percentile of a null of 400 genes level-matched to ttgABC within a factor of
two (seed 2026), whose own 95th percentile is 0.272. So the association is clearly above chance
and below the pre-registered absolute cut of 0.4. The rule required both, so it does not fire.
Rounding it either way would be a choice the pre-registration did not license.

### Rule D — a carbon shift moves unit B but does not induce it

GSE118554's citrate-against-glucose contrast carries no solvent. tssB3's level in citrate is
**0.076** against the 0.30 cut, on 16 sense reads — exactly T13's floor — so the rule does not
fire. But its log2FC is **+2.552**, so a carbon-source change does move the gene substantially;
it just does not reach induction.

## What the toluene arm actually is

A negative rule deserves to be read for what it is, so the arm was characterised rather than
only scored (`arm_character.tsv`).

| arm | genes tested | padj<0.05 | \|log2FC\|>1 | ribosomal median |
|---|---|---|---|---|
| S18 toluene | 4,627 | **3.2 %** | 289 | +0.159 |
| S01 NaCl 7 min | 5,165 | 18.7 % | 486 | −0.178 |
| S02 NaCl 60 min | 5,659 | 62.8 % | 2,747 | +0.454 |
| S11 0.35 M NaCl | 5,388 | 36.9 % | 1,788 | +0.700 |

The toluene arm is the quietest of the four by a wide margin, and its ribosomal proteins are
flat, so growth rate did not change much either. Its largest movers are not stress genes:

- **PP_0793 ptsP** (+3.31), **PP_0794 pfkB** 1-phosphofructokinase (+3.25), **PP_0795** PTS
  fructose-like transporter subunit IIB (+3.22) — the fructose PTS genes.
- **PP_1188** (+2.65), a dicarboxylate/amino acid:cation symporter — succinate is a
  dicarboxylate.

That is the transcriptome of a culture eating the fructose and succinate it was given, not one
fighting a solvent.

Two annotation facts support reading the arm that way. The KT2440 chromosome carries **no
toluene catabolic route** — no *tod*, *tmo* or *xyl* gene, no toluene mono- or dioxygenase — and
the only product naming toluene is the efflux pump itself; KT2440 is the pWW0-cured derivative
of mt-2. And the submitters' own record calls the arm *"mixed carbon source (succinate,
fructose, and toluene treatment)"*, with `treatment: succinate (2g/L), fructose(2g/L), toluene
(2g/L), and trace element solution` — so they, too, counted toluene as a carbon source, which
for this strain it cannot be. At 2 g/L it is roughly four times toluene's aqueous solubility,
and it is volatile, so how much the cells actually met is not recoverable from these files.

## A membrane-stress arm was in the panel all along

Independent of ttgABC: GSE85475's series record describes its three conditions as *"Osmotic
stress (NaCl), oxidative stress (H2O2) and membrane (IP-imipenem) stress"*. The submitters
themselves classed imipenem as a membrane stress — and the imipenem arms are among T13's
cleanest negatives, level 0.0101 and 0.0100 with exact Poisson 95 % upper bounds of 0.0365 and
0.0557 against the 0.30 cut.

So an envelope-targeting antibiotic, applied in the same study, the same medium and at the same
two time points as the salt that induces unit B 28–52×, leaves it flat. That weakens the
membrane-stress reading without relying on the efflux readout at all. (Imipenem is a β-lactam
acting on penicillin-binding proteins and cell-wall synthesis; "membrane" is the submitters'
word, not a claim about its mechanism.)

## The signal is the promoter-proximal end, not the whole operon

Computed from `results/stress_panel/de/de_S18.tsv` and its siblings:

| arm | K3 unit B median | K3 unit A | K2 unit B | K1 |
|---|---|---|---|---|
| S18 toluene | **+0.13** (range −0.25 … +4.44) | −0.28 | +0.41 | +0.74 |
| S01 NaCl 7 min | +0.38 (−3.64 … +4.86) | +0.06 | +0.77 | −0.19 |
| S11 0.35 M NaCl | +0.69 | +1.34 | −0.01 | +0.49 |

In every arm tssB3 is an outlier within its own operon, which is what T13's polarity index
already said: the promoter fires and transcription is strongly polar. Worth noting that in the
toluene arm K1's median (+0.74) is higher than K3 unit B's, so that arm nudges the functional
cluster more than the silent one.

## Checks that held

- **T13's trace-element matching is correct.** Every GSE322955 arm was scored against a control
  of the same trace-element status: the salt and H2O2 arms carry no trace elements and were
  matched to the trace-element-free glucose control, the copper, zinc and mixed-carbon arms
  carry them and were matched to the full control. The three unmatched pairs — iron starvation,
  the trace-element arm itself, and CAMHB — are unmatched because the difference *is* the
  condition, or because no matched control exists for a different medium.

## What this does not show, and what is unresolved

- **"Not a solvent response" is a statement about the transcriptome, not about toluene.** The
  cells may have met little toluene, or met it and not answered. These files cannot separate
  those.
- **The pre-registration has a hole.** Its verdict table distinguished H_membrane from
  H_two_inputs only if rule A fired. Rule A did not, so the table returns "not a solvent
  response" and does not formally choose between them. Rule B's result is what carries the
  weight here, and it points away from a shared membrane signal — but that reading is an
  argument from the evidence, not something the pre-registered table licenses.
- **Unit B is not flat outside osmotic stress.** Several conditions raise it several-fold over
  M9 glucose without reaching the cut: citrate 0.076 (log2FC +2.552), the amino-acid-fed
  nitrogen-source shift 0.1246, the mixed-carbon arm 0.1522. "Osmotic-specific" describes which
  conditions cross the induction cut, not a gene that is silent everywhere else.
- **"Nitrogen-free M9" is not nitrogen starvation.** Its record is `medium: M9 media without
  NH4Cl` plus `amino acids (0.05 g/L) (all except methionine and cysteine)` — a nitrogen-*source*
  shift, and another change of nutrient composition.
- **The two salt studies cannot be placed on a dose axis.** GSE322955 states 0.35 M; GSE85475
  records no concentration at all, only "NaCl after 7/60 min of the addition". The difference
  between their levels is therefore not readable as dose response.
- GSE322955 has n = 2 per group.
- None of this says the protein is made or the system functions. It is transcription of one
  operon.

## Files

- `PANEL.md` — the scored rules, the per-subunit detail, and every condition on disk.
- `per_arm.tsv` — rules A and B, per arm and per subunit, with lower 95 % bounds.
- `per_library.tsv` — tssB3, ttgABC, ttgR and the membrane genes in all 95 stranded libraries.
- `condition_gradient.tsv` — every group of every stranded study on one scale.
- `arm_character.tsv` — how much of each arm's transcriptome moved, and its largest movers.
- `efflux.png` — ttgABC against tssB3 per library, and the four arms side by side.
- `docs/T14_prereg.md` — the rules, fixed before the numbers were read.

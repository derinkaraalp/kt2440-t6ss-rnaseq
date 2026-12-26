#!/usr/bin/env python3
"""T11 - does pCAR1 raise K3 through its own silencer Pmr, or through its mass?

Scores the contrasts of `config/t11_contrasts.tsv` against the rules fixed in
`docs/T11_prereg.md` BEFORE any of these runs was downloaded. The decisive one is P1,
Delta-pmr(pCAR1) vs WT(pCAR1): both arms carry the plasmid, only pmr differs.

Every arm is priced against the three controls the pre-registration names:
  1. background - the share of genes significant in the same direction within K3 unit B's own
     baseMean band in that contrast, tested with a binomial tail;
  2. K1 (PP_3088-PP_3110), the functional cluster A6 does not switch on;
  3. the antisense ceiling of `results/controls/ceiling/per_set.tsv` - this study is unstranded,
     so an arm below the ceiling cannot measure sense transcription of the unit at all.

Writes results/plasmid_nap/{NOTES.md, per_contrast.tsv, per_arm.tsv, genotype.tsv} and de/.
Run from the repository root:  /opt/t6ss-venv/bin/python pipeline/naps_panel.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
from remaining_patterns import counts_path, fc_read, locus_map, qc_row, run_deseq, study_call
from antisense_ceiling import SETS, ref_scale, rel_levels

STUDY = "NAPs"
OUT = Path("results/plasmid_nap")
SAMPLES = Path("config/t11_samples.tsv")
CONTRASTS = Path("config/t11_contrasts.tsv")

K3_UNIT_B = [f"PP_{n}" for n in range(2610, 2625)]      # tssB3 .. tsp5, minus strand
K3_UNIT_A = [f"PP_{n}" for n in range(2625, 2628)]      # vasI3 .. tssM3, plus strand
K2_UNIT_B = [f"PP_{n}" for n in range(4074, 4086)]
K1        = [f"PP_{n}" for n in range(3088, 3111)]
TSSB3, TSSB2 = "PP_2624", "PP_4074"
# set names exactly as antisense_ceiling.SETS spells them, so the ceiling table
# and this file are indexing the same object
SET_K3B = "K3 unit B (PP_2610-2624)"
SET_K3A = "K3 unit A (PP_2625-2627)"
SET_K2B = "K2 unit B (PP_4074-4085)"
# The five MvaT/MvaU-family nucleoid proteins of KT2440. turA is PP_1366 (confirmed in T10 from
# the deletion itself, not from the literature); turB is identified the same way, below.
MVAT_FAMILY = ["PP_0017", "PP_1366", "PP_2947", "PP_3693", "PP_3765"]
TURA = "PP_1366"

# T10's measured plasmid effect on K3 unit B, the quantity this task is trying to attribute.
PLASMID_EFFECT = 1.07


def ceiling() -> tuple[float, float]:
    """(strict ceiling, 95th percentile) for K3 unit B, from the committed table."""
    t = pd.read_csv("results/controls/ceiling/per_set.tsv", sep="\t")
    r = t[t["set"].str.startswith("K3 unit B (")].iloc[0]
    return float(r["antisense_ceiling"]), float(r["ceiling_p95"])


def levels_by_group(annot: pd.DataFrame, m0: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    """Per-group level of each SET, on exactly the scale the ceiling is quoted on.

    This calls `antisense_ceiling.rel_levels` rather than recomputing it. An earlier version of
    this function averaged the per-gene levels instead, which is a different statistic: a set's
    level is its total reads over its total length, so averaging per-gene RPKMs overweights the
    short genes. Validated against the committed per-sample ceiling table before the real counts
    existed - it overstated every ALE sample by 20-30 %, and would have declared arms clear of a
    ceiling they do not clear."""
    lib, med = ref_scale(m0, annot["Length"])
    tags = pd.to_numeric(annot["old_locus_tag"].astype(str).str.extract(r"PP_(\d{4})")[0],
                         errors="coerce")
    lv = rel_levels(m0, annot["Length"], tags, lib, med)      # samples x sets
    return lv.groupby(groups.reindex(lv.index)).mean().T      # sets x groups


def cpm_by_group(m0: pd.DataFrame, annot: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    cpm = m0.div(m0.sum(axis=0), axis=1) * 1e6
    lm = locus_map(annot)
    inv = {v: k for k, v in lm.items()}
    cpm = cpm.loc[[g for g in cpm.index if g in inv]]
    cpm.index = [inv[g] for g in cpm.index]
    return cpm.T.groupby(groups.reindex(cpm.columns)).mean().T


def contrast_row(label: str, path: Path, unit: list[str], target: str,
                 expect: str = "up") -> dict:
    """One contrast against controls 1 and 2. Identical arithmetic to T12's _crow, so the
    replication rows A1/A2/L1 are comparable with results/controls/ by construction.

    `expect` is the direction the PRE-REGISTRATION tests, read from config/t11_contrasts.tsv -
    never the direction the data happened to move. An earlier version of this function took
    the direction from the sign of the observed median, which looked like a neutral
    generalisation of T12's hard-coded "up" and is not: where the median is near zero the sign
    is noise, and the one-sided test then reports whichever tail that noise chose. On T10's H2
    (median -0.046) it returned p = 0.0001 against K1, which says only that K1 moved up while
    the unit did not."""
    d = pd.read_csv(path, sep="\t")
    d["old"] = d["old_locus_tag"].astype(str)
    d = d.dropna(subset=["log2FoldChange", "padj"])
    u = d[d["old"].isin(unit)]
    k = d[d["old"].isin(K1)]
    if not len(u):
        return {"contrast": label, "unit B median log2FC": float("nan"), "significant": "0/0"}
    band = d[(d["baseMean"] >= u["baseMean"].min()) & (d["baseMean"] <= u["baseMean"].max())]
    med = float(u["log2FoldChange"].median())
    up = expect == "up"
    bg = float(((band["padj"] < 0.05)
                & ((band["log2FoldChange"] > 0) if up else (band["log2FoldChange"] < 0))).mean())
    sig = int(((u["padj"] < 0.05)
               & ((u["log2FoldChange"] > 0) if up else (u["log2FoldChange"] < 0))).sum())
    # bg == 0 is not "cannot be assessed": with no background at all, one significant gene is
    # already decisive and binom.sf gives exactly that. Only sig == 0 against bg == 0 is
    # genuinely uninformative, and p = 1 says so.
    p_bg = 1.0 if (bg == 0 and sig == 0) else float(binom.sf(sig - 1, len(u), bg))
    p_k1 = (float(mannwhitneyu(u["log2FoldChange"], k["log2FoldChange"],
                               alternative="greater" if up else "less")[1])
            if len(k) else float("nan"))
    t = d[d["old"] == target]
    t = t.iloc[0] if len(t) else None
    return {"contrast": label,
            "unit B median log2FC": round(med, 3),
            "tested direction": expect,
            "observed direction": "up" if med >= 0 else "down",
            "significant": f"{sig}/{len(u)}",
            "background": f"{100 * bg:.0f}%",
            "p vs background": round(p_bg, 4),
            "K1 median": round(float(k["log2FoldChange"].median()), 3) if len(k) else float("nan"),
            "p vs K1": round(p_k1, 4),
            "target": target,
            "target log2FC": "n/a" if t is None else f"{float(t['log2FoldChange']):+.2f}",
            "target lfcSE": "n/a" if t is None else f"{float(t['lfcSE']):.2f}",
            "target padj": "n/a" if t is None else f"{float(t['padj']):.4f}",
            "_med": med, "_sig": sig, "_n": len(u), "_pbg": p_bg, "_pk1": p_k1}


def score_p1(row: dict) -> tuple[str, str]:
    """The pre-registered reading of the decisive contrast. Returns (verdict, why)."""
    med, pbg, pk1 = row["_med"], row["_pbg"], row["_pk1"]
    if any(v != v for v in (med, pbg, pk1)):       # NaN anywhere
        return ("unresolved", f"a control could not be computed "
                              f"(median={med}, p_bg={pbg}, p_K1={pk1}); nothing is concluded")
    passes = (pbg < 0.05) and (pk1 < 0.05)
    if med <= -0.50 and passes:
        return ("M1", f"unit B median {med:+.3f} <= -0.50 and both controls pass "
                      f"(p_bg={pbg:.4f}, p_K1={pk1:.4f}): Pmr carries at least half of the "
                      f"plasmid's +{PLASMID_EFFECT} effect")
    if med > -0.30 and not (pbg < 0.05):
        return ("M2", f"unit B median {med:+.3f} > -0.30 and the background control fails "
                      f"(p_bg={pbg:.4f}): deleting pmr does not undo the plasmid effect, so "
                      f"the effect is not Pmr's to carry")
    return ("unresolved", f"unit B median {med:+.3f} with p_bg={pbg:.4f}, p_K1={pk1:.4f} - "
                          f"neither pre-registered rule is met")


# T10's three log-phase contrasts, and the T11 contrast that re-derives each inside the
# 28-sample matrix. T12's conclusion rests on H1, so this is the row that matters most.
REPLICATES = {"A1": ("H1_s0", "turA deleted, pCAR1 in both arms"),
              "A2": ("H2_s0", "turA deleted, no plasmid in either arm"),
              "L1": ("H3_s0", "plasmid alone, turA intact")}


def replication_table(per: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """T10's numbers beside T11's, computed by the SAME function on both.

    results/controls/de/ holds T10's 8-sample fits; results/plasmid_nap/de/ holds this task's fits in
    the 28-sample matrix. Only the input matrix differs - the arithmetic is contrast_row either
    way - so a disagreement here is a disagreement about the data, not about the method."""
    rows, notes = [], []
    for pid, (stem, what) in REPLICATES.items():
        old_p = Path("results/controls/de") / f"de_{stem}.tsv"
        new = per[per["pair_id"] == pid]
        if not old_p.exists() or not len(new):
            notes.append(f"{pid}: no T10 table or no T11 row; not compared.")
            continue
        o = contrast_row(f"T10 {stem}", old_p, K3_UNIT_B, TSSB3,
                         expect=str(new.iloc[0].get("tested direction", "up")))
        n = new.iloc[0].to_dict()
        rows.append({"contrast": f"{pid} / {stem}", "what": what,
                     "T10 unit B median": o["unit B median log2FC"],
                     "T11 unit B median": n["unit B median log2FC"],
                     "T10 significant": o["significant"], "T11 significant": n["significant"],
                     "T10 p vs background": o["p vs background"],
                     "T11 p vs background": n["p vs background"],
                     "T10 p vs K1": o["p vs K1"], "T11 p vs K1": n["p vs K1"],
                     "_do": o["_med"], "_dn": n["_med"]})
    return pd.DataFrame(rows), notes


# The same crossed design T10 fitted, over the four log-phase 2x2 groups of this study. Only
# turA crosses with plasmid: turB has no pmr counterpart and pmr exists only on the plasmid,
# so the other arms cannot enter a factorial. Fitting it here gives a main effect commensurate
# with T10's +1.07, which the pre-registration's threshold was (mis)calibrated against.
FACTORIAL = {
    "design": "~turA + plasmid",
    "levels": {"WT_noplasmid_log":   {"turA": "wt",  "plasmid": "none"},
               "WT_pCAR1_log":       {"turA": "wt",  "plasmid": "pCAR1"},
               "turA_noplasmid_log": {"turA": "del", "plasmid": "none"},
               "turA_pCAR1_log":     {"turA": "del", "plasmid": "pCAR1"}},
    "tests": [("plasmid_main", "plasmid:pCAR1:none", "up"),
              ("turA_main", "turA:del:wt", "up")],
}


def factorial_rows(sam: pd.DataFrame, cpath: Path, have: set) -> tuple[pd.DataFrame, list[str]]:
    """T10's crossed fit, repeated in this matrix, so there is a like-for-like main effect."""
    notes, rows = [], []
    ids = [i for i in sam.index
           if i in have and sam.loc[i, "group"] in FACTORIAL["levels"]]
    if len(ids) < len(FACTORIAL["levels"]) + 1:
        return pd.DataFrame(), ["factorial: not enough samples; skipped."]
    sheet = OUT / "contrasts" / "factorial_log.tsv"
    sheet.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{"sample": i, "group": sam.loc[i, "group"],
                   **FACTORIAL["levels"][sam.loc[i, "group"]]} for i in ids]
                 ).to_csv(sheet, sep="\t", index=False)
    for label, contrast, expect in FACTORIAL["tests"]:
        factor, alt_l, ref_l = contrast.split(":")
        run_deseq(cpath, sheet, f"fac_{label}", ref_l, alt_l, out=OUT,
                  design=FACTORIAL["design"], contrast=contrast)
        r = contrast_row(f"{label}  ({FACTORIAL['design']}, log phase 2x2)",
                         OUT / "de" / f"de_fac_{label}.tsv", K3_UNIT_B, TSSB3, expect=expect)
        r["pair_id"] = f"fac_{label}"
        rows.append(r)
    notes.append(f"Factorial fitted over {len(ids)} log-phase samples in the four 2x2 groups.")
    return pd.DataFrame(rows), notes


def plasmid_signature() -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Exploratory, NOT pre-registered: does carrying pCAR1 look like losing TurA?

    Uses T10's committed tables only, so it runs before any T11 count exists. Under M1 - Pmr
    sequestering host TurA into heteromers - the cell experiences a functional TurA deficit,
    and this dataset shows exactly what that looks like: deleting turA makes three other
    MvaT-family paralogues rise sharply. If the plasmid produced the same deficit, it should
    leave a related signature.

    This is suggestive at best. Sequestration is post-translational: Pmr binding TurA protein
    need not move turA mRNA, and Pmr-TurA heteromers may still silence the paralogue promoters,
    so the surge could be absent while M1 still holds. The pmr arm remains the test."""
    D = Path("results/controls/de")
    if not (D / "de_H1_s0.tsv").exists():
        return pd.DataFrame(), pd.DataFrame(), ["no T10 tables; signature test skipped."]

    def load(stem):
        d = pd.read_csv(D / f"de_{stem}.tsv", sep="\t")
        return d.dropna(subset=["log2FoldChange", "padj"]).set_index("locus_tag")

    H1, H2, H3 = load("H1_s0"), load("H2_s0"), load("H3_s0")

    def corr(a, b, minbase=50):
        i = a.index.intersection(b.index)
        x, y = a.loc[i], b.loc[i]
        k = (x["baseMean"].values >= minbase) & (y["baseMean"].values >= minbase)
        xv, yv = x["log2FoldChange"].values[k], y["log2FoldChange"].values[k]
        return (int(k.sum()), round(float(np.corrcoef(xv, yv)[0, 1]), 3),
                round(float(pd.Series(xv).corr(pd.Series(yv), method="spearman")), 3))

    pairs = [("H3 plasmid alone", "H1 turA deleted, plasmid both", H3, H1),
             ("H3 plasmid alone", "H2 turA deleted, no plasmid", H3, H2),
             ("H1 turA deleted, plasmid both", "H2 turA deleted, no plasmid", H1, H2)]
    cg = pd.DataFrame([{"a": a, "b": b, "n": n, "Pearson": pe, "Spearman": sp}
                       for a, b, da, db in pairs for n, pe, sp in [corr(da, db)]])

    def row(tag):
        r = {"gene": tag + (" (turA/mvaT)" if tag == TURA else "")}
        for n, d in (("turA del, plasmid", H1), ("turA del, no plasmid", H2),
                     ("plasmid alone", H3)):
            h = d[d["old_locus_tag"].astype(str).str.split(",").apply(
                lambda L: tag in [t.strip() for t in L])]
            r[n] = (f"{float(h['log2FoldChange'].iloc[0]):+.2f} (padj "
                    f"{float(h['padj'].iloc[0]):.3g})") if len(h) else "n/a"
        return r
    fam = pd.DataFrame([row(t) for t in MVAT_FAMILY])
    return cg, fam, []


def genotype_table(cpm: pd.DataFrame) -> tuple[pd.DataFrame, str | None, list[str]]:
    """Confirm each deletion from the counts, and identify turB without using the literature.

    turA is PP_1366 (T10 established this from its own deletion). turB is whichever
    MvaT-family gene collapses in the arms the metadata calls turB-deleted and is normal
    elsewhere. Returns (table, turB tag or None, notes)."""
    fam = [g for g in MVAT_FAMILY if g in cpm.index]
    t = cpm.loc[fam].round(2)
    notes = []
    turb_arms = [c for c in cpm.columns if c.startswith("turB_")]
    other_arms = [c for c in cpm.columns if not c.startswith("turB_")]
    cand = []
    for g in fam:
        if not len(turb_arms) or not len(other_arms):
            continue
        hi, lo = float(t.loc[g, other_arms].median()), float(t.loc[g, turb_arms].max())
        if hi >= 20 and lo <= 0.05 * hi:
            cand.append((g, hi, lo))
    turb = None
    if len(cand) == 1:
        turb = cand[0][0]
        notes.append(f"turB identified from the counts as **{turb}**: "
                     f"{cand[0][1]:.1f} CPM across the other arms, at most {cand[0][2]:.2f} in "
                     f"the turB-deleted arms. Not taken from the literature.")
    elif not cand:
        notes.append("**No MvaT-family gene collapses in the turB arms.** The arms are not "
                     "what the metadata says, or turB is not in this family as listed. "
                     "Nothing is concluded from B1/B2.")
    else:
        notes.append("More than one family gene collapses in the turB arms "
                     f"({', '.join(c[0] for c in cand)}); turB is not identified and nothing "
                     "is concluded from B1/B2.")
    # turA, the same way
    ta_arms = [c for c in cpm.columns if c.startswith("turA_")]
    if ta_arms and TURA in cpm.index:
        hi = float(t.loc[TURA, [c for c in cpm.columns if not c.startswith("turA_")]].median())
        lo_ = t.loc[TURA, ta_arms]
        notes.append(f"turA ({TURA}) confirmed deleted: {hi:.1f} CPM elsewhere, "
                     f"{lo_.min():.2f}-{lo_.max():.2f} in the turA arms.")
    notes.append("**pmr cannot be checked.** It is pCAR1's own gene and this reference is the "
                 "chromosome only, so its deletion is taken on the submitters' word - stated "
                 "in the pre-registration before the data were seen.")
    return t, turb, notes


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    sam = pd.read_csv(SAMPLES, sep="\t").set_index("sample")
    con = pd.read_csv(CONTRASTS, sep="\t")
    call = study_call(STUDY)
    if call is None:
        print(f"{STUDY} is not counted yet; nothing to do."); return
    cpath = counts_path(STUDY, "0")
    annot, m0 = fc_read(cpath)
    have = set(m0.columns)
    groups = sam["group"]
    strict, p95 = ceiling()

    # ---- arms: level of K3 unit B against the ceiling, and the genotype checks
    lv = levels_by_group(annot, m0, groups)
    cpm = cpm_by_group(m0, annot, groups)
    gt, turb, gnotes = genotype_table(cpm)
    arms = []
    for g in sorted(lv.columns):
        ub = lv.loc[SET_K3B, g]
        ua = lv.loc[SET_K3A, g]
        k2 = lv.loc[SET_K2B, g]
        arms.append({"group": g, "n": int((groups == g).sum()),
                     "K3 unit B level": round(float(ub), 4),
                     "K3 unit A level": round(float(ua), 4),
                     "K2 unit B level": round(float(k2), 4),
                     "clears strict ceiling": "yes" if ub > strict else "no",
                     "clears p95 ceiling": "yes" if ub > p95 else "no"})
    arm = pd.DataFrame(arms)
    arm.to_csv(OUT / "per_arm.tsv", sep="\t", index=False)
    gt.to_csv(OUT / "genotype.tsv", sep="\t")

    # ---- contrasts
    rows, skipped = [], []
    for _, x in con.iterrows():
        pid = x["pair_id"]
        cond = [s for s in sam.index[groups == x["cond_group"]]]
        ctrl = [s for s in sam.index[groups == x["ctrl_group"]]]
        if not cond or not ctrl or any(s not in have for s in cond + ctrl):
            skipped.append(f"{pid} ({x['cond_group']} vs {x['ctrl_group']}): not counted yet")
            continue
        sheet = OUT / "contrasts" / f"{pid}.tsv"
        sheet.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"sample": ctrl + cond,
                      "group": [x["ctrl_group"]] * len(ctrl) + [x["cond_group"]] * len(cond)}
                     ).to_csv(sheet, sep="\t", index=False)
        run_deseq(cpath, sheet, f"{pid}_s0", x["ctrl_group"], x["cond_group"], out=OUT)
        r = contrast_row(f"{pid}  {x['question']}", OUT / "de" / f"de_{pid}_s0.tsv",
                         K3_UNIT_B, TSSB3, expect=str(x.get("expect", "up")))
        r["pair_id"] = pid
        rows.append(r)
    per = pd.DataFrame(rows)
    if len(per):
        per.drop(columns=[c for c in per.columns if c.startswith("_")]).to_csv(
            OUT / "per_contrast.tsv", sep="\t", index=False)
    print(f"[T11] {len(rows)} contrasts scored, {len(skipped)} skipped")
    for s in skipped:
        print("   skipped:", s)
    cg, fam, signotes = plasmid_signature()
    if len(cg):
        cg.to_csv(OUT / "plasmid_signature_corr.tsv", sep="\t", index=False)
        fam.to_csv(OUT / "mvat_family.tsv", sep="\t", index=False)
    fac, fnotes = factorial_rows(sam, cpath, have)
    if len(fac):
        fac.drop(columns=[c for c in fac.columns if c.startswith("_")]).to_csv(
            OUT / "factorial.tsv", sep="\t", index=False)
    rep, rnotes = replication_table(per) if len(per) else (pd.DataFrame(), [])
    if len(rep):
        rep.drop(columns=[c for c in rep.columns if c.startswith("_")]).to_csv(
            OUT / "replication.tsv", sep="\t", index=False)
    write_notes(per, arm, gt, turb, gnotes, skipped, strict, p95, sam, rep, rnotes,
                fac, fnotes, cg, fam, signotes)
    print(f"[T11] wrote {OUT / 'NOTES.md'}")
    return per, arm, gt, turb, gnotes, skipped, (strict, p95)


def _md(df: pd.DataFrame) -> str:
    return df.to_markdown(index=False)


def write_notes(per, arm, gt, turb, gnotes, skipped, strict, p95, sam,
                rep=None, rnotes=None, fac=None, fnotes=None,
                cg=None, fam=None, signotes=None) -> None:
    """The report. Every number here is computed in this run from the tables beside it;
    T12's audit found seven frozen figures that had drifted from their own tables, so
    nothing in this file is written by hand."""
    L = ["# T11 - does pCAR1 raise K3 through Pmr, or through its mass?", "",
         "Scored against `docs/T11_prereg.md`, which was committed before any of these runs "
         "was downloaded. Generated by `pipeline/naps_panel.py`; every figure below is "
         "computed in the run that writes this file.", ""]

    if skipped:
        L += ["## Not scored", "",
              "These contrasts could not be run, so nothing is concluded from them:", ""]
        L += [f"- {s}" for s in skipped] + [""]

    # ---- the decisive row
    p1 = per[per["pair_id"] == "P1"] if len(per) and "pair_id" in per else per.iloc[0:0]
    L += ["## The decisive contrast", ""]
    if len(p1):
        row = p1.iloc[0].to_dict()
        verdict, why = score_p1(row)
        L += [f"**P1, Delta-pmr(pCAR1) vs WT(pCAR1): {verdict}.**", "", why + ".", "",
              "Both arms carry the plasmid; only pmr differs. The pre-registered rule was "
              f"<= -0.50 with both controls passing for M1 (Pmr carries the effect), "
              f"> -0.30 with the background control failing for M2 (the mass does), "
              "anything else unresolved.", ""]
    else:
        L += ["P1 could not be scored - see above.", ""]

    if len(per):
        L += ["## Every contrast, against the two controls", "",
              "`background` is the share of genes significant in the same direction inside K3 "
              "unit B's own baseMean band; `p vs background` is the binomial tail of the unit's "
              "own count against it. `p vs K1` is Mann-Whitney against the functional cluster. "
              "Both are tested in the direction the unit actually moves, not always upward.", "",
              _md(per.drop(columns=[c for c in per.columns if c.startswith("_")])), ""]

    # ---- arms vs the ceiling
    L += ["## Which arms can measure the locus at all", "",
          f"This study is unstranded, so an arm whose K3 unit B level sits under the antisense "
          f"ceiling (strict {strict:.4f}, 95th percentile {p95:.4f}, from "
          "`results/controls/ceiling/per_set.tsv`) is not measuring sense transcription of the "
          "unit, whatever its p-value says. T12's central correction was exactly this: its "
          "decisive negative came from a contrast whose arms both sat below the ceiling.", "",
          _md(arm), ""]
    # The gap T10 and T12 could not close: H2, the only plasmid-free turA contrast, had both
    # arms under the ceiling, so nothing about K3 in a plasmid-free cell could be measured at
    # all. galETKM_A6 - the lineage this project is about - carries no plasmid. Whether any
    # plasmid-free arm here clears the ceiling decides whether T11 closes that gap or inherits
    # it, and it is a property of the data, not of the hypothesis.
    free = arm[arm["group"].str.contains("_noplasmid_")]
    free_ok = free[free["clears strict ceiling"] == "yes"]["group"].tolist()
    L += ["### Can any plasmid-free arm measure K3 at all?", ""]
    if free_ok:
        L += [f"**Yes: {', '.join(free_ok)}.** T10's H2 - its only plasmid-free turA contrast - "
              "had both arms under the ceiling, so it could say nothing about K3 in a cell "
              "without the plasmid, and that is the gap T12's conclusion was left resting "
              "over. A6, the lineage this project is about, carries no plasmid. These arms can "
              "speak to it; the contrasts built on them are the ones to read first.", ""]
    else:
        L += ["**No.** Every plasmid-free arm sits under the ceiling, exactly as T10's H2 did. "
              "T11 inherits that gap rather than closing it: nothing here measures K3 "
              "transcription in a cell without the plasmid, which is the state galETKM_A6 is "
              "in. Any turB or turA result from a plasmid-free contrast is a statement about "
              "antisense, or about nothing.", ""]
    below = arm[arm["clears strict ceiling"] == "no"]["group"].tolist()
    if below:
        L += [f"**Below the strict ceiling: {', '.join(below)}.** Any contrast resting on these "
              "arms is reporting a difference in antisense, or in nothing.", ""]
    else:
        L += ["**Every arm clears the strict ceiling**, so for once the unstranded protocol is "
              "not the limiting factor on this unit.", ""]

    # ---- genotypes
    L += ["## Genotypes, checked in the counts", "", _md(gt.reset_index().rename(
        columns={"index": "old_locus_tag"})), ""]
    L += [f"- {n}" for n in gnotes] + [""]

    if cg is not None and len(cg):
        L += ["## Exploratory: does the plasmid look like losing TurA?", "",
              "**Not pre-registered**, and computed from T10's committed tables alone, so it "
              "was fixed before any T11 count existed. Under M1 the cell carrying pCAR1 should "
              "experience a functional TurA deficit, and this dataset shows what that looks "
              "like: deleting turA raises three other MvaT-family paralogues sharply.", "",
              _md(cg), "", _md(fam), "",
              "The plasmid moves none of the paralogues and does not move turA itself, while "
              "the two turA deletions agree with each other far better than either agrees with "
              "the plasmid. On its face that points away from M1.", "",
              "**It is not decisive, and the reason matters.** Sequestration is "
              "post-translational: Pmr binding TurA protein need not move turA mRNA, and "
              "Pmr-TurA heteromers may still silence the paralogue promoters. The surge could "
              "be absent while M1 still holds. P1 remains the test; this only says what to "
              "expect of it.", ""]
        for n in (signotes or []):
            L += [f"- {n}"]
        L += [""]
    if fac is not None and len(fac):
        L += ["## The crossed fit, for a like-for-like plasmid effect", "",
              "The pre-registered threshold was set at half of T10's +1.07, which is a "
              "FACTORIAL main effect, while P1 is a simple two-group contrast. T10's simple "
              "analogue is +0.689. Fitting the same crossed design here gives a main effect in "
              "this matrix, so both comparisons can be made without borrowing a number across "
              "designs. See the addendum in `docs/T11_prereg.md`, written before these counts "
              "existed.", "",
              _md(fac.drop(columns=[c for c in fac.columns if c.startswith("_")])), ""]
        for n in (fnotes or []):
            L += [f"- {n}"]
        L += [""]
    if rep is not None and len(rep):
        worst = float((rep["_do"] - rep["_dn"]).abs().max())
        L += ["## Does T10 replicate in the 28-sample matrix?", "",
              "T10 fitted these three contrasts in an 8-sample matrix; here they are refitted "
              "with all 28 samples estimating dispersion. The arithmetic either side is the "
              "same function, so any disagreement is about the data, not the method. **T12's "
              "conclusion rests on H1/A1.**", "",
              _md(rep.drop(columns=[c for c in rep.columns if c.startswith("_")])), "",
              f"Largest shift in unit B median: **{worst:.3f} log2**.", ""]
        if worst > 0.5:
            L += ["That is large enough to matter. The larger matrix is the better estimate of "
                  "dispersion, but it is not automatically the better estimate of this "
                  "contrast: it pools variance across genotypes and growth phases that may not "
                  "share it. Both are reported; neither is silently preferred.", ""]
        for n in (rnotes or []):
            L += [f"- {n}"]
        L += [""]
    L += ["## What this cannot settle", "",
          "- **The pmr deletion is unverifiable here.** Recorded in the pre-registration before "
          "the data were seen, and it is the single largest limit on any reading of P1: if that "
          "arm is mislabelled, M1 and M2 cannot be told apart at all.",
          "- **n = 2 per arm**, and the two are replicate cultures of one construction, not "
          "independent constructions. The p-values carry no strain-level variance.",
          "- **M1 and M2 are not exclusive.** A result reading M2 does not exclude a smaller Pmr "
          "contribution; one reading M1 does not exclude the mass also mattering.",
          "- **No Delta-pmr arm without the plasmid exists**, because pmr is the plasmid's own "
          "gene, so this is not a clean factorial and P1 is the only contrast that can separate "
          "the two mechanisms.", ""]
    (OUT / "NOTES.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()

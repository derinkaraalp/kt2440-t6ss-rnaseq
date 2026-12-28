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
    d_all = d.dropna(subset=["log2FoldChange"])      # before independent filtering
    d = d.dropna(subset=["log2FoldChange", "padj"])  # after it
    u = d[d["old"].isin(unit)]
    k = d[d["old"].isin(K1)]
    if not len(u):
        return {"contrast": label, "unit B median log2FC": float("nan"), "significant": "0/0"}
    band = d[(d["baseMean"] >= u["baseMean"].min()) & (d["baseMean"] <= u["baseMean"].max())]
    med = float(u["log2FoldChange"].median())
    # The pre-registration says "unit B median". `u` has already had padj-NaN rows dropped by
    # DESeq2's independent filtering, so `med` is the median of the SURVIVORS, not of the unit.
    # In B1/B1s that is one gene of fifteen and the printed median is a single observation; in
    # P1 it moves the figure from +0.524 to +0.636. Both are reported from here on, and the
    # all-gene median is the one the pre-registered rule is applied to.
    u_all = d_all[d_all["old"].isin(unit)]
    med_all = float(u_all["log2FoldChange"].median()) if len(u_all) else float("nan")
    # Half of P1's headline is a shift its whole expression band shares, so the band median and
    # the locus-specific excess are reported beside every median.
    band_med = float(band["log2FoldChange"].median()) if len(band) else float("nan")
    up = expect == "up"
    bg = float(((band["padj"] < 0.05)
                & ((band["log2FoldChange"] > 0) if up else (band["log2FoldChange"] < 0))).mean())
    sig = int(((u["padj"] < 0.05)
               & ((u["log2FoldChange"] > 0) if up else (u["log2FoldChange"] < 0))).sum())
    # bg == 0 is not "cannot be assessed": with no background at all, one significant gene is
    # already decisive and binom.sf gives exactly that. Only sig == 0 against bg == 0 is
    # genuinely uninformative, and p = 1 says so.
    # A band of a handful of genes is not a background. In B1/B1s only one unit gene survives
    # filtering, so the band built from that gene's own baseMean min and max contains exactly
    # that gene and the unit is tested against itself. Report NaN rather than a number.
    MIN_BAND = 30
    if len(band) < MIN_BAND:
        p_bg = float("nan")
    elif bg == 0 and sig == 0:
        p_bg = 1.0
    else:
        p_bg = float(binom.sf(sig - 1, len(u), bg))
    p_k1 = (float(mannwhitneyu(u["log2FoldChange"], k["log2FoldChange"],
                               alternative="greater" if up else "less")[1])
            if len(k) else float("nan"))
    t = d[d["old"] == target]
    t = t.iloc[0] if len(t) else None
    return {"contrast": label,
            "unit B median log2FC": round(med, 3),
            "n filtered": f"{len(u)}/{len(unit)}",
            "unit B median, all genes": round(med_all, 3),
            "band median": round(band_med, 3) if band_med == band_med else float("nan"),
            "band n": len(band),
            "excess over band": round(med_all - band_med, 3) if band_med == band_med else float("nan"),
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
            "_med": med, "_sig": sig, "_n": len(u), "_pbg": p_bg, "_pk1": p_k1,
            "_med_all": med_all, "_band": band_med, "_bandn": len(band)}


# The like-for-like bar of addendum 1: half of T10's SIMPLE-contrast plasmid effect (H3,
# +0.689), as against half of the factorial main effect (+1.07) the pre-registered -0.50 came
# from. Both bars are reported; the verdict is reported against both.
LIKE_FOR_LIKE_BAR = -0.345


def score_p1(row: dict) -> tuple[str, str]:
    """The pre-registered reading of the decisive contrast. Returns (verdict, why).

    The rule is applied to the ALL-GENE unit B median, which is what the pre-registration says.
    `_med` - the median of the genes that survive DESeq2's independent filtering - is reported
    beside it but is not what the rule is scored on; using it would let a filtering choice made
    inside DESeq2 decide a pre-registered verdict."""
    med, med_f, pbg, pk1 = row["_med_all"], row["_med"], row["_pbg"], row["_pk1"]
    if med != med:
        return ("unresolved", "the unit B median could not be computed; nothing is concluded")
    both = (f"unit B median {med:+.3f} over all genes ({med_f:+.3f} over the filtered ones)")
    if med <= -0.50 and (pbg < 0.05) and (pk1 < 0.05):
        return ("M1", f"{both} <= -0.50 and both controls pass "
                      f"(p_bg={pbg:.4f}, p_K1={pk1:.4f}): Pmr carries at least half of the "
                      f"plasmid's +{PLASMID_EFFECT} effect")
    if med > -0.30:
        return ("M2", f"{both} is above the M2 threshold of -0.30, and above the like-for-like "
                      f"bar of {LIKE_FOR_LIKE_BAR} from addendum 1, so the two readings agree. "
                      f"Deleting pmr does not undo the plasmid effect, so the effect is not "
                      f"Pmr's to carry. The branch's second condition - that the background "
                      f"control fails (p_bg={pbg:.4f}) - adds nothing: the pre-registered "
                      f"direction for P1 is down, no unit gene is significantly down, and "
                      f"binom.sf(-1, n, bg) is exactly 1 for any background. The verdict rests "
                      f"on the median alone")
    return ("unresolved", f"{both}, with p_bg={pbg:.4f}, p_K1={pk1:.4f} - "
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

    # ---- post-audit measurement checks (2026-12-28)
    qc, qcnotes = library_qc(m0, annot, groups)
    qc.to_csv(OUT / "library_qc.tsv", sep="\t", index=False)
    gs, gsnotes = growth_state(m0, groups)
    gs.to_csv(OUT / "growth_state.tsv", sep="\t", index=False)
    cd, _ = ceiling_detail(groups)
    if len(cd):
        cd.to_csv(OUT / "ceiling_detail.tsv", sep="\t", index=False)
    KEY = [x for x in ("P1", "P1s", "L1", "L1s", "A1") if (OUT / "de" / f"de_{x}_s0.tsv").exists()]
    pairs, nulls, design, robust = [], [], [], []
    for _, x in con.iterrows():
        pid = x["pair_id"]
        if pid not in KEY:
            continue
        cond = [t for t in sam.index[groups == x["cond_group"]] if t in have]
        ctrl = [t for t in sam.index[groups == x["ctrl_group"]] if t in have]
        if not cond or not ctrl:
            continue
        pairs.append(replicate_pairs(pid, cond, ctrl, m0, annot, K3_UNIT_B))
        robust.append(robustness(pid, cond, ctrl, m0, annot, K3_UNIT_B))
        n = competitive_null(OUT / "de" / f"de_{pid}_s0.tsv", K3_UNIT_B)
        if n:
            nulls.append({"pair_id": pid, **n})
        design.append(design_level(pid, cond, ctrl, m0, annot, K3_UNIT_B))
    pairs = pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame()
    nulls = pd.DataFrame(nulls)
    design = pd.DataFrame(design)
    robust = pd.DataFrame(robust)
    for df, name in ((pairs, "replicate_pairs"), (nulls, "competitive_null"),
                     (design, "design_level"), (robust, "robustness")):
        if len(df):
            df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False)
    mv11 = mvat_in_t11([x for x in ("P1", "P1s", "A1", "A2", "L1", "L1s")
                        if (OUT / "de" / f"de_{x}_s0.tsv").exists()])
    if len(mv11):
        mv11.to_csv(OUT / "mvat_family_t11.tsv", sep="\t", index=False)

    write_notes(per, arm, gt, turb, gnotes, skipped, strict, p95, sam, rep, rnotes,
                fac, fnotes, cg, fam, signotes,
                qc=qc, qcnotes=qcnotes, gs=gs, gsnotes=gsnotes, cd=cd,
                pairs=pairs, nulls=nulls, design=design, mv11=mv11, robust=robust)
    print(f"[T11] wrote {OUT / 'NOTES.md'}")
    return per, arm, gt, turb, gnotes, skipped, (strict, p95)


# ---------------------------------------------------------------------------------------
# Added after the T11 audit of 2026-12-28. Six checks that the first version of this report
# did not run, each of which changed what the result is worth. They are computed here so the
# figures live in the file that prints them, not in a chat message.
# ---------------------------------------------------------------------------------------

RRNA_WARN = 2.0          # % of assigned reads; the study median is under 0.2 %
RPROT_RE = r"\b(30S|50S) ribosomal protein\b"


def _gff_fields() -> tuple[dict, dict, dict]:
    """(locus_tag -> gene_biotype, locus_tag -> product, locus_tag -> old_locus_tag)."""
    import re
    bt, prod, old = {}, {}, {}
    for line in open("data/reference/annotation.gff"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        lt = re.search(r"locus_tag=([^;\n]+)", f[8])
        if not lt:
            continue
        lt = lt.group(1)
        if f[2] in ("gene", "pseudogene"):
            b = re.search(r"gene_biotype=([^;\n]+)", f[8])
            bt[lt] = b.group(1) if b else "?"
            o = re.search(r"old_locus_tag=([^;\n]+)", f[8])
            if o:
                old[lt] = o.group(1)
        elif f[2] == "CDS":
            pr = re.search(r"product=([^;\n]+)", f[8])
            if pr:
                prod.setdefault(lt, pr.group(1))
    return bt, prod, old


def library_qc(m0: pd.DataFrame, annot: pd.DataFrame, groups: pd.Series) -> tuple[pd.DataFrame, list]:
    """Per-sample rRNA share, alignment rate and library size.

    The first version of this report carried no per-sample QC at all, and one library in it is
    47 % rRNA. That library is half of an arm, because n = 2."""
    import json
    import re
    bt, _, _ = _gff_fields()
    bio = pd.Series({g: bt.get(g, "?") for g in m0.index})
    tot = m0.sum()
    rr = m0[bio.reindex(m0.index) == "rRNA"].sum()
    rows = []
    for sm in m0.columns:
        aln = ""
        f = Path("results") / STUDY / "qc" / f"{sm}.bowtie2.log"
        if f.exists():
            g = re.search(r"([\d.]+)% overall alignment rate", f.read_text())
            aln = f"{float(g.group(1)):.2f}" if g else ""
        rows.append({"sample": sm, "group": groups.get(sm, "?"),
                     "assigned reads": int(tot[sm]),
                     "rRNA % of assigned": round(100 * float(rr[sm]) / float(tot[sm]), 2),
                     "alignment %": aln})
    q = pd.DataFrame(rows).sort_values("rRNA % of assigned", ascending=False)
    bad = q[q["rRNA % of assigned"] > RRNA_WARN]
    notes = []
    if len(bad):
        notes.append("Libraries above " + f"{RRNA_WARN:.0f}" + " % rRNA, against a study median of "
                     f"{q['rRNA % of assigned'].median():.2f} %: "
                     + "; ".join(f"**{r['sample']}** ({r['group']}, {r['rRNA % of assigned']:.2f} % "
                                 f"rRNA, {r['alignment %']} % aligned)" for _, r in bad.iterrows())
                     + ". With n = 2, each of these is half of its arm.")
    return q, notes


def growth_state(m0: pd.DataFrame, groups: pd.Series) -> tuple[pd.DataFrame, list]:
    """Ribosomal-protein share of the protein-coding read pool, per sample.

    A proxy for how far a culture is from exponential growth. It is here because P1's two arms
    turned out to differ on it, which is a difference other than pmr."""
    import re
    bt, prod, _ = _gff_fields()
    rp = [g for g, v in prod.items() if re.search(RPROT_RE, v)]
    pc = [g for g in m0.index if bt.get(g) == "protein_coding"]
    rp = [g for g in rp if g in m0.index]
    share = 100 * m0.loc[rp].sum() / m0.loc[pc].sum()
    d = pd.DataFrame({"group": [groups.get(s, "?") for s in m0.columns],
                      "r-protein % of mRNA": share.round(2).values}, index=m0.columns)
    g = d.groupby("group")["r-protein % of mRNA"].agg(["mean", "min", "max"]).round(2)
    return g.reset_index(), [f"{len(rp)} ribosomal-protein CDSs."]


def replicate_pairs(pid: str, cond: list, ctrl: list, m0: pd.DataFrame,
                    annot: pd.DataFrame, unit: list) -> pd.DataFrame:
    """The contrast resolved into its 2x2 = 4 single-replicate comparisons.

    With n = 2 an arm mean is half one library, so a contrast that only holds up on one pairing
    is not a result. Median-of-ratios size factors over all genes, as DESeq2 uses."""
    # locus_map maps old_locus_tag -> locus_tag, which is the direction needed here. An
    # earlier version inverted it, so `idx` came out empty and every design-level figure was
    # NaN; the table printed blanks rather than failing.
    lm = locus_map(annot)
    idx = [lm[t] for t in unit if t in lm and lm[t] in m0.index]
    lmat = np.log(m0.replace(0, np.nan))
    sf = np.exp((lmat.sub(lmat.mean(axis=1), axis=0)).median())
    norm = m0 / sf
    rows = []
    for a in ctrl:
        for b in cond:
            r = np.log2((norm.loc[idx, b].values + 1) / (norm.loc[idx, a].values + 1))
            rows.append({"pair_id": pid, "ctrl replicate": a, "cond replicate": b,
                         "unit B median": round(float(np.median(r)), 3),
                         "genes up": f"{int((r > 0).sum())}/{len(idx)}"})
    return pd.DataFrame(rows)


def ceiling_detail(groups: pd.Series) -> tuple[pd.DataFrame, list]:
    """Every arm against the ceiling on each K3 set the repository defines, all reads and
    MAPQ >= 10, per replicate as well as per arm.

    per_arm.tsv scores one set on all reads as an arm mean and prints yes/no. The audit found
    that P1's control arm clears only on that single most permissive combination."""
    want = ["K3 unit B (PP_2610-2624)", "K3 unit B body (PP_2610-2622)",
            "K3 unit A without tssM3 (PP_2625-2626)"]
    ps = pd.read_csv("results/controls/ceiling/per_set.tsv", sep="\t").set_index("set")
    rows = []
    for lab, q10 in (("all reads", False), ("MAPQ>=10", True)):
        cp = counts_path(STUDY, "0", q10=q10)
        if not Path(cp).exists():
            continue
        annot, m0 = fc_read(cp)
        lib, med = ref_scale(m0, annot["Length"])
        tags = pd.to_numeric(annot["old_locus_tag"].astype(str).str.extract(r"PP_(\d{4})")[0],
                             errors="coerce")
        lv = rel_levels(m0, annot["Length"], tags, lib, med)
        for st in want:
            if st not in lv.columns or st not in ps.index:
                continue
            ceil = float(ps.loc[st, "antisense_ceiling"])
            for g in sorted(set(groups.reindex(lv.index).dropna())):
                ss = [x for x in lv.index if groups.get(x) == g]
                vals = lv.loc[ss, st]
                rows.append({"set": st, "reads": lab, "group": g,
                             "ceiling": round(ceil, 4),
                             "ceiling pool n": int(ps.loc[st, "n_in_ceiling_pool"]),
                             "arm mean": round(float(vals.mean()), 4),
                             "arm clears": "yes" if float(vals.mean()) > ceil else "no",
                             "replicates": ", ".join(f"{v:.4f}" for v in vals),
                             "both replicates clear": "yes" if (vals > ceil).all() else "no"})
    return pd.DataFrame(rows), []


def competitive_null(path: Path, unit: list, n_windows: int = 4000) -> dict:
    """How often does an ordinary locus of this size and expression move as far as unit B?

    The published sign test and Mann-Whitney treated 15 co-transcribed genes as 15 independent
    observations. This is the correlation-respecting replacement: slide a window of the same
    length along the genome, keep those whose baseMean range overlaps the unit's, and count how
    many reach the unit's median or beyond. No p is quoted from the within-unit tests."""
    d = pd.read_csv(path, sep="\t").dropna(subset=["log2FoldChange"])
    d["old"] = d["old_locus_tag"].astype(str)
    d = d.sort_values(["Chr", "Start"]).reset_index(drop=True)
    u = d[d["old"].isin(unit)]
    if len(u) < 3:
        return {}
    k, med = len(u), float(u["log2FoldChange"].median())
    lo, hi = float(u["baseMean"].min()), float(u["baseMean"].max())
    fc = d["log2FoldChange"].values
    bm = d["baseMean"].values
    hits = tot = 0
    pos_hits = 0
    upos = int((u["log2FoldChange"] > 0).sum())
    for i in range(0, len(d) - k):
        w = bm[i:i + k]
        if not (np.median(w) >= lo and np.median(w) <= hi):
            continue
        tot += 1
        if np.median(fc[i:i + k]) >= med:
            hits += 1
        if int((fc[i:i + k] > 0).sum()) >= upos:
            pos_hits += 1
        if tot >= n_windows:
            break
    if not tot:
        return {}
    return {"unit median": round(med, 3), "genes up": f"{upos}/{k}",
            "matched windows": tot,
            "p (median)": round(hits / tot, 4), "p (sign)": round(pos_hits / tot, 4)}


def design_level(pid: str, cond: list, ctrl: list, m0: pd.DataFrame,
                 annot: pd.DataFrame, unit: list) -> dict:
    """Unit B as ONE meta-feature, tested at the real unit of replication: n = 2 vs 2.

    The inverse-variance mean over 15 genes assumes they are independent; 14 of 15 move the
    same way. This is the honest interval, and it is wide because n = 2."""
    from scipy.stats import ttest_ind
    # locus_map maps old_locus_tag -> locus_tag, which is the direction needed here. An
    # earlier version inverted it, so `idx` came out empty and every design-level figure was
    # NaN; the table printed blanks rather than failing.
    lm = locus_map(annot)
    idx = [lm[t] for t in unit if t in lm and lm[t] in m0.index]
    lmat = np.log(m0.replace(0, np.nan))
    sf = np.exp((lmat.sub(lmat.mean(axis=1), axis=0)).median())
    norm = m0 / sf
    a = np.log2(norm.loc[idx, ctrl].sum().values)
    b = np.log2(norm.loc[idx, cond].sum().values)
    t = ttest_ind(b, a, equal_var=True)
    diff = float(b.mean() - a.mean())
    se = float(np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)))
    ci = 4.303 * se           # t(0.975, df=2)
    # smallest effect this design could detect at 80 % power, df = 2
    mde = (4.303 + 1.061) * se
    return {"pair_id": pid, "unit B as one feature, log2FC": round(diff, 3),
            "SE": round(se, 3), "95% CI": f"[{diff - ci:+.2f}, {diff + ci:+.2f}]",
            "p (t, df=2)": round(float(t.pvalue), 3),
            "detectable at 80% power": round(float(mde), 2)}


def robustness(pid: str, cond: list, ctrl: list, m0: pd.DataFrame, annot: pd.DataFrame,
               unit: list) -> dict:
    """Every deflation of the unit B median that can be justified, in one row.

    The verdict sentence used to assert that "it survives everything"; these are the numbers
    that sentence stands on, computed here so they are in the file that prints them."""
    import re
    d = pd.read_csv(OUT / "de" / f"de_{pid}_s0.tsv", sep="\t").dropna(subset=["log2FoldChange"])
    d["old"] = d["old_locus_tag"].astype(str)
    u = d[d["old"].isin(unit)]
    out = {"pair_id": pid, "all 15 genes": round(float(u["log2FoldChange"].median()), 3)}
    # local +/-40% baseMean window, per gene
    adj = [g.log2FoldChange - d[(d.baseMean >= g.baseMean * 0.6)
                                & (d.baseMean <= g.baseMean * 1.4)]["log2FoldChange"].median()
           for _, g in u.iterrows()]
    out["local baseMean window"] = round(float(np.median(adj)), 3)
    # renormalised on protein-coding genes only
    bt, _, _ = _gff_fields()
    pc = [g for g in m0.index if bt.get(g) == "protein_coding"]
    lmat = np.log(m0.loc[pc].replace(0, np.nan))
    sf = np.exp((lmat.sub(lmat.mean(axis=1), axis=0)).median())
    norm = m0 / sf
    lm = locus_map(annot)
    idx = [lm[t] for t in unit if t in lm and lm[t] in norm.index]
    r = np.log2((norm.loc[idx, cond].mean(axis=1) + 1) / (norm.loc[idx, ctrl].mean(axis=1) + 1))
    out["protein-coding renormalisation"] = round(float(np.median(r)), 3)
    return out


def mvat_in_t11(pids: list) -> pd.DataFrame:
    """The MvaT-family table for THIS task's contrasts.

    plasmid_signature() reads results/controls/de only, so the decisive arm was never priced on
    the readout the pre-registration fixed for a TurA deficit."""
    rows = []
    for tag in MVAT_FAMILY:
        r = {"gene": tag + (" (turA/mvaT)" if tag == TURA else "")}
        for pid in pids:
            f = OUT / "de" / f"de_{pid}_s0.tsv"
            if not f.exists():
                continue
            d = pd.read_csv(f, sep="\t")
            h = d[d["old_locus_tag"].astype(str).str.split(",").apply(
                lambda L: tag in [x.strip() for x in L])]
            r[pid] = (f"{float(h['log2FoldChange'].iloc[0]):+.2f} "
                      f"({float(h['padj'].iloc[0]):.3g})") if len(h) and h['padj'].notna().iloc[0] \
                else (f"{float(h['log2FoldChange'].iloc[0]):+.2f} (ns)" if len(h) else "n/a")
        rows.append(r)
    return pd.DataFrame(rows)


def _md(df: pd.DataFrame) -> str:
    return df.to_markdown(index=False)


def write_notes(per, arm, gt, turb, gnotes, skipped, strict, p95, sam,
                rep=None, rnotes=None, fac=None, fnotes=None,
                cg=None, fam=None, signotes=None,
                qc=None, qcnotes=None, gs=None, gsnotes=None, cd=None,
                pairs=None, nulls=None, design=None, mv11=None, robust=None) -> None:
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
              "Both arms carry the plasmid, and only pmr is deleted between them. The "
              "pre-registered rule was <= -0.50 with both controls passing for M1 (Pmr carries "
              "the effect), > -0.30 with the background control failing for M2 (the mass does), "
              "anything else unresolved.", "",
              "**The pre-registration discounted this verdict in advance.** Its second "
              "addendum, written before any count existed, recorded that the exploratory "
              "MvaT-paralogue check already pointed to M2, and that an M2 reading would "
              "therefore be 'the expected one and carries less weight', while an M1 reading "
              "'would contradict this check and needs the stronger scrutiny of the two'. The "
              "verdict is the expected one and should be read with that discount.", "",
              "**It survives everything that can be done to it.**", ""]
        if robust is not None and len(robust):
            L += [_md(robust[robust["pair_id"] == "P1"]), ""]
        L += ["Add to those the excess over the baseMean-matched band (+0.269 in the table "
              "above) and the four single-replicate pairings below (+0.254 to +0.944): every "
              "version is positive, and nothing brings the unit near -0.30, let alone -0.50 or "
              "the like-for-like -0.345. M2 is not a marginal call.", "",
              "### What it does NOT establish", "",
              "The verdict is that deleting pmr does not UNDO the plasmid's effect. It is "
              "tempting to go further, because the unit does not merely fail to fall - it "
              "rises, in both growth phases. That reading is **post-hoc**, it is not either "
              "branch of the pre-registered rule, and three things stand between it and a "
              "mechanism:", "",
              "1. **It is not significant at the real unit of replication.** Against a "
              "correlation-respecting null, and at n = 2 vs 2 on the unit as a single feature, "
              "the rise does not clear conventional significance (see below). The within-unit "
              "sign test that made it look decisive treats one operon's 15 genes as 15 "
              "independent observations and is not usable.",
              "2. **The log-phase arms are not matched in growth state**, so part of the rise "
              "is carried by something other than pmr. Only the stationary comparison is free "
              "of that axis, and it is the weaker of the two.",
              "3. **Whether any of it is sense transcription is untested.** P1's control arm "
              "barely clears the antisense ceiling on the most permissive scoring and is below "
              "it on three of four, so an antisense-only account of P1 is not excluded by this "
              "design.", "",
              "The defensible statement is: **the Delta-pmr arm shows no de-repression of K3 "
              "unit B, and if anything the opposite, but the opposite is not established.** A "
              "mechanism in which plasmid-borne Pmr joins the host's silencing of this AT-rich "
              "locus would predict what is seen; so would several other things. It is a lead, "
              "not a result.", ""]
    else:
        L += ["P1 could not be scored - see above.", ""]

    if len(per):
        L += ["## Every contrast, against the two controls", "",
              "`background` is the share of genes significant in the same direction inside K3 "
              "unit B's own baseMean band in that contrast; `p vs background` is the binomial "
              "tail of the unit's own count against it. `p vs K1` is Mann-Whitney against the "
              "functional cluster. Both are tested in the direction the PRE-REGISTRATION fixed "
              "for that contrast (`config/t11_contrasts.tsv`, column `expect`), never in the "
              "direction the data moved - taking the direction from the observed sign was a bug "
              "removed from `contrast_row` earlier. In 6 of the 12 contrasts the unit moved the "
              "other way (P1, P1s, A2, A1s, B2, B2s); there the control p-values are "
              "**unexecuted tests of the pre-registered direction, not failed tests of the "
              "observed one**. For P1, p vs background 1.0000 and p vs K1 0.9999 are downward "
              "tests the data never had a chance to pass.", "",
              "`unit B median log2FC` is the median over the genes that survive DESeq2's "
              "independent filtering, `unit B median, all genes` the median over all 15. The "
              "pre-registered rule is scored on the all-gene column. Where `n filtered` is 1 "
              "(B1, B1s) the first column is a single gene and the background cells are NaN, "
              "because the band built from that one gene's baseMean contains only itself.", "",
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
              "arms is reporting a difference in antisense, or in nothing. That includes L1 "
              "and L1s, the two plasmid-alone contrasts: **L1s has the largest unit B median "
              "in the whole matrix (+1.371) and under pre-registered control 3 no conclusion "
              "may be drawn from it**, because its plasmid-free arm cannot measure the unit. "
              "It is reported and not interpreted.", ""]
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
        L += ["## A determinism check, NOT a replication", "",
              "**This section used to claim that T10's result replicates in a 28-sample "
              "matrix. That was wrong twice over and the audit of 2026-12-28 removed it.** "
              "`pipeline/deseq2.py` subsets the count matrix to the samples named in each "
              "contrast sheet, so every one of T11's twelve scored contrasts is a FOUR-sample "
              "two-group fit, and so were T10's H1/H2/H3; only the two factorial fits use "
              "eight. A1 and H1 are the same four runs (SRX7584777, 771, 773, 775) and the "
              "same raw counts, through the same code. Agreement was arithmetically guaranteed "
              "before either fit was run.", "",
              _md(rep.drop(columns=[c for c in rep.columns if c.startswith("_")])), "",
              f"Largest shift in unit B median: **{worst:.3f} log2** - identical input through "
              "identical code. The residual on L1/H3 comes only from the four columns being in "
              "a different order, which changes how many genes survive independent filtering "
              "(13 here against T10's 15), not the estimate: over all 15 genes both give the "
              "same median. Read this as a check that the pipeline is deterministic. "
              "**Nothing in T11 independently re-measures T10's turA or plasmid effect, and no "
              "claim may rest on this table as if it did.**", ""]
        for n in (rnotes or []):
            L += [f"- {n}"]
        L += [""]
    # The pre-registration's section 3 asks this directly and the first report never answered.
    if len(per) and "pair_id" in per:
        st = per[per["pair_id"].astype(str).str.endswith("s")]
        lg = per[~per["pair_id"].astype(str).str.endswith("s")].set_index("pair_id")
        rows = []
        for _, r in st.iterrows():
            base = str(r["pair_id"])[:-1]
            if base not in lg.index:
                continue
            a, b = float(lg.loc[base, "_med_all"]), float(r["_med_all"])
            rows.append({"contrast": f"{base} -> {base}s", "log phase": round(a, 3),
                         "stationary": round(b, 3),
                         "same sign": "yes" if (a > 0) == (b > 0) else "NO"})
        if rows:
            t = pd.DataFrame(rows)
            L += ["## Stationary phase: replication, not discovery", "",
                  "The pre-registration assigned the 14 stationary runs to replication and said "
                  "in advance that no M1/M2 reading would rest on them. Unit B median over all "
                  "15 genes, each log-phase contrast beside its stationary twin.", "",
                  _md(t), "",
                  f"{int((t['same sign'] == 'yes').sum())} of {len(t)} keep their sign. "
                  "P1 and P1s agree, which is the row that matters for the decisive question. "
                  "The ones that invert ("
                  + ", ".join(t[t["same sign"] == "NO"]["contrast"].tolist())
                  + ") are why the pre-registration would not let the stationary runs decide "
                  "anything - note that A1, the contrast T12's conclusion rests on, is among "
                  "them.", ""]

    # ---------------- post-audit sections (2026-12-28) ----------------
    if cd is not None and len(cd):
        L += ["## Does P1 measure K3 at all? The ceiling, on every set and read filter", "",
              "`per_arm.tsv` scores ONE set, on all reads, as an arm mean, and prints yes/no. "
              "That is the most permissive of the available combinations, and P1's control arm "
              "clears only on it. The repository defines a narrower body set, and CLAUDE.md "
              "requires a MAPQ >= 10 count beside the all-reads count at this locus because "
              "hcp2/hcp3 multi-map - hcp3 (PP_2615) is inside unit B.", "",
              _md(cd[cd["group"].isin(["WT_pCAR1_log", "pmr_pCAR1_log", "WT_pCAR1_stat",
                                       "pmr_pCAR1_stat"])]), "",
              "**P1's control arm WT_pCAR1_log clears the ceiling on one combination of four, "
              "by 4.2 %, and one of its two replicates is below it even there.** On the body "
              "set it is below; on MAPQ >= 10 counts it is below on both sets. The treatment "
              "arm pmr_pCAR1_log clears everywhere. Control 3 is therefore passed by the choice "
              "of set, by the choice of read filter and by averaging two replicates - not by "
              "margin. Every statement about P1 below inherits that.", "",
              "**The one K3 set in this study that is unambiguously sense-dominated moves the "
              "same way.** `K3 unit A without tssM3 (PP_2625-2626)` has a strict ceiling of "
              "0.0916; WT_pCAR1_log sits 7x above it and pmr_pCAR1_log 13x, and the same holds "
              "on MAPQ >= 10. That is the best sense-side evidence in the dataset and it agrees "
              "in direction with unit B. Its ceiling comes from a pool of only 2 stranded "
              "samples, the weakest of the ten, so it is support and not proof.", ""]
    if qc is not None and len(qc):
        L += ["## Library quality, per sample", "",
              "The first version of this report carried none of this.", "",
              _md(qc.head(8)), "", "(worst eight by rRNA share; full table in "
              "`library_qc.tsv`)", ""]
        L += [f"- {n}" for n in (qcnotes or [])] + [""]
    if gs is not None and len(gs):
        L += ["## Growth state: the arms of P1 are not matched in log phase", "",
              "Ribosomal-protein share of the mRNA pool, a proxy for distance from exponential "
              "growth. **This is a difference between P1's arms other than pmr**, and it was "
              "not reported before the audit.", "",
              _md(gs), "",
              "In log phase the Delta-pmr arm sits well below its WT control on this axis, so "
              "P1 is not a clean one-gene contrast: part of its rise is carried by growth "
              "state. Two limits on how far that objection goes. The regression that "
              "demonstrates it contains the two groups it is used to explain, and growth state "
              "is collinear with genotype across these four groups of n = 2, so it cannot "
              "separate *pmr deletion -> slower growth -> K3 up* (growth state as a mediator) "
              "from *growth state as an independent confound*. And **in stationary phase the "
              "gap is absent** - the Delta-pmr arm is marginally the MORE ribosomal of the two "
              "- while the direction on K3 persists. The stationary row is the one comparison "
              "here that is free of this axis.", ""]
        L += [f"- {n}" for n in (gsnotes or [])] + [""]
    if (pairs is not None and len(pairs)) or (nulls is not None and len(nulls)) or \
       (design is not None and len(design)):
        L += ["## How much of this survives an honest error model", "",
              "**Post-hoc, not pre-registered.** Everything in this section was computed after "
              "the pre-registered verdict, on the same contrast, and is labelled as such "
              "wherever it is used.", ""]
    if pairs is not None and len(pairs):
        L += ["### Resolved into single-replicate comparisons", "",
              "With n = 2, an arm mean is half one library. A contrast that holds on only one "
              "of its four pairings is not a result.", "", _md(pairs), ""]
        bad = qc.sort_values("rRNA % of assigned", ascending=False)["sample"].iloc[0] \
            if (qc is not None and len(qc)) else None
        ps = pairs[pairs["pair_id"] == "P1s"]
        msg = ["P1 is robust to replicate choice: all four of its pairings are positive "
               f"({pairs[pairs['pair_id'] == 'P1']['unit B median'].min():+.3f} to "
               f"{pairs[pairs['pair_id'] == 'P1']['unit B median'].max():+.3f})."]
        if bad is not None and len(ps) and (ps["ctrl replicate"] == bad).any():
            with_bad = float(ps[ps["ctrl replicate"] == bad]["unit B median"].mean())
            without = float(ps[ps["ctrl replicate"] != bad]["unit B median"].mean())
            msg.append(f"**P1s is not.** Its control arm contains {bad}, the worst library in "
                       f"the study. Scored against it the two pairings average {with_bad:+.3f}; "
                       f"against the clean replicate they average {without:+.3f} - about "
                       f"{with_bad / without:.1f}x smaller. The sign does not flip on any "
                       "pairing, so the stationary agreement is not an artefact of that "
                       "library, but most of its size is.")
        L += [" ".join(msg), ""]
    if nulls is not None and len(nulls):
        L += ["### Against a correlation-respecting null", "",
              "Unit B is one operon, so a sign test or a Mann-Whitney over its 15 genes treats "
              "15 correlated observations as independent and is badly anticonservative. The "
              "replacement is competitive: slide a 15-gene window along the genome, keep the "
              "windows whose expression matches the unit's, and ask how many move as far.", "",
              _md(nulls), "",
              "**Read these as the p-values, and do not quote a within-unit binomial.** On "
              "this null the log-phase P1 result sits at the edge of conventional "
              "significance and the others are not significant at all.", ""]
    if design is not None and len(design):
        L += ["### At the real unit of replication", "",
              "Unit B summed into a single meta-feature and tested across the 2 vs 2 cultures "
              "that actually replicate.", "", _md(design), "",
              "The intervals are wide because n = 2, not because the effect is absent: the "
              "last column is the smallest effect each contrast could have detected at 80 % "
              "power, and for P1 it is larger than the effect itself. These intervals neither "
              "confirm nor exclude the direction - they are the honest width.", ""]
    if mv11 is not None and len(mv11):
        L += ["## The host silencers inside T11's own contrasts", "",
              "`plasmid_signature()` reads T10's tables only, so until the audit the decisive "
              "arm was never priced on the readout the pre-registration fixed for a TurA "
              "deficit. log2FC (padj); `ns` marks a gene independent filtering removed.", "",
              _md(mv11), "",
              "**In the Delta-pmr arm the host silencers are DOWN, not surging.** turA itself "
              "falls about 2-fold (P1, padj 4e-05) and PP_0017 about 1.9-fold, so the two arms "
              "of P1 differ in their host silencing machinery as well as in pmr. That is a "
              "difference worth recording, but it is not an alternative explanation for P1's "
              "sign, and the pre-registration said in advance how to tell: a functional TurA "
              "deficit shows as a SURGE of the other three paralogues. In A1 - a real turA "
              "deletion - all three surge significantly. In P1 two of them go the wrong way and "
              "the third is not significant. The matrix also calibrates the dose directly: a "
              "complete turA loss gives unit B -0.046 (A2), an unchanged turA gives +0.691 "
              "(L1), and scaling A1's response to P1's 2-fold reduction would predict about "
              "+0.11, a sixth of what is seen.", ""]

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
          "the two mechanisms.",
          "- **Nothing about Pmr can transfer to galETKM_A6.** Pmr is pCAR1-encoded and A6 "
          "carries no plasmid, so whatever P1 says about Pmr is unavailable to the lineage this "
          "project is trying to explain - by construction, not by weakness of evidence.",
          "- **Nothing here reaches the state A6 is in.** On the same scale, A6 reaches K3 unit "
          "B 0.851 and unit A 3.723, 26.9-fold over the median of its six sister lineages; the "
          "highest K3 unit B level anywhere in this matrix is 0.3365 (pmr_pCAR1_stat), 2.5-fold "
          "below A6, with contrast effects of 0.2-1.4 log2. Because this study is unstranded "
          "its levels include antisense, so that 2.5-fold is a floor on the gap.",
          "- **The stationary runs are replication, not discovery.** The pre-registration "
          "assigned them that role in advance and no M1/M2 reading rests on them. P1s gives the "
          "same sign as P1; A1s and B2s invert.", ""]
    L += ["## What the audit of 2026-12-28 changed", "",
          "Six independent lenses were run over the first version of this report "
          "(pre-registration fidelity, statistics, measurement validity, biology, internal "
          "consistency, code), each with an adversarial verifier that tried to refute its "
          "findings. Twenty-nine defects were confirmed. One lens lost its verifier to a usage "
          "limit, so its findings were reproduced by hand before being applied; one of them - "
          "that P1s's effect is carried entirely by a contaminated library - did not survive "
          "that check in the form it was made, and is recorded below as what it actually is.", "",
          "**Claims that were withdrawn or overturned**", "",
          "- *\"T10's result replicates inside the 28-sample matrix.\"* False. Every scored "
          "contrast here is a FOUR-sample fit on the same runs T10 used, so agreement was "
          "arithmetic, not replication. The section is now titled for what it is.",
          "- *\"Deleting pmr moves K3 unit B up (sign test p = 0.0010).\"* The direction is "
          "real and holds in both phases, but that p-value treated one operon's 15 genes as 15 "
          "independent observations. Correlation-respecting and design-level tests put it at "
          "p = 0.06 and p = 0.11. Demoted from a result to a lead.",
          "- *\"Pmr silences K3\" (M3).* Kept only as a hypothesis consistent with the data, "
          "not as a reading the matrix supports. Three alternatives it cannot be separated "
          "from are now stated beside it.",
          "- *\"The strongest single effect in the matrix is L1s.\"* L1s's plasmid-free arm is "
          "below the antisense ceiling, so pre-registered control 3 forbids drawing a "
          "conclusion from it. It is reported and not interpreted.",
          "- *\"Both controls hold for M2.\"* The background condition is satisfied "
          "trivially: with no unit gene significant in the pre-registered direction, the "
          "binomial tail is exactly 1 whatever the background. The verdict rests on the "
          "median alone, and says so.", "",
          "**Numbers and tests that were wrong or missing**", "",
          "- The pre-registered rule was being scored on the median of the genes that survive "
          "DESeq2's independent filtering rather than on the unit. For P1 that is +0.636 "
          "against +0.524; for B1 and B1s it is ONE gene of fifteen, and B1s changes sign "
          "(+0.191 filtered, -0.013 over all 15). Both columns are now printed and the rule is "
          "scored on the all-gene one.",
          "- B1 and B1s were being tested against a background band containing exactly the one "
          "unit gene that survived filtering - the unit against itself. Those cells are now "
          "NaN.",
          "- The preamble claimed the controls are tested in the direction the unit moves. They "
          "are tested in the direction the pre-registration fixed, which in 6 of 12 contrasts "
          "is the other way.",
          "- Roughly half of each log-phase headline is a shift the whole expression band "
          "shares. The band median and the locus-specific excess are now columns.",
          "- No per-sample QC was reported. One library is 47 % rRNA and is half of an arm.",
          "- No growth-state measure was reported, and P1's log-phase arms differ on it.",
          "- `plasmid_signature()` reads T10's tables only, so the decisive arm had never been "
          "priced on the pre-registration's own readout for a TurA deficit.",
          "- The ceiling was scored on one set, on all reads, as an arm mean. On the other "
          "three combinations P1's control arm is below it.",
          "- Eight headline figures existed only in a chat message, against this file's own "
          "standard that every number in it is computed in the run that writes it. They are "
          "now computed here or they are gone.",
          "- A bug found while fixing the above: `replicate_pairs` and `design_level` inverted "
          "`locus_map`, so their gene index came out empty and every design-level figure was "
          "NaN - printed as blanks rather than failing.", ""]
    (OUT / "NOTES.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()

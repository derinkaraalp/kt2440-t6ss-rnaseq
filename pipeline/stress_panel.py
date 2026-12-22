#!/usr/bin/env python3
"""T13 - is the K3 unit B promoter osmotic-specific, or does any stress open it?

This script implements `docs/T13_prereg.md` and nothing else. Every threshold, every column and
the verdict wording were fixed in that file before a read of the new arms existed; this is the
machine that applies them, so that the answer cannot be chosen after seeing the data.

The arms it scores (`config/stress_panel_contrasts.tsv`):

  GSE85475  (single-end, -s 2)  NaCl / imipenem / H2O2, 7 and 60 min, all against the one
                                shared 0-minute control.
  GSE322955 (paired-end, -s 2)  ten conditions against M9 glucose, plus ceftazidime against
                                CAMHB, its own matched rich-medium control.

Primary readout, per the pre-registration: tssB3 (PP_2624) SENSE level, as a multiple of the
sample's own median detected gene, on `pipeline/antisense_ceiling.py`'s shared scale - the -s 0
library size and the -s 0 median detected gene's RPKM, so sense + antisense adds back to all.

INDUCED requires all three of:
  1. tssB3 sense level >= 0.30 x median detected gene (group mean), and
  2. DESeq2 log2FC lower 95 % bound (log2FC - 1.96 x lfcSE) > 1, and
  3. tssB3's log2FC at or above the 99th percentile of all genes tested in that contrast.

Rules 2 and 3 exist to stop an arm that moves half the transcriptome from scoring on rule 1.

Writes results/stress_panel/{per_arm.tsv, per_sample.tsv, levels.png, PANEL.md} and de/.
Run from the repository root:  /opt/t6ss-venv/bin/python pipeline/stress_panel.py
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from scipy import stats as _st  # noqa: E402

from remaining_patterns import (counts_path, fc_read, locus_map, qc_row,  # noqa: E402
                                run_deseq, study_call, unit_tags)

CONTRASTS = Path("config/stress_panel_contrasts.tsv")
SHEETS = [Path("config/salt_timecourse_samples.tsv"), Path("config/stress_panel_samples.tsv")]
OUT = Path("results/stress_panel")

# The pre-registration's thresholds. Changing one of these invalidates the pre-registration.
LEVEL_INDUCED = 0.30          # rule 1, tssB3
LEVEL_NULL_TOP = 0.15         # top of the null band; "stayed down" means below this
LFC_LOWER_BOUND = 1.0         # rule 2
LFC_PERCENTILE = 99.0         # rule 3
LEVEL_UNIT_A = 0.20           # "unit A moves", with its own lower-bound test
LB_POISSON_TOP = 0.3377       # upper 95 % Poisson bound of GSE214391's LB control (163 reads)
MIN_SENSE_READS = 16          # rule 1 may not fire below this many sense reads on PP_2624
GENERAL_N = 4                 # GENERAL stress = this many of the 11 non_osmotic_stress arms

# Gene sets. tssM3 is deliberately NOT inside unit A (T3 read-through, T7 stack).
SETS = {
    "tssB3 (PP_2624)": (2624, 2624),
    "K3 unitB proximal (PP_2623-24)": (2623, 2624),
    "K3 unitB distal (PP_2610-22)": (2610, 2622),
    "K3 unitB all (PP_2610-24)": (2610, 2624),
    "K3 unitA (PP_2625-26)": (2625, 2626),
    "tssM3 (PP_2627)": (2627, 2627),
    "tssB2 (PP_4074)": (4074, 4074),
    "K2 unitB (PP_4074-85)": (4074, 4085),
    "K2 unitA (PP_4071-73)": (4071, 4073),
    "K1 (PP_3088-3110)": (3088, 3110),
}
PRIMARY = "tssB3 (PP_2624)"
SERIES = {"plus": "#257de0", "minus": "#f47230"}


def sheet_frame() -> pd.DataFrame:
    frames = [pd.read_csv(f, sep="\t", dtype=str) for f in SHEETS if f.exists()]
    if not frames:
        raise FileNotFoundError(f"no sample sheet found among {[str(f) for f in SHEETS]}")
    return pd.concat(frames, ignore_index=True).set_index("sample")


def ref_scale(m0: pd.DataFrame, length: pd.Series) -> tuple[pd.Series, pd.Series]:
    """(-s 0 library size, -s 0 median detected gene's RPKM) - the one scale per matrix family.

    Identical to pipeline/antisense_ceiling.py's ref_scale: the median runs over genes the
    sample detects at all, so a sample with many silent genes is not handed a small denominator.
    """
    kb = length / 1000.0
    libsize = m0.sum(axis=0)
    rpkm = m0.div(kb, axis=0).div(libsize / 1e6, axis=1)
    return libsize, rpkm.where(m0 > 0).median(axis=0)


def set_levels(counts: pd.DataFrame, length: pd.Series, tags: pd.Series,
               libsize: pd.Series, denom: pd.Series) -> pd.DataFrame:
    """Per sample, each SET's reads per kb on the shared scale."""
    kb = length / 1000.0
    rows = {}
    for name, (lo, hi) in SETS.items():
        sel = tags.between(lo, hi) & tags.notna()
        if not sel.any():
            continue
        rows[name] = counts[sel].sum(axis=0) / kb[sel].sum() / (libsize / 1e6) / denom
    return pd.DataFrame(rows)


def numeric_tags(annot: pd.DataFrame) -> pd.Series:
    """Geneid -> the integer in its old_locus_tag (PP_2624 -> 2624), NaN when it has none."""
    first = annot["old_locus_tag"].astype(str).str.split(",").str[0].str.strip()
    return pd.to_numeric(first.str.extract(r"PP_(\d{4})$", expand=False), errors="coerce")


def study_levels(st: str, call: str) -> dict:
    """{'': levels, '_Q10': levels} per sample, plus the annotation and the raw sense matrix."""
    out = {}
    annot, m0 = fc_read(counts_path(st, "0"))
    tags = numeric_tags(annot)
    length = annot["Length"].astype(float)
    sense = fc_read(counts_path(st, call))[1] if call in ("1", "2") else m0
    for suffix, q10 in (("", False), ("_Q10", True)):
        p0, ps = counts_path(st, "0", q10), counts_path(st, call, q10)
        if not ps.exists():
            continue
        if p0.exists():
            a0, b0 = fc_read(p0)
        elif q10 and call in ("1", "2"):
            # pipeline/count.sh only started writing fc_s0_Q10 for stranded studies today, so a
            # study counted before that has none and re-counting it needs a BAM that may be
            # deleted. s1_Q10 + s2_Q10 stands in. It double-counts reads over genes that overlap
            # on opposite strands, which lifts the median detected gene by 2.3-5.3 % and so
            # pushes these Q10 levels 2.6-6.3 % LOW - measured against true -s 0 -Q 10 tables.
            # The bias is in the denominator, so it is near-uniform across sets within a study.
            pa = counts_path(st, "2" if call == "1" else "1", True)
            if not pa.exists():
                continue
            a0, b1 = fc_read(ps)
            b0 = b1 + fc_read(pa)[1]
            out["_Q10_scale"] = "s1_Q10 + s2_Q10 (no fc_s0_Q10 on disk; levels ~3-6 % low)"
        else:
            continue
        bs = fc_read(ps)[1]
        libsize, denom = ref_scale(b0, a0["Length"].astype(float))
        out[suffix] = set_levels(bs, a0["Length"].astype(float), numeric_tags(a0),
                                 libsize, denom)
    return {"levels": out, "annot": annot, "sense": sense, "tags": tags, "length": length}


def deseq_for(st: str, pid: str, call: str, cond: list[str], ctrl: list[str],
              alt: str, ref: str) -> pd.DataFrame | None:
    """DESeq2 on the sense counts for one arm, cached by pipeline/remaining_patterns.run_deseq."""
    sheet = OUT / "contrasts" / f"{pid}.tsv"
    sheet.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"sample": ctrl + cond,
                  "group": [ref] * len(ctrl) + [alt] * len(cond)}
                 ).to_csv(sheet, sep="\t", index=False)
    try:
        return run_deseq(counts_path(st, call), sheet, pid, ref, alt, out=OUT)
    except Exception as e:                                   # noqa: BLE001
        print(f"  [{pid}] DESeq2 failed: {type(e).__name__}: {e}")
        return None


def gap_row(st: str, group: str) -> dict:
    """The promoter-proximal measurement from T10, for the arms the gap tables already cover."""
    f = Path("results/controls/gap/per_group.tsv")
    if not f.exists():
        return {}
    t = pd.read_csv(f, sep="\t")
    r = t[(t["study"] == st) & (t["group"] == group) & (t["cluster"] == "K3")]
    if not len(r):
        return {}
    r = r.iloc[0]
    return {"gap_minus_left": round(float(r.get("minus_left", np.nan)), 4),
            "gap_n_frag_minus": round(float(r.get("n_frag_window_minus", np.nan)), 1)}


def verdict_of(level: float, lower: float, pct: float, raw_cond: float,
               de_ok: bool = True) -> str:
    """The pre-registered rule, and only it.

    `raw_cond` is the condition group's TOTAL raw sense count on PP_2624 - summed over its
    libraries, not averaged over them, which is what the caller passes and what the
    pre-registration specifies; the pre-registration
    forbids rule 1 from firing below MIN_SENSE_READS summed over the group, because 0.30 is a
    different number of reads in every library (5.5 to 115.9 across the libraries on disk).

    A NaN fails its rule rather than passing it, which is the safe direction for a claim of
    induction - but a missing DESeq2 fit is NOT the same as a DESeq2 fit that said no, so
    `de_ok=False` returns its own verdict instead of silently downgrading to "mixed"."""
    if not de_ok:
        return "not scored (DESeq2 failed)"
    r1 = np.isfinite(level) and level >= LEVEL_INDUCED
    if r1 and np.isfinite(raw_cond) and raw_cond * 1 < MIN_SENSE_READS:
        return f"not induced (below the {MIN_SENSE_READS}-read floor)"
    r2 = np.isfinite(lower) and lower > LFC_LOWER_BOUND
    r3 = np.isfinite(pct) and pct >= LFC_PERCENTILE
    if r1 and r2 and r3:
        return "INDUCED"
    if not (r1 or r2 or r3):
        # Distinguish the three rules all saying no from rules 2-3 never having been asked.
        # DESeq2 drops tssB3 when the control group carries almost no reads on it, and then
        # only the level rule - the pre-registration's primary one - actually ran.
        if not (np.isfinite(lower) or np.isfinite(pct)):
            return "not induced (level only; log2FC not estimable)"
        return "not induced"
    passed = [n for n, ok in (("level", r1), ("lower bound", r2), ("percentile", r3)) if ok]
    return "mixed (" + ", ".join(passed) + " only)"


def outcome(pa: pd.DataFrame) -> tuple[str, list[str]]:
    """The four pre-registered outcomes, decided in code from arm_class, not by a reader.

    Returns (verdict sentence, the lines of reasoning behind it). Arms controlled by a group
    that itself scored are excluded first, as docs/T13_prereg.md fixes in advance."""
    why, met = [], pa["verdict"] == "INDUCED"
    # S17 and S19 are both an arm and a control; score them first
    tainted = set()
    for pid, controlled in (("S17", ("S11", "S12", "S16")), ("S19", ("S20",))):
        row = pa[pa["pair_id"] == pid]
        if len(row) and bool(met[row.index[0]]):
            tainted.update(controlled)
            why.append(f"{pid} itself meets the rule, so {', '.join(controlled)} are measured "
                       f"against an induced baseline and are uninterpretable.")
    # "Not all arms scored" is about missing data and must be judged on the whole table:
    # measured against `usable` it would also fire when arms were set aside as uninterpretable,
    # which is a different thing and would hide a real verdict behind "provisional".
    if (len(pa[pa["arm_class"] == "non_osmotic_stress"]) < 11
            or len(pa[pa["arm_class"] == "osmotic"]) < 3):
        why.append("NOT ALL ARMS ARE SCORED YET, so this is provisional.")
        return "provisional - not all arms scored", why
    if not tainted:
        ran = [p for p in ("S17", "S19") if len(pa[pa["pair_id"] == p])]
        why.append("control-ordering check ran and passed: "
                   + "; ".join(f"{p} is quiet at "
                               f"{pa.loc[pa['pair_id'] == p, PRIMARY + ' cond'].iloc[0]:.4f}"
                               for p in ran)
                   + ", so the arms each of them controls are interpretable.")
    usable = pa[~pa["pair_id"].isin(tainted)]
    um = usable["verdict"] == "INDUCED"
    osm = usable[usable["arm_class"] == "osmotic"]
    nos = usable[usable["arm_class"] == "non_osmotic_stress"]
    med = usable[usable["arm_class"] == "medium"]
    n_osm_met = int((osm["verdict"] == "INDUCED").sum())
    nos_met = nos.loc[nos["verdict"] == "INDUCED", "pair_id"].tolist()
    nos_quiet = nos[nos[f"{PRIMARY} cond"] < LEVEL_NULL_TOP]["pair_id"].tolist()
    why.append(f"osmotic arms meeting the rule: {n_osm_met} of {len(osm)} scored.")
    why.append(f"non-osmotic stress arms meeting the rule: {len(nos_met)} of {len(nos)} scored"
               + (f" ({', '.join(nos_met)})" if nos_met else "") + ".")
    # "below the null top" is a point estimate from two libraries. Two arms' own Poisson
    # intervals cross 0.15 (S14 to 0.1510, S16 to 0.2229), so lead with the bound that holds
    # whatever the depth: every non-osmotic arm's upper bound is below the 0.30 induction cut.
    nos_bounded = nos[nos["tssB3 level_poisson_hi"] < LEVEL_INDUCED]["pair_id"].tolist()
    why.append(f"non-osmotic stress arms whose exact Poisson 95 % upper bound is below the "
               f"{LEVEL_INDUCED} cut: {len(nos_bounded)} of {len(nos)} - these are negative "
               f"whatever their sequencing depth.")
    why.append(f"non-osmotic stress arms whose point estimate is below the {LEVEL_NULL_TOP} "
               f"null top: {len(nos_quiet)} of {len(nos)} (a point estimate at n=2; "
               f"{len(nos) - len(nos[nos['tssB3 level_poisson_hi'] < LEVEL_NULL_TOP])} of them "
               f"have an upper bound that crosses {LEVEL_NULL_TOP}).")
    if tainted:
        why.append(f"with {len(tainted)} arm(s) set aside, the GENERAL rule is judged over the "
                   f"{len(nos)} interpretable non-osmotic arms rather than all 11; "
                   f"{GENERAL_N} of them must meet it.")
        if len(nos) < GENERAL_N:
            why.append(f"fewer than {GENERAL_N} non-osmotic arms remain interpretable, so the "
                       "GENERAL outcome cannot be reached either way.")
    camhb = usable[usable["pair_id"] == "S19"]
    camhb_met = bool(len(camhb) and (camhb["verdict"] == "INDUCED").iloc[0])
    quiet4 = [p for p in ("S05", "S06", "S12", "S13", "S14", "S15")
              if p in set(nos_quiet)]
    if len(nos_met) >= GENERAL_N:
        return "GENERAL stress response", why
    if camhb_met and len(quiet4) >= 4 and not nos_met:
        return "MEDIUM / OSMOLARITY, not stress", why
    if nos_met:
        return "FALSIFIED as osmotic-specific", why
    if n_osm_met == len(osm) and len(nos_quiet) == len(nos):
        return "CONFIRMED osmotic-specific", why
    return "mixed - see the per-arm table", why


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    con = pd.read_csv(CONTRASTS, sep="\t")
    sam = sheet_frame()

    cache, srows, arows, notes = {}, [], [], []
    for st in dict.fromkeys(con["study"]):
        call = study_call(st)
        if call is None or not counts_path(st, "0").exists():
            notes.append(f"{st}: not counted yet; its arms are skipped.")
            continue
        cache[st] = study_levels(st, call)
        cache[st]["call"] = call
        lv = cache[st]["levels"]
        for s in lv.get("", pd.DataFrame()).index:
            row = {"study": st, "sample": s, "group": sam["group"].get(s), "call": f"-s {call}"}
            for name in SETS:
                if name in lv[""].columns:
                    row[name] = round(float(lv[""].loc[s, name]), 4)
                if "_Q10" in lv and name in lv["_Q10"].columns:
                    row[f"{name} Q10"] = round(float(lv["_Q10"].loc[s, name]), 4)
            if (Path("results") / st / f"qc/{s}.bowtie2.log").exists():
                row.update({k: v for k, v in qc_row(st, s).items() if k not in row})
            srows.append(row)

    ps = pd.DataFrame(srows)
    if len(ps):
        ps.to_csv(OUT / "per_sample.tsv", sep="\t", index=False)

    for _, x in con.iterrows():
        pid, st = x["pair_id"], x["study"]
        if st not in cache:
            continue
        call = cache[st]["call"]
        in_st = sam[sam["study"] == st]
        cond = list(in_st.index[in_st["group"] == x["cond_group"]])
        ctrl = list(in_st.index[in_st["group"] == x["ctrl_group"]])
        have = set(cache[st]["sense"].columns)
        miss = [s for s in cond + ctrl if s not in have]
        if not cond or not ctrl or miss:
            notes.append(f"{pid}: not counted yet"
                         + (f" ({', '.join(miss)})" if miss else " (no samples for a group)")
                         + "; skipped.")
            continue

        lv = cache[st]["levels"][""]
        row = {"pair_id": pid, "study": st, "contrast": x["contrast"],
               "arm_class": x.get("arm_class", ""), "time_matched": x.get("time_matched", ""),
               "question": x.get("question", ""), "cond_group": x["cond_group"],
               "ctrl_group": x["ctrl_group"], "n_cond": len(cond), "n_ctrl": len(ctrl),
               "call": f"-s {call}"}
        for name in SETS:
            if name not in lv.columns:
                continue
            row[f"{name} cond"] = round(float(lv.loc[cond, name].mean()), 4)
            row[f"{name} ctrl"] = round(float(lv.loc[ctrl, name].mean()), 4)
            if "_Q10" in cache[st]["levels"]:
                q = cache[st]["levels"]["_Q10"]
                if name in q.columns:
                    row[f"{name} cond Q10"] = round(float(q.loc[cond, name].mean()), 4)
                    row[f"{name} ctrl Q10"] = round(float(q.loc[ctrl, name].mean()), 4)

        # raw sense counts behind the primary readout, both arms
        lm = locus_map(cache[st]["annot"])
        gid = lm.get("PP_2624")
        if gid is not None and gid in cache[st]["sense"].index:
            row["tssB3 raw cond"] = round(float(cache[st]["sense"].loc[gid, cond].mean()), 1)
            row["tssB3 raw ctrl"] = round(float(cache[st]["sense"].loc[gid, ctrl].mean()), 1)

        # polarity index: proximal / distal, the shape of the thing
        p, d = row.get("K3 unitB proximal (PP_2623-24) cond"), \
            row.get("K3 unitB distal (PP_2610-22) cond")
        row["polarity_cond"] = round(p / d, 2) if p and d else np.nan
        p, d = row.get("K3 unitB proximal (PP_2623-24) ctrl"), \
            row.get("K3 unitB distal (PP_2610-22) ctrl")
        row["polarity_ctrl"] = round(p / d, 2) if p and d else np.nan

        de = deseq_for(st, pid, call, cond, ctrl, x["cond_group"], x["ctrl_group"])
        if de is None:
            notes.append(f"{pid}: DESeq2 failed; the arm is reported as not scored, not as "
                         f"failing the rule.")
        row["deseq2_ok"] = de is not None
        if de is not None and gid is not None and gid in de.index:
            r = de.loc[gid]
            lfc, se = float(r.get("log2FoldChange", np.nan)), float(r.get("lfcSE", np.nan))
            row["tssB3 log2FC"] = round(lfc, 3)
            row["tssB3 lfcSE"] = round(se, 3)
            row["tssB3 lfc_lower95"] = round(lfc - 1.96 * se, 3) if np.isfinite(se) else np.nan
            row["tssB3 padj"] = float(r.get("padj", np.nan))
            tested = de["log2FoldChange"].dropna()
            # With lfc NaN - DESeq2 filtered tssB3 out, which happens when the control group
            # has almost no reads on it - every `tested <= lfc` is False and the percentile
            # would come out 0.00, asserting that tssB3 ranks below every gene in the contrast.
            # It was not ranked at all. Leave it, and the margin, unmeasured.
            row["tssB3 lfc_percentile"] = round(float((tested <= lfc).mean() * 100), 2) \
                if len(tested) and np.isfinite(lfc) else np.nan
            # a 0.1-unit pass of rule 3 and a 2-unit pass are not the same evidence
            row["tssB3 lfc_margin_over_p99"] = round(
                float(lfc - np.percentile(tested, LFC_PERCENTILE)), 3) \
                if len(tested) and np.isfinite(lfc) else np.nan
            row["n_genes_at_or_above_p99"] = int((tested >= np.percentile(
                tested, LFC_PERCENTILE)).sum()) if len(tested) else 0
            row["genes_padj<0.05_%"] = round(float((de["padj"] < 0.05).sum()
                                                   / de["padj"].notna().sum() * 100), 1) \
                if de["padj"].notna().any() else np.nan
            row["genes_|lfc|>1_%"] = round(float((tested.abs() > 1).mean() * 100), 1) \
                if len(tested) else np.nan
            # unit A, with its own lower-bound test, tssM3 excluded
            ua = [lm.get(t) for t in unit_tags(2625, 2626)]
            ua = [g for g in ua if g in de.index]
            if ua:
                sub = de.loc[ua]
                row["unitA lfc_lower95_min"] = round(float(
                    (sub["log2FoldChange"] - 1.96 * sub["lfcSE"]).min()), 3)
        row.update(gap_row(st, x["cond_group"]))

        if gid is not None and gid in cache[st]["sense"].index:
            row["tssB3 raw_total cond"] = int(cache[st]["sense"].loc[gid, cond].sum())
            row["tssB3 raw_total ctrl"] = int(cache[st]["sense"].loc[gid, ctrl].sum())
        # The honest answer to "is this arm simply too shallow to see induction?": the highest
        # level its own read count is still consistent with. An arm whose upper bound sits under
        # the cut is not induced however few reads it carries; one whose upper bound crosses the
        # cut is undecided, not negative.
        nraw = row.get("tssB3 raw_total cond", np.nan)
        lvl0 = row.get(f"{PRIMARY} cond", np.nan)
        if np.isfinite(nraw) and np.isfinite(lvl0) and nraw > 0:
            row["tssB3 level_poisson_hi"] = round(
                float(lvl0 * (_st.chi2.ppf(0.975, 2 * nraw + 2) / 2) / nraw), 4)
            row["level_hi_below_cut"] = bool(row["tssB3 level_poisson_hi"] < LEVEL_INDUCED)
        lvc = lv.loc[cond, PRIMARY] if PRIMARY in lv.columns else pd.Series(dtype=float)
        row["tssB3 level_sd cond"] = round(float(lvc.std(ddof=1)), 4) if len(lvc) > 1 else np.nan
        row["tssB3 level_se cond"] = round(float(lvc.std(ddof=1) / np.sqrt(len(lvc))), 4) \
            if len(lvc) > 1 else np.nan
        row["verdict"] = verdict_of(row.get(f"{PRIMARY} cond", np.nan),
                                    row.get("tssB3 lfc_lower95", np.nan),
                                    row.get("tssB3 lfc_percentile", np.nan),
                                    row.get("tssB3 raw_total cond", np.nan),
                                    de_ok=de is not None)
        # the pre-registered reporting rule: 0.30 sits inside the LB control's own 95 % interval
        lvl = row.get(f"{PRIMARY} cond", np.nan)
        row["separable_from_LB_control"] = bool(
            np.isfinite(lvl) and lvl > LB_POISSON_TOP) if np.isfinite(lvl) else False
        ua_lvl = row.get("K3 unitA (PP_2625-26) cond", np.nan)
        row["unitA_moves"] = bool(np.isfinite(ua_lvl) and ua_lvl >= LEVEL_UNIT_A
                                  and row.get("unitA lfc_lower95_min", -np.inf)
                                  > LFC_LOWER_BOUND)
        arows.append(row)

    pa = pd.DataFrame(arows)
    if not len(pa):
        print("[T13] no arm could be scored yet (nothing counted).")
        for n in dict.fromkeys(notes):
            print("  note:", n)
        return
    pa.to_csv(OUT / "per_arm.tsv", sep="\t", index=False)

    # ---- figure: where tssB3 sits in every arm, against the pre-registered cuts
    fig, ax = plt.subplots(figsize=(9, 0.42 * len(pa) + 1.8))
    o = pa.sort_values(f"{PRIMARY} cond", ascending=True)
    y = np.arange(len(o))
    ax.barh(y, o[f"{PRIMARY} cond"], color=[SERIES["minus"] if v == "INDUCED"
                                            else ("#9aa4ad" if v == "not induced" else "#c9a227")
                                            for v in o["verdict"]], height=0.65)
    ax.barh(y, o[f"{PRIMARY} ctrl"], color="#000000", alpha=0.25, height=0.2)
    ax.axvline(LEVEL_INDUCED, color="#333", lw=1.1, ls="--")
    ax.axvline(LEVEL_NULL_TOP, color="#777", lw=0.9, ls=":")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.study}  {r.contrast}" for r in o.itertuples()], fontsize=7.5)
    ax.set_xscale("symlog", linthresh=0.05)
    ax.set_xlabel("tssB3 (PP_2624) sense level, x the sample's median detected gene\n"
                  "bar = condition, dark stripe = its matched control; "
                  f"dashed = INDUCED cut {LEVEL_INDUCED}, dotted = null-band top {LEVEL_NULL_TOP}",
                  fontsize=8)
    ax.set_title("T13: is the K3 unit B promoter osmotic-specific?", fontsize=10)
    ax.grid(axis="x", lw=0.3, alpha=0.4)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(OUT / "levels.png", dpi=160)
    plt.close(fig)

    # The arm's class comes from config/stress_panel_contrasts.tsv, never from its name: the
    # earlier version matched the substring "NaCl" and so counted CAMHB and mixed carbon -
    # which the pre-registration classifies as medium changes, not stresses - into the
    # non-osmotic stress total that decides FALSIFIED.
    call_it, why = outcome(pa)
    md = ["# T13 - is the K3 unit B promoter osmotic-specific?", "",
          "`pipeline/stress_panel.py`, applying `docs/T13_prereg.md` with no threshold changed. "
          f"{len(pa)} of {len(con)} arms scored.", "",
          f"## Outcome: **{call_it}**", ""] + [f"- {w}" for w in why] + ["",
          "## Verdict per arm", "",
          pa[["pair_id", "arm_class", "time_matched", "contrast", f"{PRIMARY} cond",
              f"{PRIMARY} ctrl", "tssB3 raw_total cond", "tssB3 lfc_lower95",
              "tssB3 lfc_percentile", "tssB3 lfc_margin_over_p99",
              "tssB3 level_poisson_hi", "separable_from_LB_control",
              "verdict"]].to_markdown(index=False), "",
          "`tssB3 level_poisson_hi` is the exact Poisson 95 % upper bound on the arm's own "
          "level, computed from its raw sense count. It separates \"not induced\" from \"too "
          f"shallow to tell\": an arm whose upper bound is below {LEVEL_INDUCED} is negative "
          "whatever its depth, while one whose bound crosses the cut is undecided and must be "
          "reported as undecided.", ""]
    md += ["",
          f"`separable_from_LB_control` is false for any level at or below {LB_POISSON_TOP}, the "
          "upper 95 % Poisson bound of GSE214391's unchallenged LB control (0.2897 on 163 "
          "reads). Such an arm may still meet the pre-registered rule; it may not be called "
          "induced on the strength of its level. `tssB3 lfc_margin_over_p99` is how far tssB3's "
          "log2FC sits above the arm's own 99th percentile - rule 3 admits about 1 % of genes "
          "in every arm by construction, so a 0.1-unit pass and a 2-unit pass are not the same "
          f"evidence. Rule 1 cannot fire below {MIN_SENSE_READS} sense reads in the condition "
          "group.", ""]
    # docs/T13_prereg.md names two things that would unmake a "unit B promoter" reading:
    # the functional cluster K1 moving too, and unit A moving across the gap. Both are in the
    # wide table, and neither was in any sentence until the verification pass asked for them.
    k1c, k1k = "K1 (PP_3088-3110) cond", "K1 (PP_3088-3110) ctrl"
    uac, uak = "K3 unitA (PP_2625-26) cond", "K3 unitA (PP_2625-26) ctrl"
    ind = pa[pa["verdict"] == "INDUCED"]
    md += ["", "## The two pre-registered ways this could fail to be a unit B promoter", "",
           "The pre-registration says of K1: *if the functional cluster moves too, this is not "
           "a K2/K3 story*; and of unit A: if it rises with unit B, the gap is not acting as a "
           "one-sided promoter. Both fire in one arm, and the split between the arms is the "
           "result, so it is stated here and not left in the wide table.", ""]
    rows = []
    for _, r in ind.iterrows():
        k1f = r[k1c] / r[k1k] if r[k1k] else float("nan")
        uaf = r[uac] / r[uak] if r[uak] else float("nan")
        rows.append({"pair_id": r["pair_id"], "contrast": r["contrast"],
                     "tssB3 cond/ctrl": round(r[PRIMARY + " cond"] / r[PRIMARY + " ctrl"], 1)
                     if r[PRIMARY + " ctrl"] else float("nan"),
                     "K1 cond": round(r[k1c], 3), "K1 ctrl": round(r[k1k], 3),
                     "K1 fold": round(k1f, 2),
                     "unitA cond": round(r[uac], 4), "unitA ctrl": round(r[uak], 4),
                     "unitA fold": round(uaf, 2),
                     "unitA_moves (pre-registered test)": bool(r.get("unitA_moves", False)),
                     "polarity_cond": r.get("polarity_cond", float("nan"))})
    md += [pd.DataFrame(rows).to_markdown(index=False), "",
           "Read down the K1 and unitA columns before reading the verdict: where they move, "
           "the arm cannot carry the promoter claim on its own, however large its tssB3 level.",
           "",
           "## What was already measured when the 0.30 cut was chosen", "",
           "The cut was taken from GSE214391's unchallenged LB control, a study outside this "
           "panel. But the libraries of the arms that score INDUCED were on disk and counted "
           "before `docs/T13_prereg.md` was written, so their rule-1 levels were not blind - "
           "the level is computed per library and does not change when other libraries are "
           "added. What was blind is every arm processed afterwards, which is all eleven "
           "non-osmotic arms, both medium arms, and the DESeq2 statistics of every arm whose "
           "control was counted later. State it this way round rather than calling the whole "
           "panel pre-registered.", ""]
    md += ["", "## Everything the pre-registration asks to be reported beside the verdict", "",
           pa.drop(columns=[c for c in pa.columns if c.endswith("Q10")]).to_markdown(index=False),
           "", "## The same levels at MAPQ >= 10", "",
           pa[["pair_id", "contrast"] + [c for c in pa.columns if c.endswith("Q10")]
              ].to_markdown(index=False), "",
           "Tables: `per_arm.tsv` (one row per arm), `per_sample.tsv` (one row per library), "
           "`de/` (DESeq2 per arm). Figure: `levels.png`.", ""]
    if notes:
        md += ["## Not scored", ""] + [f"- {n}" for n in dict.fromkeys(notes)] + [""]
    (OUT / "PANEL.md").write_text("\n".join(md))
    print(f"[T13] {len(pa)} arms scored -> {OUT}/PANEL.md")
    for n in dict.fromkeys(notes):
        print("  note:", n)


if __name__ == "__main__":
    main()

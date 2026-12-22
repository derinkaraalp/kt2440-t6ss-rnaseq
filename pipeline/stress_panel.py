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
        if not p0.exists() or not ps.exists():
            continue
        a0, b0 = fc_read(p0)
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


def verdict_of(level: float, lower: float, pct: float) -> str:
    """The pre-registered rule, and only it."""
    r1 = np.isfinite(level) and level >= LEVEL_INDUCED
    r2 = np.isfinite(lower) and lower > LFC_LOWER_BOUND
    r3 = np.isfinite(pct) and pct >= LFC_PERCENTILE
    if r1 and r2 and r3:
        return "INDUCED"
    if not (r1 or r2 or r3):
        return "not induced"
    passed = [n for n, ok in (("level", r1), ("lower bound", r2), ("percentile", r3)) if ok]
    return "mixed (" + ", ".join(passed) + " only)"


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
        if de is not None and gid is not None and gid in de.index:
            r = de.loc[gid]
            lfc, se = float(r.get("log2FoldChange", np.nan)), float(r.get("lfcSE", np.nan))
            row["tssB3 log2FC"] = round(lfc, 3)
            row["tssB3 lfcSE"] = round(se, 3)
            row["tssB3 lfc_lower95"] = round(lfc - 1.96 * se, 3) if np.isfinite(se) else np.nan
            row["tssB3 padj"] = float(r.get("padj", np.nan))
            tested = de["log2FoldChange"].dropna()
            row["tssB3 lfc_percentile"] = round(float((tested <= lfc).mean() * 100), 2) \
                if len(tested) else np.nan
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

        row["verdict"] = verdict_of(row.get(f"{PRIMARY} cond", np.nan),
                                    row.get("tssB3 lfc_lower95", np.nan),
                                    row.get("tssB3 lfc_percentile", np.nan))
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

    induced = pa[pa["verdict"] == "INDUCED"]
    osmotic = pa["contrast"].str.contains("NaCl", case=False, na=False)
    non_osmotic_induced = induced[~induced["contrast"].str.contains("NaCl", case=False, na=False)]
    md = ["# T13 - is the K3 unit B promoter osmotic-specific?", "",
          "`pipeline/stress_panel.py`, applying `docs/T13_prereg.md` with no threshold changed. "
          f"{len(pa)} of {len(con)} arms scored.", "",
          "## Verdict per arm", "",
          pa[["pair_id", "study", "contrast", f"{PRIMARY} cond", f"{PRIMARY} ctrl",
              "tssB3 raw cond", "tssB3 raw ctrl", "tssB3 lfc_lower95", "tssB3 lfc_percentile",
              "verdict"]].to_markdown(index=False), "",
          "## The pre-registered reading", "",
          f"- Osmotic arms meeting the rule: {int((osmotic & (pa['verdict'] == 'INDUCED')).sum())}"
          f" of {int(osmotic.sum())}.",
          f"- Non-osmotic stress arms meeting the rule: {len(non_osmotic_induced)}."]
    if len(non_osmotic_induced):
        md.append("  " + "; ".join(f"{r.contrast} (level {getattr(r, '_4', float('nan')):.3f})"
                                   for r in non_osmotic_induced.itertuples()))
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

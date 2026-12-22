#!/usr/bin/env python3
"""Ratio between the two divergently transcribed units of K2 and K3, unstranded vs sense only.

João (email, 2026-12-17): the two K3 units are on opposite strands, so a ratio between them has
to be built from sense reads only. His counts were made with featureCounts without strand
information (-s 0), so his version of this ratio mixes sense and antisense reads.

Each cluster has a vasI-tssA-tssM unit and a tssB...hcp...vgrG...effector unit, transcribed away
from each other across a short intergenic region. Which one sits at the lower coordinate flips
between the clusters, so they are named here by their genes, not 'upstream'/'downstream':

  K3: unit A = PP_2625-PP_2627 (vasI3, tssA3, tssM3), + strand   <- 'downstream' in João's wording
      unit B = PP_2610-PP_2624 (tssB3 ... hcp3, vgrG3, Tke5),  - strand   <- his 'upstream'
  K2: unit A = PP_4071-PP_4073 (tssM2, tssA2, vasI2), - strand   <- the lower coordinate here
      unit B = PP_4074-PP_4085 (tssB2 ... hcp2, vgrG2, Tke4),  + strand

Per sample and unit: reads (pairs for paired-end) summed over the unit's genes, divided by the
unit's total annotated length, i.e. reads per kb. The A/B ratio is taken within one sample, so
library size cancels and no size factor is needed. PSEUDO reads are added to each unit before
dividing, so a unit with no reads does not make the ratio infinite; units at or near that floor
are flagged in the output. Counts come from the pipeline's existing tables:
  unstranded = featureCounts -s 0;  sense = -s <call>;  antisense = the opposite setting.

Writes results/unit_ratio/{per_sample.tsv, per_group.tsv, SUMMARY.md, unit_ratio.png}.
Usage: unit_ratio.py        (run from the repository root)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

STUDIES = {  # study -> sample sheet (columns: sample, group, ...)
    "GSE281821": "config/GSE281821_samples.tsv",
    "GSE333645": "config/GSE333645_samples.tsv",
    "GSE149827": "results/GSE149827/samples.tsv",
    "GSE214391": "results/GSE214391/samples.tsv",
    "GSE118554": "results/GSE118554/samples.tsv",
    "GSE287362": "results/GSE287362/samples.tsv",
    # T9: the remaining-pattern studies (config/remaining_patterns_samples.tsv)
    "HNS_protein": "results/HNS_protein/samples.tsv",
    "ALE": "results/ALE/samples.tsv",
    "GSE322955": "results/GSE322955/samples.tsv",
    "GSE85475": "results/GSE85475/samples.tsv",
}
UNITS = {   # cluster -> unit -> (first old_locus_tag number, last, expected strand, label)
    "K2": {"A": (4071, 4073, "-", "tssM2-tssA2-vasI2"),
           "B": (4074, 4085, "+", "tssB2...hcp2, vgrG2, Tke4")},
    "K3": {"A": (2625, 2627, "+", "vasI3-tssA3-tssM3"),
           "B": (2610, 2624, "-", "tssB3...hcp3, vgrG3, Tke5")},
}
# condition vs control, by group name, as the sample sheets and config/tssM3_only_contrasts.tsv
# define them (GSE281821 and GSE333645 are not in that file; their reference is WT / Gluconate).
# Each entry is (study, condition group, control group) or, when the control comes from another
# study, (study, condition group, control group, control study) - ALE1 of T9 is such a contrast.
CONTRASTS = [
    ("GSE281821", "ppGpp0_mutant", "WT_KT2440tel"),
    ("GSE333645", "RBDO", "Gluconate"),
    ("GSE333645", "R3HB", "Gluconate"),
    ("GSE149827", "Evolved_glucose_M9", "WT_glucose_M9_external_reference"),
    ("GSE149827", "WT_glucose_M9_TEA_hydrogen_sulfate", "WT_glucose_M9_external_reference"),
    ("GSE214391", "Selenite_1mM_1h", "LB_control"),
    ("GSE118554", "Citrate_sole_carbon", "Glucose_sole_carbon_control"),
    ("GSE287362", "Solid_surface_M9_citrate_12h", "Liquid_M9_citrate_12h_control"),
    ("GSE287362", "Solid_surface_M9_citrate_24h", "Liquid_M9_citrate_24h_control"),
    # T9, from config/remaining_patterns_contrasts.tsv
    ("GSE85475", "NaCl_7min", "WT_control_0min"),
    ("GSE85475", "NaCl_60min", "WT_control_0min"),
    ("GSE322955", "M9_glucose_NaCl", "M9_glucose"),
    ("HNS_protein", "turA_pCAR1", "WT_noplasmid"),
    ("ALE", "galETKM_A6", "WT_glucose_M9_external_reference", "GSE149827"),
    # T10, from config/controls_contrasts.tsv. A '+' pools several groups on one side.
    ("ALE", "galETKM_A6", "galETKM_A5+galETKM_A8"),
    ("ALE", "galETKM_A5+galETKM_A6+galETKM_A8", "xylD_A1+xylD_A2+xylD_A3+xylD_A4"),
    ("ALE", "galETKM_A6", "xylD_A1+xylD_A2+xylD_A3+xylD_A4"),
]
PSEUDO = 1.0          # reads added to each unit sum before dividing
LOW_READS = 20        # a unit with fewer sense reads than this is flagged as near the floor
SERIES = {"unstranded": "#f47230", "sense": "#257de0"}   # dataviz reference palette, slots 2 and 1


def fc_table(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def unit_genes(annot: pd.DataFrame, lo: int, hi: int) -> list[str]:
    """locus_tags of the genes whose old_locus_tag is PP_<lo..hi>, in old_locus_tag order."""
    old = annot["old_locus_tag"].astype(str).str.split(",")
    out = []
    for n in range(lo, hi + 1):
        tag = f"PP_{n:04d}"
        hit = annot.index[old.map(lambda v, t=tag: t in v)]
        if len(hit):
            out.append((n, hit[0]))
    return [lt for _, lt in sorted(out)]


def main() -> None:
    out_dir = Path("results/unit_ratio")
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, notes = [], []

    for st, sheet in STUDIES.items():
        res = Path("results") / st
        if not (res / "strandedness_call.txt").exists() or not Path(sheet).exists():
            notes.append(f"{st}: not processed yet; skipped.")
            continue
        call = (res / "strandedness_call.txt").read_text().strip()
        if call not in ("1", "2"):
            notes.append(f"{st}: no stranded call (-s {call}); skipped.")
            continue
        anti = "2" if call == "1" else "1"
        lay = res / "counts/layout.txt"
        paired = lay.read_text().strip() == "PAIRED" if lay.exists() else True
        meta = pd.read_csv(sheet, sep="\t", dtype=str).set_index("sample")
        ids = list(meta.index)
        annot, c0 = fc_table(res / "counts/fc_s0.txt")
        _, cs = fc_table(res / f"counts/fc_s{call}.txt")
        _, ca = fc_table(res / f"counts/fc_s{anti}.txt")

        for cl, units in UNITS.items():
            got = {}
            for u, (lo, hi, strand, label) in units.items():
                lts = unit_genes(annot, lo, hi)
                missing = (hi - lo + 1) - len(lts)
                strands = set(annot.loc[lts, "Strand"])
                if strands != {strand}:
                    notes.append(f"{st} {cl} unit {u}: strands {sorted(strands)}, expected "
                                 f"{strand}; unit skipped.")
                    got = {}
                    break
                if missing:
                    notes.append(f"{st} {cl} unit {u}: {missing} of {hi - lo + 1} genes not in "
                                 f"the GFF; the rest are used.")
                got[u] = {"lts": lts, "kb": annot.loc[lts, "Length"].astype(float).sum() / 1000,
                          "label": label, "strand": strand}
            if not got:
                continue
            for i in ids:
                r = {"study": st, "protocol": ("paired-end" if paired else "single-end") +
                     f", -s {call}", "sample": i, "group": meta.loc[i, "group"], "cluster": cl}
                rate = {}
                for u, g in got.items():
                    se = float(cs.loc[g["lts"], i].sum())
                    an = float(ca.loc[g["lts"], i].sum())
                    un = float(c0.loc[g["lts"], i].sum())
                    r[f"{u}_sense_reads"], r[f"{u}_antisense_reads"] = int(se), int(an)
                    r[f"{u}_unstranded_reads"] = int(un)
                    r[f"{u}_antisense_%"] = round(100 * an / (se + an), 1) if se + an else np.nan
                    r[f"{u}_kb"] = round(g["kb"], 2)
                    rate[(u, "sense")] = (se + PSEUDO) / g["kb"]
                    rate[(u, "unstranded")] = (un + PSEUDO) / g["kb"]
                for k in ("unstranded", "sense"):
                    r[f"log2_ratio_{k}"] = np.log2(rate[("A", k)] / rate[("B", k)])
                r["shift"] = r["log2_ratio_sense"] - r["log2_ratio_unstranded"]
                r["near_floor"] = (r["A_sense_reads"] < LOW_READS) or (r["B_sense_reads"] < LOW_READS)
                rows.append(r)

    ps = pd.DataFrame(rows)
    ps.to_csv(out_dir / "per_sample.tsv", sep="\t", index=False, float_format="%.4g")
    agg = {"log2_ratio_unstranded": "mean", "log2_ratio_sense": "mean", "shift": "mean",
           "A_antisense_%": "mean", "B_antisense_%": "mean",
           "A_sense_reads": "mean", "B_sense_reads": "mean", "near_floor": "any"}
    pg = ps.groupby(["cluster", "study", "protocol", "group"], sort=False).agg(agg).reset_index()
    pg.to_csv(out_dir / "per_group.tsv", sep="\t", index=False, float_format="%.4g")

    # condition minus control, so the question becomes 'does the effect itself change?'
    def side(cl, st, label):
        """One side of a contrast. A '+'-joined label pools those groups at the sample level."""
        parts = label.split("+")
        sub = ps[(ps["cluster"] == cl) & (ps["study"] == st) & (ps["group"].isin(parts))]
        if sub["group"].nunique() != len(parts):
            return None
        return sub.agg(agg)

    crows = []
    for cl in UNITS:
        for entry in CONTRASTS:
            st, cond, ctrl = entry[0], entry[1], entry[2]
            ctrl_st = entry[3] if len(entry) > 3 else st
            c, r = side(cl, st, cond), side(cl, ctrl_st, ctrl)
            if c is None or r is None:
                notes.append(f"{st}: group {cond} or {ctrl_st}/{ctrl} not counted; "
                             f"contrast skipped.")
                continue
            du = c["log2_ratio_unstranded"] - r["log2_ratio_unstranded"]
            ds = c["log2_ratio_sense"] - r["log2_ratio_sense"]
            label = f"{cond} vs {ctrl}" + (f" [{ctrl_st}]" if ctrl_st != st else "")
            crows.append({"cluster": cl, "study": st, "contrast": label,
                          "delta_unstranded": du, "delta_sense": ds, "change": ds - du,
                          "sign_flip": (du > 0) != (ds > 0),
                          "near_floor": bool(c["near_floor"] or r["near_floor"]),
                          "cross_study": ctrl_st != st})
    pc = pd.DataFrame(crows)
    pc.to_csv(out_dir / "per_contrast.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- figure: one panel per cluster, a line per group from unstranded to sense.
    # Both clusters carry the same (study, group) rows in the same order, so the row labels are
    # written once, on the left; the assert keeps that true if STUDIES or UNITS change.
    frames = {cl: pg[pg["cluster"] == cl].reset_index(drop=True) for cl in UNITS}
    keys = [list(zip(d["study"], d["group"])) for d in frames.values()]
    assert all(k == keys[0] for k in keys), "clusters have different rows; label each panel"
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 0.42 * len(keys[0]) + 2.2), sharey=True)
    for ax, (cl, d) in zip(axes, frames.items()):
        y = np.arange(len(d))[::-1]
        for k, yy in zip(d.index, y):
            ax.plot([d.loc[k, "log2_ratio_unstranded"], d.loc[k, "log2_ratio_sense"]], [yy, yy],
                    color="#c8c8c8", lw=2, zorder=1, solid_capstyle="round")
            if d.loc[k, "near_floor"]:
                ax.annotate("*", (d.loc[k, "log2_ratio_sense"], yy), textcoords="offset points",
                            xytext=(7, -3), fontsize=11, color="#666666", zorder=3)
        for lab, col in SERIES.items():
            ax.scatter(d[f"log2_ratio_{lab}"], y, s=46, color=col, zorder=2,
                       edgecolor="#ffffff", linewidth=1.2, label=lab if cl == "K2" else None)
        ax.axvline(0, color="#999999", lw=1, zorder=0)
        ax.set_title(f"{cl}:  log2( unit A per kb / unit B per kb )", loc="left", fontsize=9.5,
                     color="#333333")
        ax.grid(axis="x", color="#ececec", lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(length=0, labelsize=8)
    axes[0].set_yticks(np.arange(len(keys[0]))[::-1],
                       [f"{s}  {g}" for s, g in keys[0]], fontsize=7.5)
    axes[0].legend(frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(0, 1.1), ncol=2)
    fig.suptitle("Ratio between the two divergent units, unstranded vs sense only"
                 "  (A = vasI-tssA-tssM unit; * = fewer than "
                 f"{LOW_READS} sense reads in a unit)", x=0.5, y=1.02, fontsize=10.5)
    fig.savefig(out_dir / "unit_ratio.png", dpi=150, bbox_inches="tight")

    show = pg.copy()
    for c in ("log2_ratio_unstranded", "log2_ratio_sense", "shift", "A_antisense_%",
              "B_antisense_%"):
        show[c] = show[c].round(2)
    for c in ("A_sense_reads", "B_sense_reads"):
        show[c] = show[c].round().astype(int)
    cshow = pc.copy()
    for c in ("delta_unstranded", "delta_sense", "change"):
        cshow[c] = cshow[c].round(2)
    md = ["# Ratio between the two divergent units of K2 and K3: unstranded vs sense only", "",
          "Prompted by João's reply of 2026-12-17: the two units of a cluster are on opposite "
          "strands, so a ratio between them has to be built from sense reads only. His own counts "
          "were made with featureCounts `-s 0`.", "",
          "Units are named by their genes, because which one lies at the lower coordinate flips "
          "between the clusters (João's 'downstream' group is K3 unit A):", "",
          "| cluster | unit A | strand | unit B | strand |",
          "|---|---|---|---|---|",
          f"| K3 | PP_2625-PP_2627 ({UNITS['K3']['A'][3]}) | + | PP_2610-PP_2624 "
          f"({UNITS['K3']['B'][3]}) | - |",
          f"| K2 | PP_4071-PP_4073 ({UNITS['K2']['A'][3]}) | - | PP_4074-PP_4085 "
          f"({UNITS['K2']['B'][3]}) | + |", "",
          "Value: log2 of (unit A reads per kb / unit B reads per kb), within one sample, so "
          f"library size cancels. {PSEUDO:g} read is added to each unit sum before dividing. "
          f"`near_floor` marks a group where a unit has fewer than {LOW_READS} sense reads in some "
          "sample: there the ratio is noise. Figure: `unit_ratio.png`; per sample: "
          "`per_sample.tsv`.", "",
          "## Per group", "", show.to_markdown(index=False), "",
          "## Condition minus control", "",
          "The ratio above is an absolute level; what a contrast reports is the change in it. "
          "`delta` = condition group minus control group, so a positive value means unit A rises "
          "against unit B in that condition. `change` = sense delta minus unstranded delta: how "
          "much the reported effect moves when the strand is respected.", "",
          cshow.to_markdown(index=False), "",
          f"Sign flips (the effect points the other way once sense reads are used): "
          f"{int(pc['sign_flip'].sum())} of {len(pc)} contrasts, "
          f"{int(pc.loc[pc['cluster'] == 'K3', 'sign_flip'].sum())} of them in K3. "
          f"Median |change|: {pc['change'].abs().median():.2f}; largest: "
          f"{pc['change'].abs().max():.2f}.", ""]
    if notes:
        md += ["## Notes", ""] + [f"- {n}" for n in dict.fromkeys(notes)] + [""]
    (out_dir / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Task T6: T6SS heatmap for GSE333645 (Gluconate, RBDO, R3HB x 2), in the form of João's package.

João's log2FC: log2((mean TPM cond + 1) / (mean TPM ctrl + 1)) minus the genome-median shift
(the median of that value over all genes), from unstranded counts. It is computed here twice
from the QC'd pipeline output of T4 (results/GSE333645/counts/):
  * unstranded  : featureCounts -s 0 (what an unstranded TPM table measures; João-style)
  * sense only  : featureCounts -s 2 (the library is RF, so this is the transcript's own strand)
TPM: pairs / (gene length in kb), scaled to 1e6 per sample, over all genes in the table.
Contrasts: RBDO vs Gluconate and R3HB vs Gluconate (Gluconate = reference, as in GEO).
Genes: the 59 targets of config/t6ss_targets.tsv, grouped K1 / K2 / K3 / orphan / additional.
The per-sample strand-specific BigWigs in the owner's Drive come from the same FASTQ files; the
gene-level values here are taken directly from the BAM-derived counts.

Writes results/GSE333645/t6/{t6_values.tsv, heatmap.png, SUMMARY.md}.
Usage: t6_heatmap.py      (run from the repository root)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

OUT = Path("results/GSE333645")
SAMPLES = Path("config/GSE333645_samples.tsv")
TARGETS = Path("config/t6ss_targets.tsv")
REF = "Gluconate"
LIM = 3.0                      # colour scale limit for log2FC
LOW_TPM = 5.0                  # 'barely expressed' threshold for sense TPM
# dataviz reference palette: diverging blue <-> red, neutral grey midpoint; sequential blue
DIVERGING = LinearSegmentedColormap.from_list(
    "bluered", ["#0f4a96", "#338ced", "#9dc8f7", "#efefef", "#f6a8a8", "#ec4647", "#a51f20"])
SEQ_BLUE = LinearSegmentedColormap.from_list("blues", ["#f4f8fe", "#9dc8f7", "#338ced", "#0e3d7e"])
SEQ_ORANGE = LinearSegmentedColormap.from_list("oranges", ["#fef4ee", "#f9b48c", "#f47230", "#a8410f"])


def fc_table(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def tpm(counts: pd.DataFrame, length: pd.Series) -> pd.DataFrame:
    rate = counts.div(length / 1000, axis=0)
    return rate / rate.sum() * 1e6


def joao_lfc(t: pd.DataFrame, cond: list, ctrl: list) -> pd.Series:
    raw = np.log2((t[cond].mean(axis=1) + 1) / (t[ctrl].mean(axis=1) + 1))
    return raw - raw.median()


def group_of(system: str) -> str:
    s = str(system)
    for k in ("K1", "K2", "K3"):
        if s.startswith(k):
            return k
    return "Orphan" if s.startswith("Orphan") else "Additional"


def main() -> None:
    meta = pd.read_csv(SAMPLES, sep="\t", dtype=str).set_index("sample")
    ids = list(meta.index)
    groups = list(dict.fromkeys(meta["group"]))
    alts = [g for g in groups if g != REF]
    annot, c0 = fc_table(OUT / "counts/fc_s0.txt")
    _, c2 = fc_table(OUT / "counts/fc_s2.txt")
    _, c1 = fc_table(OUT / "counts/fc_s1.txt")
    length = annot["Length"].astype(float)
    t0, t2 = tpm(c0[ids], length), tpm(c2[ids], length)
    ctrl = list(meta.index[meta["group"] == REF])

    tg = pd.read_csv(TARGETS, sep="\t", dtype={"old_locus_tag": str})
    old = annot["old_locus_tag"].astype(str).str.split(",")
    rows = []
    for _, x in tg.iterrows():
        hit = annot.index[old.map(lambda v, o=x["old_locus_tag"]: o in v)]
        r = {"group": group_of(x["system"]), "system": x["system"], "gene": x["gene"],
             "old_locus_tag": x["old_locus_tag"], "locus_tag": hit[0] if len(hit) else ""}
        if len(hit):
            lt = hit[0]
            r["biotype"] = annot.loc[lt, "gene_biotype"]
            for g in alts:
                cond = list(meta.index[meta["group"] == g])
                r[f"unstranded_{g}_vs_{REF}"] = joao_lfc(t0, cond, ctrl)[lt]
                r[f"sense_{g}_vs_{REF}"] = joao_lfc(t2, cond, ctrl)[lt]
            for g in groups:
                gi = list(meta.index[meta["group"] == g])
                r[f"sense_TPM_{g}"] = t2.loc[lt, gi].mean()
                r[f"unstranded_TPM_{g}"] = t0.loc[lt, gi].mean()
            se, an = c2.loc[lt, ids].sum(), c1.loc[lt, ids].sum()
            r["antisense_%"] = 100 * an / (se + an) if se + an else np.nan
        rows.append(r)
    v = pd.DataFrame(rows)
    v["sense_TPM_max"] = v[[f"sense_TPM_{g}" for g in groups]].max(axis=1)
    v["unstranded_TPM_max"] = v[[f"unstranded_TPM_{g}" for g in groups]].max(axis=1)
    order = ["K1", "K2", "K3", "Orphan", "Additional"]
    v["_o"] = v["group"].map(order.index)
    v = v.sort_values(["_o"], kind="stable").drop(columns="_o").reset_index(drop=True)
    out = OUT / "t6"
    out.mkdir(parents=True, exist_ok=True)
    v.to_csv(out / "t6_values.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- figure: four aligned panels, rows = genes grouped by system
    lfc_u = [f"unstranded_{g}_vs_{REF}" for g in alts]
    lfc_s = [f"sense_{g}_vs_{REF}" for g in alts]
    n = len(v)
    labels = [f"{g}  {o}" for g, o in zip(v["gene"], v["old_locus_tag"])]
    fig, axes = plt.subplots(1, 4, figsize=(9.6, 0.2 * n + 2.2),
                             gridspec_kw={"width_ratios": [2, 2, 1, 1], "wspace": 0.08})
    panels = [(axes[0], v[lfc_u].to_numpy(float), DIVERGING, (-LIM, LIM),
               "log2FC, unstranded\n(João-style TPM)", [f"{g}\nvs {REF}" for g in alts]),
              (axes[1], v[lfc_s].to_numpy(float), DIVERGING, (-LIM, LIM),
               "log2FC, sense only\n(stranded, -s 2)", [f"{g}\nvs {REF}" for g in alts]),
              (axes[2], np.log10(v[["sense_TPM_max"]].to_numpy(float) + 1), SEQ_BLUE, (0, 3),
               "sense TPM\n(max group mean)", ["log10\n(TPM+1)"]),
              (axes[3], v[["antisense_%"]].to_numpy(float), SEQ_ORANGE, (0, 100),
               "antisense\nshare", ["% of\nreads"])]
    ims = []
    for ax, data, cmap, (lo, hi), title, xt in panels:
        im = ax.imshow(np.ma.masked_invalid(data), aspect="auto", cmap=cmap, vmin=lo, vmax=hi,
                       interpolation="nearest")
        ims.append(im)
        ax.set_xticks(range(data.shape[1]), xt, fontsize=7.5)
        ax.xaxis.tick_top()
        ax.set_title(title, fontsize=9, pad=28, color="#333333")
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks(np.arange(-0.5, data.shape[1]), minor=True)
        ax.set_yticks(np.arange(-0.5, n), minor=True)
        ax.grid(which="minor", color="#ffffff", lw=1.2)        # 1-2 px surface gap between cells
        ax.tick_params(which="minor", length=0)
        ax.tick_params(which="major", length=0)
        # group separators
        for k in range(1, n):
            if v.loc[k, "group"] != v.loc[k - 1, "group"]:
                ax.axhline(k - 0.5, color="#333333", lw=1.0)
    axes[0].set_yticks(range(n), labels, fontsize=7)
    # group names to the right of the last panel
    for g in order:
        idx = v.index[v["group"] == g]
        if len(idx):
            axes[3].text(0.7, (idx.min() + idx.max()) / 2, g, ha="left", va="center",
                         fontsize=9, fontweight="bold", color="#333333", clip_on=False)
    cb = fig.colorbar(ims[0], ax=axes[:2], orientation="horizontal", fraction=0.025, pad=0.02,
                      aspect=40)
    cb.set_label(f"log2FC (genome-median-centred; clipped at ±{LIM:g})", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    cb2 = fig.colorbar(ims[2], ax=axes[2], orientation="horizontal", fraction=0.025, pad=0.02)
    cb2.ax.tick_params(labelsize=7)
    cb3 = fig.colorbar(ims[3], ax=axes[3], orientation="horizontal", fraction=0.025, pad=0.02)
    cb3.ax.tick_params(labelsize=7)
    fig.suptitle("GSE333645: T6SS genes, unstranded vs strand-aware (n = 2 per condition, descriptive)",
                 x=0.02, ha="left", fontsize=11)
    fig.savefig(out / "heatmap.png", dpi=150, bbox_inches="tight")

    # ---- summary
    diff = []
    for g in alts:
        u, s = f"unstranded_{g}_vs_{REF}", f"sense_{g}_vs_{REF}"
        d = v.dropna(subset=[u, s]).copy()
        d["contrast"] = f"{g} vs {REF}"
        d["unstranded"], d["sense"] = d[u], d[s]
        d["difference"] = d[s] - d[u]
        flag = (d["difference"].abs() > 1) | ((np.sign(d[u]) != np.sign(d[s])) &
                                               (d[[u, s]].abs().max(axis=1) > 0.5))
        diff.append(d.loc[flag, ["contrast", "group", "gene", "old_locus_tag", "unstranded",
                                 "sense", "difference", "antisense_%", "sense_TPM_max"]])
    diff = pd.concat(diff)
    anti = v[(v["sense_TPM_max"] < LOW_TPM) & (v["unstranded_TPM_max"] >= LOW_TPM)]
    show = v[["group", "gene", "old_locus_tag", *lfc_u, *lfc_s, "sense_TPM_max", "antisense_%"]]
    md = ["# T6: T6SS heatmap for GSE333645", "",
          "Figure: `heatmap.png`; values: `t6_values.tsv`; script: `pipeline/t6_heatmap.py`.", "",
          "log2FC as in João's package: log2((mean TPM cond + 1)/(mean TPM ctrl + 1)) minus the "
          "genome-median shift, reference = Gluconate. **Unstranded** = featureCounts -s 0 (what an "
          "unstranded TPM table measures); **sense only** = -s 2 (the transcript's own strand; the "
          "library is RF). n = 2 per condition: descriptive only.", "",
          f"## Genes whose sense-only log2FC differs from the unstranded one (|difference| > 1, or "
          f"opposite sign with |log2FC| > 0.5)", "",
          diff.to_markdown(index=False, floatfmt=".2f") if len(diff) else "none", "",
          f"## Genes 'expressed' only through antisense reads (sense TPM < {LOW_TPM:g} in every "
          f"condition, unstranded TPM >= {LOW_TPM:g})", "",
          anti[["group", "gene", "old_locus_tag", "unstranded_TPM_max", "sense_TPM_max",
                "antisense_%"]].to_markdown(index=False, floatfmt=".1f") if len(anti) else "none", "",
          "## All values", "", show.to_markdown(index=False, floatfmt=".2f"), "",
          "Comparison with João's heatmap: pending (his GSE333645 values or figure are not in the "
          "repository or the owner's Drive yet).", ""]
    (out / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md[:16]))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""How high can an antisense-only signal get? A level bound for the unstranded HNS library.

The coverage-shape test (pipeline/coverage_shape.py) works on tssM3 alone, because that is the
only K3 gene whose antisense has a known position. The claim T10 has to judge is about whole
units, so a second, independent handle is needed.

This one uses level rather than shape. In a stranded library the antisense counts of a gene set
can be measured directly. Doing that across every stranded sample in the repository gives the
range of levels antisense transcription alone has ever reached at K3 and K2, in units that do
not depend on library size: the set's RPKM divided by that sample's median gene RPKM. An
unstranded sample measures sense + antisense together. If its all-reads level sits above the
highest antisense-only level ever observed, antisense alone cannot account for it and a sense
component is required.

The rule is checked on the stranded samples first, where the answer is known: a sample whose
all-reads level clears the ceiling should have a sense share above zero, and the margin above
the ceiling should track the sense share.

What it does not do: prove the converse. A sample below the ceiling is not thereby antisense -
it is only not decided by this test.

Writes results/controls/ceiling/{per_sample.tsv, per_set.tsv, CEILING.md}.
Usage: /opt/t6ss-venv/bin/python pipeline/antisense_ceiling.py      (from the repository root)
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter  # noqa: E402

OUT = Path("results/controls/ceiling")
SERIES = {"sense": "#257de0", "antisense": "#f47230"}   # dataviz reference palette, slots 1 and 2
# the figure is about these two studies: the matched ALE lineages and the unstranded HNS arms
FIG_STUDIES = ["ALE", "HNS_protein"]
SETS = {                       # name -> (first PP_ number, last PP_ number, strand)
    "K3 unit A (PP_2625-2627)": (2625, 2627, "+"),
    "K3 unit B (PP_2610-2624)": (2610, 2624, "-"),
    "K2 unit A (PP_4071-4073)": (4071, 4073, "-"),
    "K2 unit B (PP_4074-4085)": (4074, 4085, "+"),
    "K1 (PP_3088-3110)": (3088, 3110, "both"),
}


def studies() -> dict:
    """study -> strandedness call, for every study that has been counted."""
    out = {}
    for f in sorted(Path("results").glob("*/strandedness_call.txt")):
        if (f.parent / "counts/fc_s0.txt").exists():
            out[f.parent.name] = f.read_text().strip()
    return out


def leak_rates(st: str, call: str) -> pd.Series:
    """Per sample, the genome-wide share of assigned reads on the wrong strand.

    A stranded protocol puts a few per cent of every transcript on the other strand, so a highly
    expressed sense locus shows an "antisense" signal that is not antisense transcription. This
    is an upper bound on that leak, since genuine antisense transcription is in it too; using it
    to correct can only lower the ceiling, which is the safe direction."""
    f = Path("results") / st / "strandedness.tsv"
    t = pd.read_csv(f, sep="\t").set_index("sample")
    return t["frac_s2" if call == "1" else "frac_s1"]


def fc(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    t = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in t.columns if c.endswith(".bam")]
    m = t[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return t, m


def rel_levels(counts: pd.DataFrame, length: pd.Series, tags: pd.Series) -> pd.DataFrame:
    """Per sample: each set's RPKM divided by the sample's median gene RPKM.

    The median is over genes the sample detects at all (count > 0), so a sample with many silent
    genes is not given an artificially low denominator."""
    kb = length / 1000.0
    rpkm = counts.div(kb, axis=0).div(counts.sum(axis=0) / 1e6, axis=1)
    denom = rpkm.where(counts > 0).median(axis=0)
    rows = {}
    for name, (lo, hi, _) in SETS.items():
        sel = tags.between(lo, hi) & tags.notna()
        if not sel.any():
            continue
        set_rpkm = counts[sel].sum(axis=0) / (kb[sel].sum() / 1.0) / (counts.sum(axis=0) / 1e6)
        rows[name] = set_rpkm / denom
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for st, call in studies().items():
        annot, m0 = fc(Path("results") / st / "counts/fc_s0.txt")
        tags = pd.to_numeric(annot["old_locus_tag"].astype(str).str.extract(r"PP_(\d{4})")[0],
                             errors="coerce")
        length = annot["Length"].astype(float)
        lev = {"all": rel_levels(m0, length, tags)}
        if call in ("1", "2"):
            anti = "2" if call == "1" else "1"
            _, ms = fc(Path("results") / st / f"counts/fc_s{call}.txt")
            _, ma = fc(Path("results") / st / f"counts/fc_s{anti}.txt")
            lev["sense"] = rel_levels(ms, length, tags)
            lev["antisense"] = rel_levels(ma, length, tags)
            # antisense with the protocol's strand leak taken out: a sense read lands on the
            # wrong strand at rate f, so it inflates the antisense count by f/(1-f) of the sense
            f = leak_rates(st, call).reindex(m0.columns)
            lev["antisense_net"] = (lev["antisense"]
                                    - lev["sense"].mul(f / (1 - f), axis=0)).clip(lower=0)
            lev["leak"] = f
            share = {}
            for name, (lo, hi, _) in SETS.items():
                sel = tags.between(lo, hi) & tags.notna()
                s, a = ms[sel].sum(axis=0), ma[sel].sum(axis=0)
                share[name] = s / (s + a).replace(0, np.nan)
            share = pd.DataFrame(share)
        else:
            share = None
        for s in m0.columns:
            for name in lev["all"].columns:
                rows.append({
                    "study": st, "call": f"-s {call}", "sample": s, "set": name,
                    "stranded": call in ("1", "2"),
                    "level_all": round(float(lev["all"].loc[s, name]), 4),
                    "level_sense": round(float(lev["sense"].loc[s, name]), 4)
                    if "sense" in lev else np.nan,
                    "level_antisense": round(float(lev["antisense"].loc[s, name]), 4)
                    if "antisense" in lev else np.nan,
                    "level_antisense_net": round(float(lev["antisense_net"].loc[s, name]), 4)
                    if "antisense_net" in lev else np.nan,
                    "strand_leak": round(float(lev["leak"][s]), 4) if "leak" in lev else np.nan,
                    "sense_share": round(float(share.loc[s, name]), 4)
                    if share is not None and pd.notna(share.loc[s, name]) else np.nan})
    ps = pd.DataFrame(rows)
    sam = {}
    for f in list(Path("config").glob("*_samples.tsv")) + list(Path("results").glob("*/samples.tsv")):
        t = pd.read_csv(f, sep="\t", dtype=str)
        if {"sample", "group"} <= set(t.columns):
            sam.update(dict(zip(t["sample"], t["group"])))
    ps["group"] = ps["sample"].map(sam)
    ps.to_csv(OUT / "per_sample.tsv", sep="\t", index=False)

    # a sample whose own leak is above a quarter cannot say what its antisense level is;
    # SRX2012748 (GSE85475) is the known bad run and is excluded from the call there too
    BAD_LEAK = 0.25
    dropped = sorted(ps.loc[ps["strand_leak"] > BAD_LEAK, "sample"].unique())
    strand = ps[ps["stranded"] & (ps["strand_leak"] <= BAD_LEAK)]
    srows = []
    for name, sub in strand.groupby("set"):
        ceil = float(sub["level_antisense"].max())
        who = sub.loc[sub["level_antisense"].idxmax()]
        srows.append({"set": name, "n_stranded_samples": len(sub),
                      "antisense_level_min": round(float(sub["level_antisense"].min()), 4),
                      "antisense_level_median": round(float(sub["level_antisense"].median()), 4),
                      "antisense_ceiling": round(ceil, 4),
                      "ceiling_from": f"{who['study']} {who['sample']}",
                      "net_ceiling": round(float(sub["level_antisense_net"].max()), 4),
                      "net_ceiling_from": "{} {}".format(
                          *sub.loc[sub["level_antisense_net"].idxmax(), ["study", "sample"]]),
                      "sense_level_max": round(float(sub["level_sense"].max()), 4)})
    pset = pd.DataFrame(srows)
    pset.to_csv(OUT / "per_set.tsv", sep="\t", index=False)

    # does the rule hold where the answer is known?
    chk = strand.merge(pset[["set", "antisense_ceiling"]], on="set")
    chk["clears_ceiling"] = chk["level_all"] > chk["antisense_ceiling"]
    val = chk.groupby("clears_ceiling")["sense_share"].agg(["count", "min", "median", "max"]).round(3)
    corr = chk.dropna(subset=["sense_share"])
    rho = corr["sense_share"].corr(np.log2(corr["level_all"] / corr["antisense_ceiling"]),
                                   method="spearman")

    uns = ps[~ps["stranded"]].merge(pset[["set", "antisense_ceiling", "net_ceiling"]], on="set")
    uns["x_ceiling"] = (uns["level_all"] / uns["antisense_ceiling"]).round(2)
    uns["x_net_ceiling"] = (uns["level_all"] / uns["net_ceiling"]).round(2)
    ug = uns.groupby(["study", "group", "set"], as_index=False).agg(
        level_all=("level_all", "mean"), antisense_ceiling=("antisense_ceiling", "first"),
        x_ceiling=("x_ceiling", "mean"), net_ceiling=("net_ceiling", "first"),
        x_net_ceiling=("x_net_ceiling", "mean"), n=("sample", "size")).round(3)

    lev = ps.pivot_table(index=["study", "group"], columns="set",
                         values="level_sense", aggfunc="mean").round(3)
    shr = ps.pivot_table(index=["study", "group"], columns="set",
                         values="sense_share", aggfunc="mean").round(3)

    md = ["# A level bound on how much of an unstranded signal can be antisense", "",
          "`pipeline/antisense_ceiling.py`. The coverage-shape test works on tssM3 only; this one "
          "works on whole units, and uses level instead of shape. For every set, each sample's "
          "RPKM over the set is divided by that sample's median gene RPKM (median over the genes "
          "it detects), so the number does not depend on library size or on sequencing depth.", "",
          "In a stranded library the antisense part can be measured on its own. The highest value "
          "it reaches anywhere in this repository is the ceiling. An unstranded sample measures "
          "sense and antisense together: above that ceiling, antisense alone is not enough.", "",
          "`antisense_ceiling` is the raw antisense level. `net_ceiling` takes the protocol's "
          "strand leak out of it: a stranded library puts a few per cent of every sense read on "
          "the other strand, so a highly expressed sense locus shows an antisense signal that is "
          "not antisense transcription. The net figure subtracts f/(1-f) of the sense level, "
          "with f the sample's own genome-wide wrong-strand share. f is an upper bound on the "
          "leak (real antisense is in it too), so the net ceiling is a lower bound.", "",
          "## The ceiling, from the stranded samples", "",
          pset.to_markdown(index=False), "",
          "## Does the rule hold where the answer is known?", "",
          "Stranded samples, split by whether their all-reads level clears their set's ceiling, "
          "against the sense share measured from the strand:", "",
          val.to_markdown(), "",
          f"Across all {len(corr)} stranded sample-set pairs, the margin above the ceiling "
          f"(log2 of level_all / ceiling) and the measured sense share correlate at Spearman "
          f"{rho:+.2f}.", ""]
    if len(ug):
        md += ["## The unstranded study, placed against it", "",
               ug.to_markdown(index=False), "",
               "`x_ceiling` above 1 means the all-reads level is higher than antisense alone has "
               "ever reached for that set, so part of it has to be sense. Below 1 the test says "
               "nothing: antisense would suffice, it does not follow that it is antisense.", ""]
    md += ["## Where each cluster actually sits, per group", "",
           "The same unit, sense reads only, as a multiple of that sample's median gene. This is "
           "a level, not a fold change: it says whether a cluster is on at all, which a log2FC "
           "cannot.", "",
           lev.dropna(how="all").to_markdown(), "",
           "And the measured sense share of the same sets:", "",
           shr.dropna(how="all").to_markdown(), "",
           "## What this does not do", "",
           "- It is an argument from the highest value observed, not a bound from first "
           "principles. A library whose antisense exceeded everything in these studies would "
           "break it.", "",
           "- `-s 0` is not exactly sense + antisense: a fragment that overlaps two genes on "
           "opposite strands is ambiguous and is dropped at `-s 0` but counted at `-s 1`/`-s 2`. "
           "Within a unit the genes are tandem, so this bites mainly at unit edges.", "",
           "- The ceiling is set by whichever stranded sample happens to be highest, so it moves "
           "when studies are added. `per_set.tsv` names the sample it came from.", "",
           f"- Samples whose own wrong-strand share is above {BAD_LEAK:.2f} are left out of the "
           f"ceiling, because their antisense level cannot be read: "
           f"{', '.join(dropped) if dropped else 'none'}.", "",
           "Tables: `per_sample.tsv`, `per_set.tsv`.", ""]
    # ---- figure: where each cluster sits, lineage by lineage
    fig_sets = ["K3 unit A (PP_2625-2627)", "K3 unit B (PP_2610-2624)",
                "K2 unit A (PP_4071-4073)", "K2 unit B (PP_4074-4085)"]
    sub = ps[ps["study"].isin(FIG_STUDIES) & ps["set"].isin(fig_sets)]
    if len(sub):
        g = sub.groupby(["study", "group", "set"], as_index=False)[
            ["level_sense", "level_antisense", "level_all"]].mean()
        groups = [(st, gr) for st in FIG_STUDIES
                  for gr in sorted(g.loc[g["study"] == st, "group"].dropna().unique())]
        fig, axes = plt.subplots(1, len(fig_sets), figsize=(14, 0.34 * len(groups) + 2.9),
                                 sharey=True)
        y = np.arange(len(groups))
        for ax, name in zip(np.atleast_1d(axes), fig_sets):
            t = g[g["set"] == name].set_index(["study", "group"])
            se = [t["level_sense"].get(k, np.nan) for k in groups]
            an = [t["level_antisense"].get(k, np.nan) for k in groups]
            al = [t["level_all"].get(k, np.nan) for k in groups]
            ax.barh(y - 0.2, se, 0.36, color=SERIES["sense"], label="sense")
            ax.barh(y + 0.2, an, 0.36, color=SERIES["antisense"], label="antisense")
            # the unstranded arms have no split: show the one number they do have
            for i, (v, s_) in enumerate(zip(al, se)):
                if np.isnan(s_) and not np.isnan(v):
                    ax.barh(y[i], v, 0.72, color="#9aa4ad")
            ceil = pset.loc[pset["set"] == name, "antisense_ceiling"]
            cv = float(ceil.iloc[0]) if len(ceil) else np.nan
            if np.isfinite(cv):
                ax.axvline(cv, color=SERIES["antisense"], lw=1, ls="--")
            ax.set_xscale("log")
            vals = [v for v in se + an + al + [cv] if np.isfinite(v) and v > 0]
            ax.set_xlim(min(vals) / 2.2, max(vals) * 1.7)
            ax.xaxis.set_major_locator(LogLocator(base=10.0))
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.tick_params(axis="x", labelsize=8)
            ax.set_title(name.split(" (")[0], fontsize=10)
            ax.grid(axis="x", lw=0.4, alpha=0.4)
            ax.set_axisbelow(True)
        np.atleast_1d(axes)[0].set_yticks(y)
        np.atleast_1d(axes)[0].set_yticklabels([f"{st} {gr}" for st, gr in groups], fontsize=8)
        np.atleast_1d(axes)[0].invert_yaxis()
        fig.legend(handles=[Patch(color=SERIES["sense"], label="sense"),
                            Patch(color=SERIES["antisense"], label="antisense"),
                            Patch(color="#9aa4ad", label="unstranded (both strands)"),
                            plt.Line2D([], [], color=SERIES["antisense"], ls="--",
                                       label="antisense-only ceiling")],
                   fontsize=8, frameon=False, ncol=4, loc="lower center",
                   bbox_to_anchor=(0.5, 0.0))
        fig.suptitle("Where each cluster sits, as a multiple of that sample's median gene "
                     "(log scale)", fontsize=10)
        fig.tight_layout(rect=(0, 0.06, 1, 0.95))
        fig.savefig(OUT / "levels.png", dpi=160)
        plt.close(fig)
        md += ["Figure: `levels.png`.", ""]

    (OUT / "CEILING.md").write_text("\n".join(md))
    print(f"[ceiling] {len(ps)} sample-set rows, {len(pset)} sets -> {OUT}/CEILING.md")
    print(pset.to_string(index=False))
    if len(ug):
        print(ug.to_string(index=False))


if __name__ == "__main__":
    main()

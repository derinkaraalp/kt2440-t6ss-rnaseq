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

All three matrices (-s 0, sense, antisense) are put on ONE scale: reads per kb over the set,
divided by the -s 0 library size and by the -s 0 median detected gene's RPKM. Dividing each
matrix by its own median gene instead would inflate the antisense level by about tenfold, since
the median gene's antisense is about a tenth of its total, and the ceiling would then not be
comparable with the all-reads level it is meant to bound. On the shared scale
level_sense + level_antisense reproduces level_all.

The ceiling is taken only over samples where the set is actually antisense-dominated
(sense share <= MAX_SENSE_FOR_CEILING). Without that, a sample in which the locus is switched on
sets the "antisense-only" ceiling with its own sense-driven leak, and the bound is inflated.

The rule is checked on the stranded samples first, where the answer is known: a sample whose
all-reads level clears the ceiling should have a sense share above zero, and the margin above
the ceiling should track the sense share.

Two things it does not do. It does not prove the converse: a sample below the ceiling is not
thereby antisense, it is only not decided. And clearing the ceiling implies only that SOME sense
is present - all = sense + antisense exceeding max(antisense) never implies that the sense part
dominates.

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
# above this measured sense share a sample is not usable as an antisense-only observation
MAX_SENSE_FOR_CEILING = 0.5
SETS = {                       # name -> (first PP_ number, last PP_ number, strand)
    "K3 unit A (PP_2625-2627)": (2625, 2627, "+"),
    "K3 unit B (PP_2610-2624)": (2610, 2624, "-"),
    "K2 unit A (PP_4071-4073)": (4071, 4073, "-"),
    "K2 unit B (PP_4074-4085)": (4074, 4085, "+"),
    "K1 (PP_3088-3110)": (3088, 3110, "both"),
    # Sub-units, added in T13. The induction at the K3 gap is promoter-proximal (polarity
    # 4.6 at 7 min), so a ceiling over the whole 15-gene unit cannot bound the one gene the
    # pre-registration tests. tssM3 is kept out of unit A for the reasons in T3 and T7.
    "tssB3 (PP_2624)": (2624, 2624, "-"),
    "K3 unit B body (PP_2610-2622)": (2610, 2622, "-"),
    "K3 unit A without tssM3 (PP_2625-2626)": (2625, 2626, "+"),
    "tssM3 (PP_2627)": (2627, 2627, "+"),
    "tssB2 (PP_4074)": (4074, 4074, "+"),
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


def ref_scale(m0: pd.DataFrame, length: pd.Series) -> tuple[pd.Series, pd.Series]:
    """The one scale every matrix of a study is put on: (-s 0 library size, -s 0 median gene RPKM).

    The median is over genes the sample detects at all (count > 0), so a sample with many silent
    genes is not given an artificially low denominator."""
    kb = length / 1000.0
    libsize = m0.sum(axis=0)
    rpkm = m0.div(kb, axis=0).div(libsize / 1e6, axis=1)
    return libsize, rpkm.where(m0 > 0).median(axis=0)


def rel_levels(counts: pd.DataFrame, length: pd.Series, tags: pd.Series,
               libsize: pd.Series, denom: pd.Series) -> pd.DataFrame:
    """Per sample: each set's reads per kb, on the shared scale of ref_scale().

    `libsize` and `denom` come from the study's -s 0 matrix for ALL of -s 0, sense and antisense,
    so the three levels are comparable and sense + antisense adds up to all."""
    kb = length / 1000.0
    rows = {}
    for name, (lo, hi, _) in SETS.items():
        sel = tags.between(lo, hi) & tags.notna()
        if not sel.any():
            continue
        set_rpkm = counts[sel].sum(axis=0) / kb[sel].sum() / (libsize / 1e6)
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
        libsize, denom = ref_scale(m0, length)
        lev = {"all": rel_levels(m0, length, tags, libsize, denom)}
        # CLAUDE.md requires a MAPQ >= 10 count beside the all-reads one, and pipeline/
        # gap_promoter.py measures coverage at Q10 while this script did not, so the two were
        # not on the same footing. The Q10 levels are built on the Q10 matrices' OWN scale
        # (their -s 0 library size and median detected gene), because the filter removes reads
        # from numerator and denominator alike.
        q10, qdir = {}, Path("results") / st / "counts"
        p0q, p1q, p2q = (qdir / "fc_s0_Q10.txt", qdir / "fc_s1_Q10.txt", qdir / "fc_s2_Q10.txt")
        m0q = a0q = None
        if p0q.exists():
            a0q, m0q = fc(p0q)
        elif p1q.exists() and p2q.exists():
            # A study counted before count.sh began writing fc_s0_Q10 has no -s 0 Q10 table, and
            # re-counting one needs the BAM, which is deleted for the finished studies. s1 + s2
            # stands in for it, and the earlier note here had the size and the SIGN of the error
            # wrong. Measured against true -s 0 -Q 10 tables built for the two studies whose
            # BAMs survive: the library size is only 0.4-1.4 % high, but what actually divides
            # every level is the median detected gene's RPKM, and that comes out 2.3-5.3 % high
            # (a read over two genes on opposite strands is counted in both, which lifts a lot
            # of genes a little). So the sense Q10 levels land 2.6-6.3 % LOW, not inflated.
            # That part is uniform across sets within a study. level_all_Q10 is not: there the
            # numerator uses the same substitute, and the per-set error ran +1.6 % to -6.2 %
            # within GSE322955, so differences between sets can move by ~8 percentage points.
            a0q, m1q = fc(p1q)
            m0q = m1q + fc(p2q)[1]
        if m0q is not None:
            tq = pd.to_numeric(a0q["old_locus_tag"].astype(str).str.extract(r"PP_(\d{4})")[0],
                               errors="coerce")
            lq = a0q["Length"].astype(float)
            libq, denq = ref_scale(m0q, lq)
            q10["all"] = rel_levels(m0q, lq, tq, libq, denq)
            if call in ("1", "2"):
                psq, paq = qdir / f"fc_s{call}_Q10.txt", \
                    qdir / f"fc_s{'2' if call == '1' else '1'}_Q10.txt"
                if psq.exists():
                    q10["sense"] = rel_levels(fc(psq)[1], lq, tq, libq, denq)
                if paq.exists():
                    q10["antisense"] = rel_levels(fc(paq)[1], lq, tq, libq, denq)
        if call in ("1", "2"):
            anti = "2" if call == "1" else "1"
            _, ms = fc(Path("results") / st / f"counts/fc_s{call}.txt")
            _, ma = fc(Path("results") / st / f"counts/fc_s{anti}.txt")
            lev["sense"] = rel_levels(ms, length, tags, libsize, denom)
            lev["antisense"] = rel_levels(ma, length, tags, libsize, denom)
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
                    if share is not None and pd.notna(share.loc[s, name]) else np.nan,
                    **{f"level_{k}_Q10": round(float(q10[k].loc[s, name]), 4)
                       for k in ("all", "sense", "antisense")
                       if k in q10 and name in q10[k].columns and s in q10[k].index}})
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
    # a ceiling meant to bound antisense ALONE cannot be read off a sample in which the set is
    # sense-transcribed: there its "antisense" is that sense signal's own leak. Take the ceiling
    # over the antisense-dominated samples only, and report what that excludes.
    ok = strand[strand["sense_share"] <= MAX_SENSE_FOR_CEILING]
    srows = []
    for name, sub in strand.groupby("set"):
        pool = ok[ok["set"] == name]
        if not len(pool):
            srows.append({"set": name, "n_stranded_samples": len(sub), "n_in_ceiling_pool": 0,
                          "antisense_level_min": np.nan, "antisense_level_median": np.nan,
                          "antisense_ceiling": np.nan, "ceiling_from": "none",
                          "net_ceiling": np.nan, "net_ceiling_from": "none",
                          "ceiling_all_stranded": round(float(sub["level_antisense"].max()), 4),
                          "sense_level_max": round(float(sub["level_sense"].max()), 4)})
            continue
        who = pool.loc[pool["level_antisense"].idxmax()]
        lv = pool["level_antisense"].sort_values(ascending=False)
        # How much of this ceiling is one library? second_highest is what the ceiling would
        # become if the top sample were dropped; n_within_10pct says whether anything is near
        # it. A ceiling with n_within_10pct == 1 rests on a single library and the next sample
        # added to the pool can move it, so every verdict that leans on it is provisional.
        srows.append({"set": name, "n_stranded_samples": len(sub), "n_in_ceiling_pool": len(pool),
                      "antisense_level_min": round(float(pool["level_antisense"].min()), 4),
                      "antisense_level_median": round(float(pool["level_antisense"].median()), 4),
                      "antisense_ceiling": round(float(pool["level_antisense"].max()), 4),
                      "ceiling_second_highest": round(float(lv.iloc[1]), 4) if len(lv) > 1
                      else np.nan,
                      "ceiling_p95": round(float(pool["level_antisense"].quantile(0.95)), 4),
                      "n_within_10pct_of_ceiling": int(
                          (pool["level_antisense"] >= 0.9 * pool["level_antisense"].max()).sum()),
                      "ceiling_from": f"{who['study']} {who['sample']}",
                      "net_ceiling": round(float(pool["level_antisense_net"].max()), 4),
                      "net_ceiling_from": "{} {}".format(
                          *pool.loc[pool["level_antisense_net"].idxmax(), ["study", "sample"]]),
                      "ceiling_all_stranded": round(float(sub["level_antisense"].max()), 4),
                      "sense_level_max": round(float(sub["level_sense"].max()), 4)})
    pset = pd.DataFrame(srows)
    pset.to_csv(OUT / "per_set.tsv", sep="\t", index=False)
    fragile = pset[(pset["n_within_10pct_of_ceiling"] == 1) & pset["antisense_ceiling"].notna()]
    for _, r in fragile.iterrows():
        print(f"  note: the ceiling for {r['set']} rests on {r['ceiling_from']} alone "
              f"({r['antisense_ceiling']}); without it the ceiling is "
              f"{r['ceiling_second_highest']}. Any verdict within that gap is provisional.")

    # does the rule hold where the answer is known?
    chk = strand.merge(pset[["set", "antisense_ceiling"]], on="set")
    chk["clears_ceiling"] = chk["level_all"] > chk["antisense_ceiling"]
    val = chk.groupby("clears_ceiling")["sense_share"].agg(["count", "min", "median", "max"]).round(3)
    # which sets do the clears come from? a rule that only ever fires at the one constitutive
    # cluster says nothing about the silent ones it is being applied to
    by_set = (chk.groupby("set")["clears_ceiling"].agg(["sum", "count"])
              .rename(columns={"sum": "clears", "count": "pairs"}))
    by_set["clears"] = by_set["clears"].astype(int)
    # sensitivity and specificity against the measured sense share
    cs = chk.dropna(subset=["sense_share"]).copy()
    cs["sense_band"] = pd.cut(cs["sense_share"], [-0.01, 0.5, 0.8, 1.01],
                              labels=["< 0.5", "0.5 - 0.8", "> 0.8"])
    band = (cs.groupby("sense_band", observed=True)["clears_ceiling"]
            .agg(["sum", "count"]).rename(columns={"sum": "clears", "count": "pairs"}))
    band["clears"] = band["clears"].astype(int)
    band["share_clearing"] = (band["clears"] / band["pairs"]).round(3)
    corr = chk.dropna(subset=["sense_share"])
    rho = corr["sense_share"].corr(np.log2(corr["level_all"] / corr["antisense_ceiling"]),
                                   method="spearman")
    # leave-one-study-out: rebuild the ceiling from the other studies, so the check is not
    # made against a bound the checked sample itself set
    loso = []
    for st_ in sorted(chk["study"].unique()):
        other = ok[ok["study"] != st_]
        c = other.groupby("set")["level_antisense"].max()
        t = chk[chk["study"] == st_].copy()
        t["loso_ceiling"] = t["set"].map(c)
        t = t.dropna(subset=["loso_ceiling"])
        loso.append(t.assign(clears_loso=t["level_all"] > t["loso_ceiling"]))
    loso = pd.concat(loso) if loso else pd.DataFrame(columns=["clears_ceiling", "clears_loso"])
    n_flip = int((loso["clears_ceiling"] != loso["clears_loso"]).sum()) if len(loso) else 0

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
          "works on whole units, and uses level instead of shape.", "",
          "**One scale for all three matrices.** For every set, each sample's reads per kb over "
          "the set are divided by that sample's `-s 0` library size and by its `-s 0` median "
          "detected gene's RPKM - the same two numbers for the `-s 0`, sense and antisense "
          "matrices alike. Dividing each matrix by its own median gene instead inflates the "
          "antisense level about tenfold (the median gene's antisense is about a tenth of its "
          "total) and makes the ceiling incomparable with the all-reads level it is supposed to "
          "bound. An earlier version of this file did exactly that; the numbers below are on the "
          "shared scale, where level_sense + level_antisense reproduces level_all.", "",
          "In a stranded library the antisense part can be measured on its own. The highest value "
          "it reaches is the ceiling. An unstranded sample measures sense and antisense together: "
          "above that ceiling, antisense alone is not enough.", "",
          f"**Which samples set the ceiling.** Only those where the set is actually "
          f"antisense-dominated (measured sense share <= {MAX_SENSE_FOR_CEILING:g}). Otherwise a "
          f"sample in which the locus is switched on sets the antisense-only ceiling with that "
          f"sense signal's own strand leak - which is what happened for K3 and K2 unit B, where "
          f"the ceiling came from ALE A6, 79-84 % sense. `ceiling_all_stranded` is the old, "
          f"unfiltered value, for comparison.", "",
          "`antisense_ceiling` is the raw antisense level. `net_ceiling` takes the protocol's "
          "strand leak out of it: a stranded library puts a few per cent of every sense read on "
          "the other strand, so a highly expressed sense locus shows an antisense signal that is "
          "not antisense transcription. The net figure subtracts f/(1-f) of the sense level, "
          "with f the sample's own genome-wide wrong-strand share; on the shared scale the two "
          "are in the same units, so the subtraction is correctly sized. f is an upper bound on "
          "the leak (real antisense is in it too), so the net ceiling is a lower bound.", "",
          "## The ceiling, from the stranded samples", "",
          pset.to_markdown(index=False), "",
          "## Does the rule hold where the answer is known?", "",
          "Stranded samples, split by whether their all-reads level clears their set's ceiling, "
          "against the sense share measured from the strand:", "",
          val.to_markdown(), "",
          f"Across all {len(corr)} stranded sample-set pairs, the margin above the ceiling "
          f"(log2 of level_all / ceiling) and the measured sense share correlate at Spearman "
          f"{rho:+.2f}.", "",
          "**Where the clears come from.** A rule that only ever fires at K1, the one cluster "
          "that is constitutively on, would say nothing about the silent clusters it is being "
          "applied to. Pairs clearing their ceiling, by set:", "",
          by_set.to_markdown(), "",
          "**How it behaves against the measured sense share.** Each stranded pair binned by its "
          "own sense share, and how often it clears:", "",
          band.to_markdown(), "",
          "The bottom band is the important one. Clearing the ceiling implies only that SOME "
          "sense is present: all = sense + antisense exceeding max(antisense) never implies that "
          "the sense part dominates, and pairs below 0.5 sense do clear. So this test can say "
          "'not antisense alone'; it cannot say 'this rise is sense'.", "",
          f"**Not circular.** Rebuilding the ceiling from the other studies each time "
          f"(leave-one-study-out) changes {n_flip} of {len(loso)} verdicts.", ""]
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
           "- Clearing the ceiling bounds the antisense explanation; it does not establish that "
           "the signal is mostly sense. See the band table above.", "",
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

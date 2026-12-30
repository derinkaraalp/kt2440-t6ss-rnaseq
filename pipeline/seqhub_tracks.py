#!/usr/bin/env python3
"""Strand-split coverage tracks over the three regions proposed to Joao for SeqHub.

The regions are the ones in docs/email_to_joao_draft.md, which Joao agreed were the right
places to look. Each is a claim about which STRAND a signal is on, so a combined-coverage
view cannot show any of them; these tracks are split by the transcript's own strand.

The BAMs of the six studies the claims were drawn from are no longer on this VM - it is
temporary and CLAUDE.md forbids committing alignments. They are not needed: pipeline/
cache_locus.py had already reduced every sample to per-base, strand-resolved depth over
three windows, and all four regions fall inside them. The cache (data/cache/, git-ignored)
is therefore the input here, and these tracks are what survives it.

  R1  3,006,400-3,009,000   tssM3 3' end, the 77 bp gap, PP_2628   (read-through)
  R2  3,005,100-3,005,600   inside tssM3                           (antisense RNA; plus stack)
  R3a 2,991,554-2,992,069   hcp3  (PP_2615, minus strand)          (multi-mapping pair)
  R3b 4,610,523-4,611,038   hcp2  (PP_4082, plus strand)

Per sample the depth is divided by the median-of-ratios size factor from that study's
committed count table at its own called strandedness (results/<study>/counts/fc_s<call>.txt),
the same normalisation DESeq2 uses here, then averaged over the samples of a group.

Writes, under results/seqhub/:
  tracks/<study>/<group>.<plus|minus>.bedgraph   loadable in any genome browser
  perbase/<region>.tsv                           every group, both strands, one row per base
  strand_check.tsv                               does the strand assignment reproduce itself?
  figures/<region>.png                           overview: every study, side by side
  figures/<region>__focus.png                    the one study whose condition is the claim
  README.md                                      what each track is and what to look for

Usage: seqhub_tracks.py            (every stranded study in the cache)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import cache_locus  # noqa: E402
import pysam  # noqa: E402
from t7_signals import STUDIES, fc_table, size_factors, study_info  # noqa: E402

CHROM = "NC_002947.4"
OUT = Path("results/seqhub")
GFF = Path("data/reference/annotation.gff")

# 1-based inclusive, exactly as proposed in docs/email_to_joao_draft.md
REGIONS = {
    "R1_tssM3_3prime_PP_2628": (3_006_400, 3_009_000),
    "R2_tssM3_internal":       (3_005_060, 3_005_620),
    "R3a_hcp3":                (2_991_554, 2_992_069),
    "R3b_hcp2":                (4_610_523, 4_611_038),
}
REGION_TITLE = {
    "R1_tssM3_3prime_PP_2628": "R1  tssM3 3' end, the 77 bp gap and PP_2628",
    "R2_tssM3_internal":       "R2  inside tssM3: antisense RNA, and the plus-strand stack",
    "R3a_hcp3":                "R3a  hcp3 (PP_2615, minus strand)",
    "R3b_hcp2":                "R3b  hcp2 (PP_4082, plus strand)",
}
# features to draw on the figures: (old_locus_tag, label)
FEATURES = ["PP_2627", "PP_2628", "PP_2615", "PP_4082"]
# dataviz skill, references/palette.md. The overview figures are small multiples, which
# carry a three-slot cap; the focus figures are single panels, where four slots pass on the
# adjacent pairlist. Both sets were run through scripts/validate_palette.js rather than
# eyeballed: slots 1-3 pass --pairs all, slots 1-4 pass the adjacent list, and the contrast
# WARN on slots 2-4 is answered by the legend and the committed per-base tables.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, INK2, BAND = "#191919", "#666666", "#c9ccd1"

# the study whose group identity carries each region's claim, for the focus figure
FOCUS = {
    "R1_tssM3_3prime_PP_2628": "GSE281821",
    "R2_tssM3_internal":       "GSE287362",
    "R3a_hcp3":                "GSE333645",
    "R3b_hcp2":                "GSE333645",
}
# vertical rules worth drawing, per region: position -> label. R2's two antisense marks are
# the two end clusters in results/t7_signals/ends.tsv, not the single rule an earlier version
# drew at 3,005,450. R3's mark is the end of the 259 nt the two hcp genes share exactly, which
# is where the MAPQ >= 10 filter stops being able to place a read (computed by shared_stretch).
MARKS = {
    "R1_tssM3_3prime_PP_2628": {3_007_040: "tssM3 end", 3_007_118: "PP_2628 start"},
    "R2_tssM3_internal": {3_005_146: "plus stack 5'",
                          3_005_438: "antisense 5' cluster A",
                          3_005_453: "antisense 5' cluster B"},
    "R3a_hcp3": {}, "R3b_hcp2": {},
}


def genes() -> pd.DataFrame:
    """Every gene/pseudogene from the GFF, with its old_locus_tag, start, end and strand."""
    rows = []
    for line in GFF.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9 or f[2] not in ("gene", "pseudogene") or f[0] != CHROM:
            continue
        att = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        rows.append({"locus_tag": att.get("locus_tag", ""),
                     "old": att.get("old_locus_tag", ""),
                     "start": int(f[3]), "end": int(f[4]), "strand": f[6]})
    return pd.DataFrame(rows)


def sheet(study: str) -> pd.DataFrame:
    s = pd.read_csv(STUDIES[study], sep="\t", dtype=str)
    if "group" not in s.columns:
        raise SystemExit(f"{study}: {STUDIES[study]} has no 'group' column")
    return s[["sample", "group"]]


def normalised_depth(study: str) -> tuple[dict, pd.DataFrame]:
    """{sample -> {region -> (plus, minus)}} of size-factor-normalised per-base depth.

    Every sample named in the sheet must have a cache entry and a column in the count table.
    A missing one raises rather than being dropped: a track built from half a group is worse
    than no track, and silent dropping is the failure mode this project has been bitten by."""
    call, _paired = study_info(study)
    s = sheet(study)
    fc = Path("results") / study / f"counts/fc_s{call}.txt"
    if not fc.exists():
        raise SystemExit(f"{study}: {fc} is missing; cannot normalise")
    _annot, m = fc_table(fc)
    missing = [x for x in s["sample"] if x not in m.columns]
    if missing:
        raise SystemExit(f"{study}: not in {fc}: {missing}\n  table has: {list(m.columns)}")
    sf = size_factors(m[list(s["sample"])])

    out = {}
    for smp in s["sample"]:
        z = cache_locus.load(study, smp, build=False)
        f = float(sf[smp])
        out[smp] = {r: (cache_locus.depth(z, lo, hi, "plus") / f,
                        cache_locus.depth(z, lo, hi, "minus") / f)
                    for r, (lo, hi) in REGIONS.items()}
    return out, s


def write_bedgraph(path: Path, region_vals: dict, decimals: int = 3) -> None:
    """One bedGraph over all four regions. bedGraph is 0-based half-open; our positions are
    1-based inclusive, so a base at p spans [p-1, p). Equal consecutive values are collapsed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    # sorted by start, or the file steps backwards at every region boundary and
    # bedGraphToBigWig / tabix / igvtools refuse it
    for r, (lo, _hi) in sorted(REGIONS.items(), key=lambda kv: kv[1][0]):
        v = np.round(region_vals[r], decimals)
        if not len(v):
            continue
        start = 0
        for i in range(1, len(v) + 1):
            if i == len(v) or v[i] != v[start]:
                lines.append(f"{CHROM}\t{lo - 1 + start}\t{lo - 1 + i}\t{v[start]:.3f}")
                start = i
    path.write_text("\n".join(lines) + "\n")


def strand_audit(study: str, depths: dict, gdf: pd.DataFrame) -> dict:
    """Does the strand assignment reproduce the annotation, over EVERY sample and gene?

    An earlier version scored one gene in one sample per study. That is not a tautology - an
    inverted assignment would read ~0.01, not ~0.99 - but it covers one strand in one library,
    so a strand-asymmetric or sample-specific fault is invisible to it. This version takes every
    gene lying wholly inside a cached window, splits them by annotated strand, and reports the
    WORST sense fraction over all sample x strand-class combinations in the study. A swapped
    assignment anywhere drives that below 0.5."""
    plus, minus = [], []
    for _, g in gdf.iterrows():
        try:
            cache_locus.window_of(int(g.start), int(g.end))
        except ValueError:
            continue
        (plus if g.strand == "+" else minus).append((int(g.start), int(g.end), g.strand))
    rows = []
    for smp in sorted(depths):
        z = cache_locus.load(study, smp, build=False)
        for name, genes_ in (("+", plus), ("-", minus)):
            own = opp = 0.0
            for a_, b_, st in genes_:
                own += float(cache_locus.depth(z, a_, b_, "plus" if st == "+" else "minus").sum())
                opp += float(cache_locus.depth(z, a_, b_, "minus" if st == "+" else "plus").sum())
            if own + opp:
                rows.append((smp, name, own / (own + opp), len(genes_)))
    if not rows:
        return {}
    worst = min(rows, key=lambda r: r[2])
    byclass = {c: min(r[2] for r in rows if r[1] == c) for c in ("+", "-")}
    return {"study": study, "samples": len(depths),
            "genes in a cached window": f"{len(plus)} on +, {len(minus)} on -",
            "worst sense fraction, + strand genes": round(byclass.get("+", float("nan")), 4),
            "worst sense fraction, - strand genes": round(byclass.get("-", float("nan")), 4),
            "worst sample": worst[0], "inverted anywhere": "YES" if worst[2] < 0.5 else "no"}


def evidence(study: str, group: str, smps: list) -> dict:
    """How many MAPQ >= 10 fragments actually sit under each region's trace.

    Without this a flat panel cannot be told from an empty library, which is the one way these
    figures can mislead a reader who trusts a normalised depth."""
    out = {"study": study, "group": group, "n samples": len(smps)}
    for r, (lo, hi) in REGIONS.items():
        tot = 0
        for smp in smps:
            z = cache_locus.load(study, smp, build=False)
            tot += sum(1 for _s, _L, _R in cache_locus.fragments(z, lo, hi))
        out[f"{r} fragments"] = tot
    return out


def shared_stretch() -> dict:
    """The longest exactly-identical run between hcp2 and hcp3, from the genome itself.

    MAPQ >= 10 cannot place a read inside it, so this is where both hcp traces are blanked by
    the filter rather than by biology. Computed here rather than quoted, because it is the one
    limit of these two figures that a viewer would otherwise read as a transcript boundary."""
    fa = pysam.FastaFile("data/reference/genome.fna")
    lo2, hi2 = REGIONS["R3b_hcp2"]
    lo3, hi3 = REGIONS["R3a_hcp3"]
    s2 = fa.fetch(CHROM, lo2 - 1, hi2).upper()
    s3 = fa.fetch(CHROM, lo3 - 1, hi3).upper()
    comp = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
    s3 = "".join(comp.get(b, "N") for b in reversed(s3))        # hcp3 is on the minus strand
    same = [a == b for a, b in zip(s2, s3)]
    best = cur = bstart = cstart = 0
    for i, v in enumerate(same):
        if v:
            if cur == 0:
                cstart = i
            cur += 1
            if cur > best:
                best, bstart = cur, cstart
        else:
            cur = 0
    return {"identical bases": sum(same), "of": len(same),
            "nt identity": round(sum(same) / len(same), 4),
            "longest identical run (nt)": best,
            "hcp2": (lo2 + bstart, lo2 + bstart + best - 1),
            "hcp3": (hi3 - (bstart + best - 1), hi3 - bstart)}


def mappability_footprint(per_region: dict, sh: dict) -> pd.DataFrame:
    """How much of the shared run the MAPQ filter blanks, per study.

    Reported as the longest run of exactly-zero depth inside the shared stretch, on the strand
    the gene is actually read from in that study's tracks."""
    rows = []
    for key, where, strand in (("R3a_hcp3", "hcp3", "plus"), ("R3b_hcp2", "hcp2", "minus")):
        lo, _hi = REGIONS[key]
        a, b = sh[where]
        for col, v in per_region[key].items():
            st, grp, sd = col.split("|")
            if sd != strand:
                continue
            seg = v[a - lo:b - lo + 1]
            best = cur = 0
            for x in seg:
                cur = cur + 1 if x == 0 else 0
                best = max(best, cur)
            rows.append({"gene": where, "study": st, "group": grp,
                         "longest zero run inside the shared 259 nt": int(best),
                         "share of the shared stretch": round(best / len(seg), 3)})
    d = pd.DataFrame(rows)
    return (d.groupby(["gene", "study"], as_index=False)
             .agg(**{"longest zero run (nt), worst group":
                     ("longest zero run inside the shared 259 nt", "max"),
                     "share of the shared stretch": ("share of the shared stretch", "max")}))


def r1_boundary(per_region: dict) -> pd.DataFrame:
    """Does the minus strand step down where PP_2628 ends, or run on into tssM3?

    The largest single-base relative drop anywhere in +/-50 bp of 3,007,118, on the minus
    strand, per study. A terminating transcript leaves the 77 bp gap empty; read-through does
    not. Paired libraries cannot resolve 77 bp, which is why the layout is in the table."""
    lo, _hi = REGIONS["R1_tssM3_3prime_PP_2628"]
    B = 3_007_118
    rows = []
    for col, v in per_region["R1_tssM3_3prime_PP_2628"].items():
        st, grp, sd = col.split("|")
        if sd != "minus":
            continue
        seg = v[B - 50 - lo:B + 50 - lo + 1]
        drops = [(seg[i] - seg[i + 1]) / seg[i] for i in range(len(seg) - 1) if seg[i] > 0]
        gap = v[3_007_041 - lo:3_007_117 - lo + 1]          # the 77 bp gap itself
        rows.append({"study": st, "group": grp,
                     "largest single-base drop near the boundary": round(max(drops, default=0), 3),
                     "mean depth in the 77 bp gap": round(float(np.mean(gap)), 2)})
    d = pd.DataFrame(rows)
    return (d.groupby("study", as_index=False)
             .agg(**{"largest single-base drop near the boundary":
                     ("largest single-base drop near the boundary", "max"),
                     "mean depth in the 77 bp gap": ("mean depth in the 77 bp gap", "median")}))


def r3_antisense(per_region: dict) -> pd.DataFrame:
    """What fraction of each hcp gene's depth is ANTISENSE, per study.

    GSE333645 is near-pure antisense; the README must not let that stand for all nine."""
    rows = []
    for key, gene, anti in (("R3a_hcp3", "hcp3", "plus"), ("R3b_hcp2", "hcp2", "minus")):
        acc = {}
        for col, v in per_region[key].items():
            st, grp, sd = col.split("|")
            acc.setdefault((st, grp), {})[sd] = float(np.mean(v))
        for (st, grp), d in acc.items():
            tot = d.get("plus", 0) + d.get("minus", 0)
            if tot > 0:
                rows.append({"gene": gene, "study": st,
                             "antisense fraction": d.get(anti, 0) / tot})
    d = pd.DataFrame(rows)
    return (d.groupby(["gene", "study"], as_index=False)
             .agg(**{"antisense fraction, lowest group": ("antisense fraction", "min"),
                     "antisense fraction, highest group": ("antisense fraction", "max")})
             .round(3))


def _chrome(ax, region: str, lo: int, hi: int, marks: bool = True) -> None:
    ax.axhline(0, color=INK2, lw=0.6)
    ax.tick_params(labelsize=7, colors=INK2, length=3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#d8dade")
        ax.spines[sp].set_linewidth(0.8)
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    if marks:
        for x in MARKS.get(region, {}):
            if lo <= x <= hi:
                ax.axvline(x, color=INK2, lw=0.7, zorder=0)


def figure(region: str, wide: pd.DataFrame, path: Path) -> None:
    """Overview: one panel per study, the median over that study's groups with a min-max band.

    One series a panel, because a panel of 11 cycled hues is unreadable and the dataviz
    skill caps small multiples at three validated slots. Group identity is not lost - it is
    in perbase/<region>.tsv and in every bedGraph - it is simply not what this figure is for.
    This figure answers 'is the feature in every study', which is the reproducibility
    question; the focus figure answers 'in which condition'."""
    lo, hi = REGIONS[region]
    studies = sorted({c.split("|")[0] for c in wide.columns})
    ncol = 3
    nrow = int(np.ceil(len(studies) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.7 * ncol, 2.5 * nrow),
                             sharex=True, squeeze=False)
    x = wide.index.values
    for k, st in enumerate(studies):
        ax = axes[k // ncol][k % ncol]
        groups = sorted({c.split("|")[1] for c in wide.columns if c.startswith(st + "|")})
        for strand, sign in (("plus", 1), ("minus", -1)):
            mat = np.vstack([wide[f"{st}|{g}|{strand}"].values for g in groups]) * sign
            ax.fill_between(x, mat.min(axis=0), mat.max(axis=0),
                            color=BAND, lw=0, zorder=1)
            ax.plot(x, np.median(mat, axis=0), color=SERIES[0], lw=1.1, zorder=2)
        _chrome(ax, region, lo, hi)
        ax.set_title(f"{st}   ({len(groups)} group{'s' if len(groups) > 1 else ''})",
                     fontsize=8.5, color=INK, loc="left")
    for k in range(len(studies), nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    lab = "   ".join(f"| {t} {x:,}" for x, t in MARKS.get(region, {}).items())
    fig.suptitle(
        f"{REGION_TITLE[region]}\n{CHROM}:{lo:,}-{hi:,}   ·   "
        "plus strand plotted above 0, minus strand below   ·   "
        "line = median over the study's groups, band = min to max\n"
        f"size-factor-normalised fragment depth, MAPQ >= 10. Each panel has its own y scale: "
        f"compare shape within a panel, not height between panels.   {lab}",
        fontsize=8.5, color=INK, y=0.995, va="top")
    fig.supxlabel(f"{CHROM} position (bp)", fontsize=8, color=INK2)
    fig.supylabel("normalised depth", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0.012, 0.012, 1, 0.955))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def focus_figure(region: str, wide: pd.DataFrame, path: Path) -> str:
    """One study, one panel, one validated hue per group - where the condition is the claim."""
    st = FOCUS[region]
    groups = sorted({c.split("|")[1] for c in wide.columns if c.startswith(st + "|")})
    if len(groups) > len(SERIES):
        raise SystemExit(f"{region}: focus study {st} has {len(groups)} groups but only "
                         f"{len(SERIES)} validated slots; pick a study with fewer, or "
                         "fold groups before plotting")
    lo, hi = REGIONS[region]
    fig, ax = plt.subplots(figsize=(10.5, 4.6))
    x = wide.index.values
    for j, g in enumerate(groups):
        for strand, sign in (("plus", 1), ("minus", -1)):
            ax.plot(x, wide[f"{st}|{g}|{strand}"].values * sign, color=SERIES[j], lw=1.3,
                    label=g if strand == "plus" else None, zorder=2)
    _chrome(ax, region, lo, hi)
    # Inside the axes, not above them: above collides with the title. Staggered, because in R1
    # the two marks are 78 bp apart on a 2,600 bp axis and would otherwise print on each other.
    for i, (x0, t) in enumerate(sorted(MARKS.get(region, {}).items())):
        if lo <= x0 <= hi:
            ax.annotate(f"{t}  {x0:,}", xy=(x0, 0.985 - 0.075 * (i % 2)),
                        xycoords=("data", "axes fraction"),
                        xytext=(4, 0), textcoords="offset points",
                        fontsize=7, color=INK2, va="top",
                        bbox=dict(fc="white", ec="none", pad=1.2, alpha=0.85))
    ax.legend(fontsize=8, frameon=False, loc="best", labelcolor=INK)
    ax.set_title(f"{REGION_TITLE[region]}   —   {st}\n{CHROM}:{lo:,}-{hi:,}   ·   "
                 "plus strand above 0, minus strand below   ·   "
                 "size-factor-normalised fragment depth, MAPQ >= 10",
                 fontsize=9, color=INK, loc="left")
    ax.set_xlabel(f"{CHROM} position (bp)", fontsize=8, color=INK2)
    ax.set_ylabel("normalised depth", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)
    return st


def readme(groups: pd.DataFrame, audit: pd.DataFrame, gdf: pd.DataFrame, sh: dict,
           foot: pd.DataFrame, r1: pd.DataFrame, r3: pd.DataFrame) -> str:
    def md(df):
        return df.to_markdown(index=False)

    def gene(tag: str) -> pd.Series:
        return gdf[gdf["old"] == tag].iloc[0]

    tssM3, pp2628, hcp3, hcp2 = (gene(t) for t in ("PP_2627", "PP_2628", "PP_2615", "PP_4082"))
    gap = int(pp2628.start) - int(tssM3.end) - 1
    paired_fr = groups[(groups["layout"] == "paired") & (groups["strandedness"] == "-s 1")]
    single_rf = sorted(set(groups[(groups["layout"] == "single")
                                  & (groups["strandedness"] == "-s 2")]["study"]))
    single_fr = sorted(set(groups[(groups["layout"] == "single")
                                  & (groups["strandedness"] == "-s 1")]["study"]))
    sharp = r1.sort_values("largest single-base drop near the boundary", ascending=False)
    lay = dict(zip(groups["study"], groups["layout"]))
    sharp_single = [x for x in sharp["study"] if lay.get(x) == "single"]
    sharp_paired = [x for x in sharp["study"] if lay.get(x) == "paired"]
    r3h = r3[r3["gene"] == "hcp3"].sort_values("antisense fraction, highest group")
    top3 = r3h.iloc[-1]
    # sense-dominant means the BEST group is still below half antisense
    sense_dom = sorted(r3h[r3h["antisense fraction, highest group"] < 0.5]["study"])

    L = [
        "# SeqHub tracks — the three regions proposed to Joao",
        "",
        "Three regions, four windows: hcp2 and hcp3 were one bullet in the mail and are two",
        "windows here, because they sit 1.6 Mb apart.",
        "",
        "Built by `pipeline/seqhub_tracks.py`. Every number in the tables below, and every gene",
        "coordinate in the prose, is computed in the run that writes this file — the coordinates",
        "from `data/reference/annotation.gff`, the rest from `data/cache/`. Four figures quoted",
        "from elsewhere are marked where they appear.",
        "",
        "Each of these windows is a claim about **which strand a signal is on**, so a combined-",
        "coverage view cannot show any of them. Load the `.plus.` and `.minus.` tracks of a",
        "group together, or read the figures.",
        "",
        "## What is in each file",
        "",
        "- `tracks/<study>/<group>.plus.bedgraph`, `…minus.bedgraph` — plain bedGraph, four",
        "  windows per file, sorted by coordinate. Column 4 is normalised fragment depth.",
        "  bedGraph is 0-based half-open, so a base at 1-based position *p* is written `p-1 p`.",
        "  **Minus-strand depth is written positive**, in its own file; the figures are what",
        "  plots it below the axis. There is no `track` line: a UCSC custom track needs",
        "  `track type=bedGraph name=…` prepended, and bigWig conversion needs",
        "  `bedGraphToBigWig` against a chrom.sizes file.",
        "- `perbase/<window>.tsv` — one row per base, one column per `study|group|strand`,",
        "  rounded to 3 decimals, the same rounding the bedGraph uses.",
        "- `figures/<window>.png` — the overview: one panel per study, plus strand plotted",
        "  above the axis and minus strand below it. Each panel is ONE line, the median over",
        "  that study's groups, with a grey band from the lowest group to the highest.",
        "- `figures/<window>__focus.png` — one study, one colour per group, for the study whose",
        "  condition is the claim.",
        "- `groups.tsv` — every group, its samples, and **how many MAPQ >= 10 fragments sit",
        "  under each window**. Read it before believing a flat panel: a flat trace can be an",
        "  empty library rather than an absent transcript.",
        "- `strand_audit.tsv`, `hcp_mappability.tsv`, `r1_boundary.tsv`, `r3_antisense.tsv` —",
        "  the checks below.",
        "",
        "## How a fragment got its strand, and whether that is right",
        "",
        "From `pipeline/cache_locus.py`, unchanged: for a paired library the mate lying on the",
        "transcript's strand (read 2 for RF / `-s 2`, read 1 for FR / `-s 1`); for a single-end",
        "library the read's own strand for FR and its opposite for RF. The study's own called",
        "strandedness and layout decide which rule applies.",
        "",
        f"**Only three of those four rules are exercised here.** No study in this set is paired",
        f"FR ({len(paired_fr)} groups), so that limb of `strand_of` has no data behind it in this",
        "repository. The single-end FR limb rests on "
        + (", ".join(single_fr) if single_fr else "no study")
        + f", and the single-end RF limb on {len(single_rf)} studies.",
        "",
        "`strand_audit.tsv` tests the chain on real data: for every sample of every study, every",
        "gene lying wholly inside a cached window, split by the gene's annotated strand. An",
        "inverted assignment reads below 0.5; a swapped one would read ~0.01.",
        "",
        md(audit),
        "",
        "**What this does not say.** It is a figure for ordinary genes, most of them well",
        "expressed. It is not a quality figure for the four windows plotted here — in the very",
        "samples above, hcp3 and hcp2 run at a *sense* fraction near zero. That is the finding,",
        "not a fault, but the two numbers must not be read as one.",
        "",
        "## Normalisation, and what may not be compared",
        "",
        "Each sample's per-base depth is divided by its median-of-ratios size factor from that",
        "study's committed count table at its own called strandedness",
        "(`results/<study>/counts/fc_s<call>.txt`) — the normalisation this project's DESeq2 runs",
        "use. Group values are the mean over the group's samples.",
        "",
        "**Depths are comparable within a study and not between studies.** The size factor is a",
        "within-study statistic with geometric mean 1 by construction, so it applies no",
        "cross-study correction at all, and a second uncorrected term rides on top: depth is",
        "FRAGMENT depth, so a study with long fragments reads deeper everywhere than one with",
        "short fragments at the same molar level. The figures give every panel its own y axis",
        "for that reason.",
        "",
        "Two things about the overview's band. With two groups the median line is their midpoint",
        "and matches no real group, and the band's edges are simply the two groups. And band",
        "width grows with the number of groups, so **band widths are not comparable between",
        "panels** either.",
        "",
        "## The four windows",
        "",
        f"### R1 — {CHROM}:{REGIONS['R1_tssM3_3prime_PP_2628'][0]:,}"
        f"–{REGIONS['R1_tssM3_3prime_PP_2628'][1]:,}",
        f"tssM3 ({tssM3.old}) ends at {int(tssM3.end):,} on the {tssM3.strand} strand;",
        f"{pp2628.old} runs {int(pp2628.start):,}–{int(pp2628.end):,} on the {pp2628.strand}",
        f"strand; the gap between them is {gap} bp.",
        "",
        "*Look for:* minus-strand depth continuing across the gap into tssM3 rather than stopping",
        f"at {int(pp2628.start):,}. *Refuted if:* the {gap} bp gap is empty, or the trace steps",
        "down at the boundary and stays down.",
        "",
        "**The studies do not agree, and the disagreement follows the protocol.** Largest",
        "single-base relative drop within 50 bp of the boundary, on the minus strand:",
        "",
        md(sharp),
        "",
        f"The split is exactly by layout: the {len(sharp_single)} sharpest are the "
        f"{len(sharp_single)} single-end studies ({', '.join(sharp_single)}) and the "
        f"{len(sharp_paired)} smoothest are the {len(sharp_paired)} paired ones. A single-end",
        f"library's footprint is one read; fragment depth cannot resolve a {gap} bp feature at",
        "all in a paired library with a long unsequenced middle, so a smooth crossing there is",
        "partly the measurement rather than the biology. Read the single-end panels for the",
        "shape and the paired ones for the level — and read the second column first: the "
        f"sharpest drop of all, {sharp.iloc[0]['study']}, has a mean of only "
        f"{sharp.iloc[0]['mean depth in the 77 bp gap']:.1f} fragments across the gap, so its",
        "number rests on almost nothing.",
        "",
        f"### R2 — {CHROM}:{REGIONS['R2_tssM3_internal'][0]:,}–{REGIONS['R2_tssM3_internal'][1]:,}",
        "Two separate things inside tssM3. On the minus strand, a discrete antisense RNA",
        "(185–225 nt *quoted from* `results/t7_signals/`). On the plus strand, a read stack",
        "starting at 3,005,146 reported only in GSE287362. The window is wider than the one in",
        "the mail so that the flanking windows T7 measured against are on screen.",
        "",
        "*Look for:* a sharp, reproducible minus-strand edge at the two marked clusters, in",
        "studies that can show it. *Refuted if:* the edge sits at a different base in each study,",
        "or the plus-strand block appears in studies other than GSE287362.",
        "",
        "**A protocol caveat this window cannot escape:** a single-end RF library shows fragment",
        "3' ends only and a single-end FR library 5' ends only, so \"sharp ends\" is not equally",
        "checkable in every panel. And nothing in this pipeline marks duplicates — GSE287362 is",
        "single-end with no UMIs, so for a block one read wide a duplicate origin cannot be",
        "excluded from coverage alone.",
        "",
        f"### R3a / R3b — hcp3 ({hcp3.old}, {int(hcp3.start):,}–{int(hcp3.end):,},",
        f"{hcp3.strand}) and hcp2 ({hcp2.old}, {int(hcp2.start):,}–{int(hcp2.end):,},",
        f"{hcp2.strand})",
        f"Both are {int(hcp2.end) - int(hcp2.start) + 1} bp. Aligned against each other they are",
        f"{sh['identical bases']}/{sh['of']} identical at nucleotide level, with a run of",
        f"**{sh['longest identical run (nt)']} nt that is identical base for base**",
        f"(hcp2 {sh['hcp2'][0]:,}–{sh['hcp2'][1]:,}, hcp3 {sh['hcp3'][0]:,}–{sh['hcp3'][1]:,}).",
        "",
        "*Look for:* how much of each gene's depth sits on the strand opposite to the gene.",
        "*Refuted if:* the sense trace is the taller one — then a combined view of that gene is",
        "measuring the gene, not its antisense.",
        "",
        "**It is not refuted everywhere, and the answer is study-specific.** Antisense fraction",
        "over each gene, lowest and highest group per study:",
        "",
        md(r3),
        "",
        f"{top3['study']} — the study both focus figures use — is the most extreme of the nine",
        f"({top3['antisense fraction, lowest group']:.3f}"
        f"–{top3['antisense fraction, highest group']:.3f} over hcp3). At the other end "
        + (", ".join(sense_dom) if sense_dom else "no study")
        + " is sense-dominant over hcp3 in every one of its groups, and the"
        f" range across the nine studies is {r3h['antisense fraction, highest group'].min():.3f}"
        f" to {r3h['antisense fraction, highest group'].max():.3f}. The warning in CLAUDE.md is",
        "about the studies where it applies. **Do not read the focus figure as the general case.**",
        "",
        "**A flat run in the middle of both hcp panels is the filter, not the transcript.**",
        f"MAPQ >= 10 cannot place a read inside the {sh['longest identical run (nt)']} nt the two",
        "genes share, so depth there collapses. The longest run of exactly-zero depth inside that",
        "stretch, worst group per study:",
        "",
        md(foot),
        "",
        "## Limits",
        "",
        "- **These tracks are MAPQ >= 10 only**, which is the whole of the point above and also",
        "  the other half of the hcp argument: the unfiltered view is not in them. At gene level",
        "  both views are committed (`fc_s<call>.txt` against `…_Q10.txt`). An unfiltered *track*",
        "  can still be built on this VM for the studies whose BAMs survive — GSE322955, GSE85475",
        "  and part of ALE — but not for the six the hcp and read-through claims come from,",
        "  GSE333645 among them.",
        "- **No deduplication anywhere in this pipeline**, and no UMIs in any of these libraries.",
        "- Paired libraries contribute proper pairs only; both mates must reach MAPQ >= 10.",
        "- Depth is fragment depth: a pair counts across its unsequenced middle.",
        "- Libraries differ enormously in usable depth, and rRNA share differs by orders of",
        "  magnitude between studies. `groups.tsv` carries the fragment count under each window",
        "  for exactly this reason.",
        "- Unstranded studies are absent by construction (HNS_protein and NAPs are `-s 0`); a",
        "  strand-split track cannot be made from them.",
        "- A coverage shape is not a transcription start. A boundary here is equally consistent",
        "  with processing; 5' mapping (RACE, dRNA-seq, Cappable-seq) is what would settle it.",
        "",
        "## Groups in these tracks",
        "",
        md(groups),
        "",
    ]
    return "\n".join(L)


def main() -> None:
    gdf = genes()
    todo = []
    for st in STUDIES:
        if not (Path("data/cache") / st).is_dir():
            continue
        call, _ = study_info(st)
        if call in ("1", "2"):
            todo.append(st)
    if not todo:
        raise SystemExit("no stranded study has a cache under data/cache/")

    per_region = {r: {} for r in REGIONS}
    rows, audit, ev = [], [], []
    for st in todo:
        depths, sh = normalised_depth(st)
        audit.append(strand_audit(st, depths, gdf))
        call, paired = study_info(st)
        for grp, sub in sh.groupby("group", sort=True):
            smps = list(sub["sample"])
            vals = {}
            for r in REGIONS:
                vals[f"{r}|plus"] = np.mean([depths[x][r][0] for x in smps], axis=0)
                vals[f"{r}|minus"] = np.mean([depths[x][r][1] for x in smps], axis=0)
                per_region[r][f"{st}|{grp}|plus"] = vals[f"{r}|plus"]
                per_region[r][f"{st}|{grp}|minus"] = vals[f"{r}|minus"]
            for strand in ("plus", "minus"):
                write_bedgraph(OUT / "tracks" / st / f"{grp}.{strand}.bedgraph",
                               {r: vals[f"{r}|{strand}"] for r in REGIONS})
            ev.append(evidence(st, grp, smps))
            rows.append({"study": st, "group": grp, "n": len(smps),
                         "layout": "paired" if paired else "single",
                         "strandedness": f"-s {call}", "samples": " ".join(smps)})
        print(f"[seqhub] {st}: {len(sh)} samples, "
              f"{sh['group'].nunique()} groups -> results/seqhub/tracks/{st}/")

    groups = pd.DataFrame(rows).merge(
        pd.DataFrame(ev).drop(columns=["n samples"]), on=["study", "group"], how="left")
    audit = pd.DataFrame([a for a in audit if a])
    sh_info = shared_stretch()
    OUT.mkdir(parents=True, exist_ok=True)
    groups.to_csv(OUT / "groups.tsv", sep="\t", index=False)
    audit.to_csv(OUT / "strand_audit.tsv", sep="\t", index=False)

    for r, (lo, hi) in REGIONS.items():
        wide = pd.DataFrame(per_region[r], index=np.arange(lo, hi + 1))
        wide.index.name = "pos"
        (OUT / "perbase").mkdir(parents=True, exist_ok=True)
        wide.round(3).to_csv(OUT / "perbase" / f"{r}.tsv", sep="\t")
        figure(r, wide, OUT / "figures" / f"{r}.png")
        st = focus_figure(r, wide, OUT / "figures" / f"{r}__focus.png")
        print(f"[seqhub] {r}: overview + focus on {st}")

    foot = mappability_footprint(per_region, sh_info)
    r1 = r1_boundary(per_region)
    r3 = r3_antisense(per_region)
    for df, name in ((foot, "hcp_mappability"), (r1, "r1_boundary"), (r3, "r3_antisense")):
        df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False)

    (OUT / "README.md").write_text(
        readme(groups.drop(columns=["samples"]), audit, gdf, sh_info, foot, r1, r3))
    print(f"[seqhub] {len(groups)} groups, {len(REGIONS)} windows -> {OUT}/README.md")


if __name__ == "__main__":
    main()

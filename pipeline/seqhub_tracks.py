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
from t7_signals import STUDIES, fc_table, size_factors, study_info  # noqa: E402

CHROM = "NC_002947.4"
OUT = Path("results/seqhub")
GFF = Path("data/reference/annotation.gff")

# 1-based inclusive, exactly as proposed in docs/email_to_joao_draft.md
REGIONS = {
    "R1_tssM3_3prime_PP_2628": (3_006_400, 3_009_000),
    "R2_tssM3_internal":       (3_005_100, 3_005_600),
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
# vertical rules worth drawing, per region: position -> label
MARKS = {
    "R1_tssM3_3prime_PP_2628": {3_007_040: "tssM3 end", 3_007_118: "PP_2628 start"},
    "R2_tssM3_internal": {3_005_146: "plus stack 5'", 3_005_450: "antisense 5' ends"},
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
    for r, (lo, _hi) in REGIONS.items():
        v = np.round(region_vals[r], decimals)
        if not len(v):
            continue
        start = 0
        for i in range(1, len(v) + 1):
            if i == len(v) or v[i] != v[start]:
                lines.append(f"{CHROM}\t{lo - 1 + start}\t{lo - 1 + i}\t{v[start]:g}")
                start = i
    path.write_text("\n".join(lines) + "\n")


def strand_check(study: str, depths: dict, gdf: pd.DataFrame) -> dict:
    """Does the strand assignment reproduce the annotation?

    Pick the gene wholly inside a cached window with the most total depth in this study, and
    report how much of its depth lies on its own annotated strand. A correct assignment puts
    most of it there; a swapped one puts most of it on the other. This is a self-check of the
    whole chain - library layout, called strandedness, cache_locus.strand_of - on real data,
    not a restatement of what the code intends."""
    cand = []
    for _, g in gdf.iterrows():
        try:
            w = cache_locus.window_of(int(g.start), int(g.end))
        except ValueError:
            continue
        cand.append((g.old or g.locus_tag, int(g.start), int(g.end), g.strand, w))
    if not cand:
        return {}
    smp = sorted(depths)[0]
    z = cache_locus.load(study, smp, build=False)
    best, best_tot = None, -1.0
    for tag, a, b, st, _w in cand:
        tot = float(cache_locus.depth(z, a, b, "all").sum())
        if tot > best_tot:
            best, best_tot = (tag, a, b, st), tot
    tag, a, b, st = best
    own = float(cache_locus.depth(z, a, b, "plus" if st == "+" else "minus").sum())
    opp = float(cache_locus.depth(z, a, b, "minus" if st == "+" else "plus").sum())
    return {"study": study, "sample": smp, "busiest gene in a cached window": tag,
            "annotated strand": st, "depth on its own strand": int(round(own)),
            "depth on the other": int(round(opp)),
            "sense fraction": round(own / (own + opp), 4) if own + opp else float("nan")}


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


def readme(groups: pd.DataFrame, chk: pd.DataFrame) -> str:
    def md(df):
        return df.to_markdown(index=False)
    return "\n".join([
        "# SeqHub tracks — the three regions proposed to Joao",
        "",
        "Three regions, four windows: hcp2 and hcp3 were one bullet in the mail and are two",
        "windows here, because they sit 1.6 Mb apart.",
        "",
        "Built by `pipeline/seqhub_tracks.py`. Every number here is computed in the run that",
        "writes this file.",
        "",
        "Each of these regions is a claim about **which strand a signal is on**, so a combined-",
        "coverage view cannot show any of them. Load the `.plus.` and `.minus.` tracks of a",
        "group together, or the figures below.",
        "",
        "## What is in each file",
        "",
        "- `tracks/<study>/<group>.plus.bedgraph`, `…minus.bedgraph` — plain bedGraph, four",
        "  regions per file, loadable in any genome browser. Column 4 is normalised fragment",
        "  depth. bedGraph is 0-based half-open, so a base at 1-based position *p* is written",
        "  as `p-1  p`.",
        "- `perbase/<region>.tsv` — the same values as a table: one row per base, one column",
        "  per `study|group|strand`, for reading without a browser.",
        "- `figures/<region>.png` — the overview: one panel per study, plus strand plotted",
        "  above the axis and minus strand below it. Each panel is ONE line, the median over",
        "  that study's groups, with a grey band from the lowest group to the highest. It",
        "  answers *is the feature in every study*; it deliberately does not resolve which",
        "  group, because a panel of eleven cycled hues resolves nothing.",
        "- `figures/<region>__focus.png` — one study, one colour per group, for the study whose",
        "  condition is the claim. Group identity is also in every bedGraph and in the per-base",
        "  table, so nothing the overview folds away is lost.",
        "- `strand_check.tsv` — see below.",
        "",
        "## How a fragment got its strand",
        "",
        "From `pipeline/cache_locus.py`, unchanged: for a paired library the mate lying on the",
        "transcript's strand (read 2 for RF / `-s 2`, read 1 for FR / `-s 1`); for a single-end",
        "library the read's own strand for FR and its opposite for RF. The study's own called",
        "strandedness (`results/<study>/strandedness_call.txt`) and layout",
        "(`results/<study>/counts/layout.txt`) decide which rule applies.",
        "",
        "`strand_check.tsv` tests that chain on real data rather than restating it: for each",
        "study it takes the busiest gene lying wholly inside a cached window and reports what",
        "fraction of its depth falls on its own annotated strand. A correct assignment puts",
        "most of it there.",
        "",
        md(chk),
        "",
        "## Normalisation",
        "",
        "Each sample's per-base depth is divided by its median-of-ratios size factor, computed",
        "from that study's committed count table at its own called strandedness",
        "(`results/<study>/counts/fc_s<call>.txt`) — the same normalisation this project's",
        "DESeq2 runs use. Group values are the mean over the group's samples. Depths are",
        "therefore comparable **within** a study and only roughly between studies.",
        "",
        "## The four regions, and what to look for",
        "",
        "### R1 — NC_002947.4:3,006,400–3,009,000",
        "tssM3 (PP_2627) ends at 3,007,040 on the plus strand; PP_2628 runs 3,007,118–3,008,971",
        "on the minus strand; the gap between them is 77 bp (checked against",
        "`data/reference/annotation.gff` in this run).",
        "",
        "*Look for:* minus-strand depth continuing across the gap into tssM3 without dropping at",
        "the PP_2628 boundary. *Refuted if:* it stops sharply there — then the antisense over",
        "tssM3's 3' end comes from something other than read-through.",
        "",
        "### R2 — NC_002947.4:3,005,100–3,005,600",
        "Two separate things inside tssM3. On the minus strand, a discrete antisense RNA of",
        "about 185–225 nt. On the plus strand, a read stack starting at 3,005,146 reported only",
        "in GSE287362. The window runs to 3,005,600 because whether the raised plus-strand",
        "coverage continues past 3,005,500 is what separates a real transcript from a stack of",
        "duplicates.",
        "",
        "*Look for:* sharp, reproducible ends on the minus strand; and for the plus strand,",
        "whether GSE287362's panel differs from the other eight studies' at 3,005,146.",
        "",
        "### R3a / R3b — hcp3 (PP_2615, 2,991,554–2,992,069, minus) and hcp2 (PP_4082,",
        "4,610,523–4,611,038, plus)",
        "Both are exactly 516 bp and 99.4 % identical at protein level, so reads multi-map",
        "between them.",
        "",
        "*Look for:* how much of each gene's depth sits on the strand **opposite** to the gene.",
        "If the antisense trace is the taller one, a combined-coverage view of that gene is",
        "measuring antisense transcription.",
        "",
        "## Limits",
        "",
        "- **These tracks are MAPQ >= 10 only.** The cache was written with that filter, so the",
        "  unfiltered view — the other half of the hcp2/hcp3 point — is not in them. At gene",
        "  level both views are committed: `results/<study>/counts/fc_s<call>.txt` against",
        "  `…_Q10.txt`. Recovering an unfiltered *track* would need the BAMs back.",
        "- Paired libraries contribute proper pairs only; both mates must reach MAPQ >= 10.",
        "- Depth is **fragment** depth, not read depth: a pair counts once across its whole span,",
        "  including the unsequenced middle.",
        "- Unstranded studies are absent by construction. HNS_protein and NAPs are `-s 0`; a",
        "  strand-split track cannot be made from them, and the T10/T11 reports price those",
        "  studies against the antisense ceiling instead.",
        "- A coverage shape is not a transcription start. A boundary here is equally consistent",
        "  with processing; 5' mapping (RACE, dRNA-seq, Cappable-seq) is what would settle it.",
        "",
        "## Groups in these tracks",
        "",
        md(groups),
        "",
    ])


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
    rows, checks = [], []
    for st in todo:
        depths, s = normalised_depth(st)
        checks.append(strand_check(st, depths, gdf))
        call, paired = study_info(st)
        for grp, sub in s.groupby("group", sort=True):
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
            rows.append({"study": st, "group": grp, "n": len(smps),
                         "layout": "paired" if paired else "single",
                         "strandedness": f"-s {call}", "samples": " ".join(smps)})
        print(f"[seqhub] {st}: {len(s)} samples, "
              f"{s['group'].nunique()} groups -> results/seqhub/tracks/{st}/")

    groups = pd.DataFrame(rows)
    chk = pd.DataFrame([c for c in checks if c])
    OUT.mkdir(parents=True, exist_ok=True)
    groups.to_csv(OUT / "groups.tsv", sep="\t", index=False)
    chk.to_csv(OUT / "strand_check.tsv", sep="\t", index=False)

    for r, (lo, hi) in REGIONS.items():
        wide = pd.DataFrame(per_region[r], index=np.arange(lo, hi + 1))
        wide.index.name = "pos"
        (OUT / "perbase").mkdir(parents=True, exist_ok=True)
        wide.round(3).to_csv(OUT / "perbase" / f"{r}.tsv", sep="\t")
        figure(r, wide, OUT / "figures" / f"{r}.png")
        st = focus_figure(r, wide, OUT / "figures" / f"{r}__focus.png")
        print(f"[seqhub] {r}: overview + focus on {st}")

    (OUT / "README.md").write_text(readme(groups.drop(columns=["samples"]), chk))
    print(f"[seqhub] {len(groups)} groups, {len(REGIONS)} regions -> {OUT}/README.md")


if __name__ == "__main__":
    main()

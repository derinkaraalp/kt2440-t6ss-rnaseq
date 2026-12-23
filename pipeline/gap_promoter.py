#!/usr/bin/env python3
"""Where inside the divergent gap does each unit's transcript start?

T10 first argued for promoters in K3's 326 bp divergent gap from a strand-BLIND number: the gap
gained more than either unit it separates. That argument does not hold. The window contains the
3' end of one transcript and the 5' end of the other, so a strand-blind ratio over it mixes the
two, and the same-size window placed inside the neighbouring genes gains as much.

The measurement that does hold is the shape, by strand. Both units are transcribed outward from
the gap, so if each has its own promoter inside it, then across the gap, left to right:

  - minus-strand (unit B) coverage falls to nothing, at that unit's own 5' end;
  - plus-strand  (unit A) coverage rises from nothing, at that unit's 5' end;
  - and a quiet zone sits between the two transitions.

A single promoter on one side cannot produce two opposite transitions. Read-through from a
neighbour cannot either: it would carry one strand across the whole gap.

K2 is organised the same way with a 274 bp gap, so the same test is a free replicate.

Coverage is per-base fragment depth (proper pairs, both mates MAPQ >= 10; single-end: the read's
own span), split by the strand the library reports. It is reported on two scales: size-factor
normalised, for comparisons inside a study, and as a multiple of the sample's own median gene
depth, for comparisons across studies. Fragment counts over each gap are reported next to every
figure, because at some of these loci they are single-digit.

Coverage comes from pipeline/cache_locus.py, not from the BAM, so a study whose alignments
have been deleted is still measured. Two guards were added after the first version printed
turnover coordinates for profiles that carry no signal: a sample whose own library disagrees
with its study's strandedness call has its plus/minus columns written as NaN rather than split
into two meaningless halves, and a turnover position is reported only when the strand carries
at least MIN_FRAG_FOR_TURN fragments in the window AND its profile rises above
MIN_MAX_FOR_TURN x the median gene. Otherwise transitions.tsv says why it is blank.

Writes results/controls/gap/{per_sample.tsv, per_group.tsv, profiles.tsv, transitions.tsv,
gap_K3.png, gap_K2.png, GAP.md}.
Usage: /opt/t6ss-venv/bin/python pipeline/gap_promoter.py        (from the repository root)
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
import numpy as np
import pandas as pd

import cache_locus

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

CHROM = "NC_002947.4"
MIN_MAPQ = 10
OUT = Path("results/controls/gap")
SERIES = {"plus": "#257de0", "minus": "#f47230"}   # dataviz reference palette, slots 1 and 2
BIN = 10                                           # bp per profile point

# cluster -> (gap_lo, gap_hi, window_lo, window_hi, left gene, right gene)
# left gene is on '-' and ends just before the gap; right gene is on '+' and starts just after.
GAPS = {
    "K3": (3_000_996, 3_001_321, 3_000_300, 3_002_100, "PP_2624 tssB3 (-)", "PP_2625 vasI3 (+)"),
    "K2": (4_601_892, 4_602_165, 4_601_200, 4_602_900, "PP_4073 vasI2 (-)", "PP_4074 tssB2 (+)"),
}
# which unit each genome strand carries at each gap - the two clusters are mirror images
UNIT_OF = {("K3", "minus"): "unit B", ("K3", "plus"): "unit A",
           ("K2", "minus"): "unit A", ("K2", "plus"): "unit B"}


def study_call(st: str) -> str | None:
    f = Path("results") / st / "strandedness_call.txt"
    return f.read_text().strip() if f.exists() else None




MIN_SENSE_FRAC = 0.75     # a sample whose own library disagrees with the study call
MIN_FRAG_FOR_TURN = 20    # fewer fragments than this and a turnover position means nothing
MIN_MAX_FOR_TURN = 0.2    # ... and neither does a profile that never rises this far


def sample_stranded(st: str, call: str) -> dict[str, bool]:
    """Per sample: is this library's own strand information usable?

    The call is made per study, but a study can hold a library that is not stranded, or one
    flagged as excluded by pipeline/infer_strand.py. Splitting such a library by strand
    produces two meaningless halves rather than an error, so it is marked here and its
    strand columns are written as NaN."""
    f = Path("results") / st / "strandedness.tsv"
    if call not in ("1", "2") or not f.exists():
        return {}
    t = pd.read_csv(f, sep="\t", index_col=0)
    col = f"frac_s{call}"
    ok = t[col] >= MIN_SENSE_FRAC if col in t.columns else pd.Series(True, index=t.index)
    if "excluded" in t.columns:
        ok &= ~t["excluded"].astype(bool)
    return ok.to_dict()


def counted_samples(st: str, call: str) -> list[str]:
    f = Path("results") / st / f"counts/fc_s{call}.txt"
    if not f.exists():
        return []
    head = pd.read_csv(f, sep="\t", comment="#", nrows=0)
    ids = [Path(c).name.removesuffix(".bam") for c in head.columns if c.endswith(".bam")]
    # cached coverage is enough; the BAM is only needed the first time a sample is cached
    return [i for i in ids if (Path("data/cache") / st / f"{i}.npz").exists()
            or (Path("data/bam") / st / f"{i}.bam").exists()]


def fc_counts(st: str, call: str, ids: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    fc = pd.read_csv(Path("results") / st / f"counts/fc_s{call}.txt", sep="\t", comment="#",
                     low_memory=False).set_index("Geneid")
    cols = {Path(c).name.removesuffix(".bam"): c for c in fc.columns if c.endswith(".bam")}
    c = fc[[cols[i] for i in ids]].astype(float)
    c.columns = ids
    return c, fc["Length"].astype(float)


def fc_counts_at(path: Path, ids: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = {Path(c).name.removesuffix(".bam"): c for c in fc.columns if c.endswith(".bam")}
    have = [i for i in ids if i in cols]
    c = fc[[cols[i] for i in have]].astype(float)
    c.columns = have
    return c, fc["Length"].astype(float)


def size_factors(counts: pd.DataFrame) -> pd.Series:
    """Median-of-ratios, as in readthrough.py and coverage_shape.py."""
    c = counts[(counts > 0).all(axis=1)]
    lg = np.log(c)
    return np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))




def transition(x: np.ndarray, pos: np.ndarray, rising: bool) -> float:
    """Where a profile crosses half of its own range inside the window, in bp. NaN if flat."""
    if len(x) < 3 or not np.isfinite(x).all():
        return np.nan
    lo_, hi_ = float(np.min(x)), float(np.max(x))
    if hi_ - lo_ < 1e-9 or hi_ < 1e-6:
        return np.nan
    half = lo_ + 0.5 * (hi_ - lo_)
    if rising:
        idx = np.argmax(x >= half)
    else:
        idx = len(x) - 1 - np.argmax(x[::-1] >= half)
    return float(pos[idx])


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    sam = {}
    for f in list(Path("config").glob("*_samples.tsv")) + list(Path("results").glob("*/samples.tsv")):
        t = pd.read_csv(f, sep="\t", dtype=str)
        if {"sample", "group"} <= set(t.columns):
            sam.update(dict(zip(t["sample"], t["group"])))

    prof_rows, samp_rows = [], []
    studies = sorted({p.name for p in Path("data/bam").glob("*") if p.is_dir()}
                     | {p.name for p in Path("data/cache").glob("*") if p.is_dir()})
    for st in studies:
        call = study_call(st)
        if call is None:
            continue
        ids = counted_samples(st, call)
        if not ids:
            continue
        counts, length = fc_counts(st, call, ids)
        sf = size_factors(counts)
        # pipeline/antisense_ceiling.py normalises by the median detected gene's RPKM in the
        # -s 0 table; this script normalises by the median detected gene's DEPTH in the sense
        # table. They are not the same quantity (the ratio runs 1.04-1.47 across studies), so
        # the s0 denominator is carried along and GAP.md says which is which.
        med_depth_s0 = {}
        f0 = Path("results") / st / "counts/fc_s0.txt"
        if f0.exists():
            c0, l0 = fc_counts_at(f0, ids)
            med_depth_s0 = (c0.div(l0, axis=0).where(c0 > 0).median(axis=0)).to_dict()
        # median gene depth: (count / length) * mean fragment span, over genes the sample detects
        per_bp = counts.div(length, axis=0)
        med_per_bp = per_bp.where(counts > 0).median(axis=0)
        ok_strand = sample_stranded(st, call)
        print(f"[gap] {st} (-s {call}): {len(ids)} samples")
        for sid in ids:
            z = cache_locus.load(st, sid)
            frag = float(z["mean_fragment_bp"])
            med_depth = float(med_per_bp[sid] * frag)
            usable = call in ("1", "2") and ok_strand.get(sid, True)
            for cl, (glo, ghi, wlo, whi, gleft, gright) in GAPS.items():
                d = {k: cache_locus.depth(z, wlo, whi, k) for k in ("plus", "minus", "all")}
                if not usable:
                    d["plus"] = np.full_like(d["plus"], np.nan)
                    d["minus"] = np.full_like(d["minus"], np.nan)
                nfrag = {k: 0 for k in ("plus", "minus", "all")}
                for strand_sym, L, R in cache_locus.fragments(z, wlo, whi):
                    nfrag["all"] += 1
                    if usable and strand_sym == "+":
                        nfrag["plus"] += 1
                    elif usable and strand_sym == "-":
                        nfrag["minus"] += 1
                pos = np.arange(wlo, whi + 1)
                for strand in ("plus", "minus", "all"):
                    x = d[strand]
                    nb = (len(x) // BIN) * BIN
                    binned = x[:nb].reshape(-1, BIN).mean(axis=1)
                    bpos = pos[:nb].reshape(-1, BIN).mean(axis=1)
                    for p, v in zip(bpos, binned):
                        prof_rows.append({"study": st, "sample": sid, "group": sam.get(sid),
                                          "cluster": cl, "strand": strand, "pos": int(p),
                                          "depth_sf": round(float(v / sf[sid]), 4),
                                          "depth_x_gene": round(float(v / med_depth), 4)
                                          if med_depth > 0 else np.nan})
                # thirds of the gap itself
                g = slice(glo - wlo, ghi - wlo + 1)
                th = np.array_split(np.arange(glo, ghi + 1), 3)
                row = {"study": st, "sample": sid, "group": sam.get(sid), "cluster": cl,
                       "call": f"-s {call}", "stranded": call in ("1", "2"),
                       "sample_stranded": bool(usable),
                       "gap_bp": ghi - glo + 1, "mean_fragment_bp": round(frag, 1),
                       "median_gene_depth": round(med_depth, 4),
                       "median_gene_depth_s0": round(
                           float(med_depth_s0.get(sid, np.nan)) * frag, 4)
                       if sid in med_depth_s0 else np.nan,
                       "n_frag_gap": int(((d["all"][g] > 0).any()) and
                                         max(1, int(round(d["all"][g].sum() / max(frag, 1)))) or 0),
                       "n_frag_window_all": nfrag["all"],
                       # NaN, not 0, when the library's own strandedness is not usable: the
                       # depth columns are already NaN for such a sample and are skipped by the
                       # group mean, so a hard 0 here was averaged in and pulled the group's
                       # fragment count down while `n` still reported every sample.
                       "n_frag_window_plus": nfrag["plus"] if usable else np.nan,
                       "n_frag_window_minus": nfrag["minus"] if usable else np.nan}
                for strand in ("plus", "minus", "all"):
                    for k, part in zip(("left", "mid", "right"), th):
                        sl = slice(part[0] - wlo, part[-1] - wlo + 1)
                        row[f"{strand}_{k}"] = round(float(d[strand][sl].mean() / med_depth), 4) \
                            if med_depth > 0 else np.nan
                    row[f"{strand}_gap"] = round(float(d[strand][g].mean() / med_depth), 4) \
                        if med_depth > 0 else np.nan
                samp_rows.append(row)

    ps = pd.DataFrame(samp_rows)
    pr = pd.DataFrame(prof_rows)
    ps.to_csv(OUT / "per_sample.tsv", sep="\t", index=False)

    keys = ["study", "group", "cluster"]
    num = [c for c in ps.columns if ps[c].dtype.kind in "fi" and c != "gap_bp"]
    pg = ps.groupby(keys, as_index=False).agg({**{c: "mean" for c in num},
                                               "sample": "size"}).rename(columns={"sample": "n"})
    pg[num] = pg[num].round(4)
    pg = pg.merge(ps.groupby(keys, as_index=False)["stranded"].first(), on=keys)
    pg.to_csv(OUT / "per_group.tsv", sep="\t", index=False)

    gp = pr.groupby(["study", "group", "cluster", "strand", "pos"], as_index=False)[
        ["depth_sf", "depth_x_gene"]].mean().round(4)
    # committed table: group means only, and only the rows anyone reads - the two strands for a
    # stranded library, the single "all" track for an unstranded one. per_sample.tsv keeps the
    # summary statistics per sample; the raw per-base depths are reproducible from the BAMs.
    stranded_g = set(map(tuple, ps.loc[ps["stranded"], ["study", "group"]].drop_duplicates()
                         .to_numpy()))
    keep = [(st, gr) in stranded_g for st, gr in zip(gp["study"], gp["group"])]
    out = gp[(np.array(keep) & (gp["strand"] != "all"))
             | (~np.array(keep) & (gp["strand"] == "all"))]
    out.drop(columns=["depth_sf"]).round({"depth_x_gene": 3}).to_csv(
        OUT / "profiles.tsv", sep="\t", index=False)

    # where each strand turns over, inside the gap
    trows = []
    stranded_groups = set(map(tuple, ps.loc[ps["stranded"], ["study", "group"]].drop_duplicates()
                              .to_numpy()))
    for (st, gr, cl), sub in gp[gp["strand"] != "all"].groupby(["study", "group", "cluster"]):
        if (st, gr) not in stranded_groups:
            continue                       # an unstranded library has no strand to turn over
        glo, ghi = GAPS[cl][0], GAPS[cl][1]
        row = {"study": st, "group": gr, "cluster": cl,
               "minus_is": UNIT_OF[(cl, "minus")], "plus_is": UNIT_OF[(cl, "plus")]}
        gsub = ps[(ps["study"] == st) & (ps["group"] == gr) & (ps["cluster"] == cl)]
        for strand, rising in (("minus", False), ("plus", True)):
            t = sub[(sub["strand"] == strand) & sub["pos"].between(glo - 200, ghi + 200)
                    ].sort_values("pos")
            if not len(t):
                continue
            mx = float(t["depth_x_gene"].max())
            nfr = float(gsub[f"n_frag_window_{strand}"].mean()) if len(gsub) else 0.0
            row[f"{strand}_max"] = round(mx, 4)
            row[f"{strand}_n_frag"] = round(nfr, 1)
            # A half-max crossing of a profile that never rises, or that rests on a handful of
            # fragments, is a coordinate without a meaning. Say so instead of printing one.
            if nfr < MIN_FRAG_FOR_TURN or not np.isfinite(mx) or mx < MIN_MAX_FOR_TURN:
                row[f"{strand}_turn"] = np.nan
                row[f"{strand}_turn_why"] = ("too few fragments" if nfr < MIN_FRAG_FOR_TURN
                                             else "profile never rises")
                continue
            row[f"{strand}_turn"] = transition(t["depth_x_gene"].to_numpy(),
                                               t["pos"].to_numpy(), rising)
            # a promoter should leave the gene side at a plateau; an interior maximum is a hump
            i = int(np.argmax(t["depth_x_gene"].to_numpy()))
            row[f"{strand}_peak_is_interior"] = bool(0 < i < len(t) - 1 and
                                                     glo - 200 < t["pos"].iloc[i] < ghi + 200
                                                     and 2 < i < len(t) - 3)
        if "minus_turn" in row and "plus_turn" in row and \
           np.isfinite(row["minus_turn"]) and np.isfinite(row["plus_turn"]):
            row["turn_gap_bp"] = row["plus_turn"] - row["minus_turn"]
            row["both_inside"] = bool(glo <= row["minus_turn"] <= ghi
                                      and glo <= row["plus_turn"] <= ghi)
        trows.append(row)
    tr = pd.DataFrame(trows)
    tr.to_csv(OUT / "transitions.tsv", sep="\t", index=False)

    # ---- figures: the two gaps, for the groups that carry the argument
    show = [("ALE", "galETKM_A6"), ("ALE", "galETKM_A5"),
            ("GSE85475", "WT_control_0min"), ("GSE85475", "NaCl_7min"),
            ("GSE85475", "NaCl_60min"),
            ("GSE85475", "IP_7min"), ("GSE85475", "IP_60min"),
            ("GSE85475", "H2O2_7min"), ("GSE85475", "H2O2_60min"),
            ("GSE322955", "M9_glucose"), ("GSE322955", "M9_glucose_NaCl"),
            ("GSE214391", "LB_control")]
    for cl, (glo, ghi, wlo, whi, gleft, gright) in GAPS.items():
        have = [k for k in show if len(gp[(gp["study"] == k[0]) & (gp["group"] == k[1])
                                          & (gp["cluster"] == cl)])]
        if not have:
            continue
        fig, axes = plt.subplots(len(have), 1, figsize=(9, 1.5 * len(have) + 1.4), sharex=True)
        for ax, (st, gr) in zip(np.atleast_1d(axes), have):
            sub = gp[(gp["study"] == st) & (gp["group"] == gr) & (gp["cluster"] == cl)]
            stranded = bool(ps[(ps["study"] == st) & (ps["group"] == gr)]["stranded"].iloc[0])
            if stranded:
                for strand in ("plus", "minus"):
                    t = sub[sub["strand"] == strand].sort_values("pos")
                    ax.plot(t["pos"], t["depth_x_gene"], color=SERIES[strand], lw=1.2,
                            label=f"{strand} strand")
            else:
                t = sub[sub["strand"] == "all"].sort_values("pos")
                ax.plot(t["pos"], t["depth_x_gene"], color="#9aa4ad", lw=1.2,
                        label="both strands (unstranded)")
            ax.axvspan(glo, ghi, color="#000000", alpha=0.06, lw=0)
            ax.set_yscale("symlog", linthresh=0.1)
            n = int(ps[(ps["study"] == st) & (ps["group"] == gr)
                       & (ps["cluster"] == cl)]["n_frag_window_all"].mean())
            ax.set_ylabel(f"{st}\n{gr}", fontsize=7.5)
            ax.text(0.995, 1.02, f"{n:,} fragments in window", fontsize=7, color="#555",
                    ha="right", va="bottom", transform=ax.transAxes)
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1000:,.1f} kb"))
            ax.legend(fontsize=7, frameon=False, loc="upper left")
            ax.grid(lw=0.3, alpha=0.4)
            ax.set_axisbelow(True)
        np.atleast_1d(axes)[-1].set_xlabel(
            f"{CHROM} position   —   shaded: the {ghi - glo + 1} bp gap "
            f"between {gleft} and {gright}", fontsize=8)
        fig.suptitle(f"{cl}: coverage by strand across the divergent gap "
                     f"(depth as a multiple of the sample's median gene)", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        fig.savefig(OUT / f"gap_{cl}.png", dpi=160)
        plt.close(fig)

    md = ["# Transcript starts inside the two divergent gaps", "",
          "`pipeline/gap_promoter.py`. Per-base fragment depth across each cluster's divergent "
          "intergenic gap, split by the strand the library reports, as a multiple of that "
          "sample's median gene depth. Both units run outward from the gap, so two opposite "
          "transitions inside it - minus falling, plus rising, with a quiet zone between - is "
          "the divergent-promoter-pair signature. One promoter on one side cannot make two; "
          "read-through from a neighbour would carry a single strand straight across.", "",
          "This replaces T10's first argument for the gap, which compared a strand-BLIND gain "
          "over the gap with DESeq2 unit medians. That comparison does not hold: the window "
          "holds the 3' end of one transcript and the 5' end of the other, and the same-size "
          "window moved into the neighbouring genes gains as much.", ""]
    for cl, (glo, ghi, wlo, whi, gleft, gright) in GAPS.items():
        md += [f"## {cl}: {ghi - glo + 1} bp, {glo:,}-{ghi:,}, between {gleft} and {gright}", "",
               "Mean depth over each third of the gap, as a multiple of the median gene:", "",
               pg[pg["cluster"] == cl][
                   ["study", "group", "n", "stranded", "minus_left", "minus_mid", "minus_right",
                    "plus_left", "plus_mid", "plus_right", "n_frag_window_all"]
               ].to_markdown(index=False), ""]
        t = tr[tr["cluster"] == cl]
        if len(t):
            md += ["Where each strand turns over (half of its own range in the gap +/- 200 bp):",
                   "", t.drop(columns=["cluster"]).to_markdown(index=False), "",
                   f"Figure: `gap_{cl}.png`.", ""]
    md += ["## What this cannot say", "",
           "- A coverage transition is not a transcription start site. It is equally consistent "
           "with an RNA processing site, and these are not capped RNAs. 5'-end mapping (RACE, "
           "dRNA-seq, Cappable-seq) is what would settle it.", "",
           "- Single-end libraries give one end of each fragment, so their profiles are shifted "
           "by up to a read length. The paired studies (ALE, GSE149827, GSE322955, GSE333645, "
           "HNS_protein) are the ones to read for position.", "",
           "- Fragment counts over these gaps are small in several groups; `n_frag_window_all` "
           "is printed beside every profile and in the tables for that reason.", "",
           "Tables: `per_sample.tsv`, `per_group.tsv`, `profiles.tsv`, `transitions.tsv`.", ""]
    (OUT / "GAP.md").write_text("\n".join(md))
    print(f"[gap] {len(ps)} sample-cluster rows -> {OUT}/GAP.md")
    print(tr.to_string(index=False))


if __name__ == "__main__":
    main()

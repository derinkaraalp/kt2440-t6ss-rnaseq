#!/usr/bin/env python3
"""Read-through test at the tssM3 (PP_2627, +) / PP_2628 (-) convergent pair (tasks T3, T4).

Fragments: properly paired, primary, both mates MAPQ >= 10, from data/bam/<study>/<sample>.bam.
Fragment strand = transcript strand, from the library type in OUT/strandedness_call.txt:
RF (-s 2): strand of R2; FR (-s 1): strand of R1. Minus-strand fragments = PP_2628 sense =
tssM3 antisense. Fragment span = leftmost mate start .. rightmost mate end (1-based, inclusive).

Fragment classes (exclusive; tssM3 = T, gap = G, PP_2628 = P, from the GFF):
  inside_PP_2628                 P.start <= L and R <= P.end
  across_PP_2628_stop_from_gap   L <  P.start <= R, L in G      (crosses the PP_2628 stop)
  across_PP_2628_stop_from_tssM3 L <  P.start <= R, L in T or before (spans the whole gap)
  inside_gap                     G.start <= L and R in G
  tssM3_into_gap                 L <= T.end and R in G
  inside_tssM3                   T.start <= L and R <= T.end
  other                          anything else overlapping the region
Coverage: per-base fragment depth, mean per 25 bp bin, divided by the sample's size factor.

Outputs (OUT/checks/): readthrough_fragments.tsv, readthrough_windows.tsv,
readthrough_coverage.tsv, readthrough_coverage.png

Usage: readthrough.py OUT_DIR SAMPLES_TSV [--de OUT/de/de_s2.tsv]
  --de: take size factors from a DESeq2 table (raw/norm); default: median-of-ratios on
        OUT/counts/fc_s<call>.txt over all samples of SAMPLES_TSV.
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pysam  # noqa: E402

CHROM = "NC_002947.4"
REGION = (3_002_000, 3_010_500)            # 1-based; bins cover REGION[0] .. REGION[1] - 1
BIN = 25
MIN_MAPQ = 10
SERIES = ["#257de0", "#f47230", "#00b894"]  # categorical slots 1-3 (dataviz reference palette)
CLASSES = ["inside_PP_2628", "across_PP_2628_stop_from_gap", "across_PP_2628_stop_from_tssM3",
           "inside_gap", "tssM3_into_gap", "inside_tssM3", "other"]


def gff_genes(gff: Path, lo: int, hi: int) -> list[dict]:
    out = []
    with open(gff) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] not in ("gene", "pseudogene") or f[0] != CHROM:
                continue
            s, e = int(f[3]), int(f[4])
            if e < lo or s > hi:
                continue
            old = re.search(r"old_locus_tag=([^;]+)", f[8])
            name = re.search(r"Name=([^;]+)", f[8])
            out.append({"start": s, "end": e, "strand": f[6], "type": f[2],
                        "old": old.group(1) if old else "", "name": name.group(1) if name else ""})
    return out


def size_factors(args, out: Path, ids: list[str], call: str) -> pd.Series:
    if args.de:
        de = pd.read_csv(args.de, sep="\t", index_col=0, low_memory=False)
        return pd.Series({i: (de[f"raw_{i}"] / de[f"norm_{i}"]).dropna().median() for i in ids})
    fc = pd.read_csv(out / f"counts/fc_s{call}.txt", sep="\t", comment="#", low_memory=False)
    fc = fc.set_index("Geneid")
    cols = {Path(c).name.removesuffix(".bam"): c for c in fc.columns if c.endswith(".bam")}
    c = fc[[cols[i] for i in ids]].astype(float)
    c.columns = ids
    c = c[(c > 0).all(axis=1)]
    lg = np.log(c)
    return np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))


def fragments(bam: Path, call: str):
    """Yield (strand, L, R) for proper, primary pairs with both mates MAPQ >= MIN_MAPQ."""
    mates: dict[str, list] = {}
    with pysam.AlignmentFile(str(bam)) as fh:
        for rd in fh.fetch(CHROM, REGION[0] - 1001, REGION[1] + 1000):
            if rd.is_secondary or rd.is_supplementary or not rd.is_proper_pair or rd.is_unmapped:
                continue
            mates.setdefault(rd.query_name, []).append(rd)
    for pair in mates.values():
        if len(pair) != 2 or min(r.mapping_quality for r in pair) < MIN_MAPQ:
            continue
        key = next(r for r in pair if (r.is_read2 if call == "2" else r.is_read1))
        strand = "-" if key.is_reverse else "+"
        L = min(r.reference_start for r in pair) + 1
        R = max(r.reference_end for r in pair)
        if R >= REGION[0] and L <= REGION[1]:
            yield strand, L, R


def classify(L: int, R: int, T: tuple, G: tuple, P: tuple) -> str:
    if L >= P[0] and R <= P[1]:
        return "inside_PP_2628"
    if L < P[0] <= R:
        return "across_PP_2628_stop_from_gap" if L >= G[0] else "across_PP_2628_stop_from_tssM3"
    if G[0] <= R <= G[1]:
        return "inside_gap" if L >= G[0] else "tssM3_into_gap"
    if L >= T[0] and R <= T[1]:
        return "inside_tssM3"
    return "other"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("samples", type=Path)
    ap.add_argument("--de", type=Path, default=None)
    ap.add_argument("--ref", type=Path, default=Path("data/reference"))
    args = ap.parse_args()
    out = args.out
    meta = pd.read_csv(args.samples, sep="\t", dtype=str).set_index("sample")
    ids = list(meta.index)
    call = (out / "strandedness_call.txt").read_text().strip()
    if call not in ("1", "2"):
        raise SystemExit(f"{out}: library not stranded (call {call}); read-through test needs strand")
    genes = gff_genes(args.ref / "annotation.gff", *REGION)
    g = {x["old"]: x for x in genes}
    T = (g["PP_2627"]["start"], g["PP_2627"]["end"])
    P = (g["PP_2628"]["start"], g["PP_2628"]["end"])
    G = (T[1] + 1, P[0] - 1)
    sf = size_factors(args, out, ids, call)
    bam_dir = Path("data/bam") / out.name
    chk = out / "checks"
    chk.mkdir(parents=True, exist_ok=True)

    nb = (REGION[1] - REGION[0]) // BIN
    starts = REGION[0] + BIN * np.arange(nb)
    frag_rows, cov_rows, win_rows = [], [], []
    windows = {"PP_2628_body": (P[0] + 300, P[1] - 300),
               "PP_2628_last100": (P[0], P[0] + 99),
               "gap": G,
               "tssM3_last100": (T[1] - 99, T[1]),
               "tssM3_-600_-500": (T[1] - 599, T[1] - 500),
               "tssM3_-1200_-1100": (T[1] - 1199, T[1] - 1100),
               "tssM3_5prime_half": (T[0], (T[0] + T[1]) // 2)}
    for i in ids:
        counts = {s: dict.fromkeys(CLASSES, 0) for s in "+-"}
        depth = {s: np.zeros(REGION[1] - REGION[0] + 2) for s in "+-"}
        for strand, L, R in fragments(bam_dir / f"{i}.bam", call):
            counts[strand][classify(L, R, T, G, P)] += 1
            a, b = max(L, REGION[0]) - REGION[0], min(R, REGION[1]) - REGION[0] + 1
            depth[strand][a] += 1
            depth[strand][b] -= 1
        for s in "+-":
            r = {"sample": i, "group": meta.loc[i, "group"], "strand": s,
                 "size_factor": round(sf[i], 4), **counts[s]}
            r["across_PP_2628_stop_total"] = r["across_PP_2628_stop_from_gap"] + \
                r["across_PP_2628_stop_from_tssM3"]
            frag_rows.append(r)
            per_base = np.cumsum(depth[s])[: REGION[1] - REGION[0]]
            binned = per_base[: nb * BIN].reshape(nb, BIN).mean(axis=1)
            for b0, v in zip(starts, binned):
                cov_rows.append({"sample": i, "group": meta.loc[i, "group"], "strand": s,
                                 "bin_start": int(b0), "bin_end": int(b0 + BIN - 1),
                                 "depth": round(float(v), 3), "depth_norm": round(float(v) / sf[i], 3)})
            w = {"sample": i, "group": meta.loc[i, "group"], "strand": s}
            for name, (lo, hi) in windows.items():
                w[name] = round(float(per_base[lo - REGION[0]: hi - REGION[0] + 1].mean()) / sf[i], 2)
            win_rows.append(w)

    fr = pd.DataFrame(frag_rows)
    fr.to_csv(chk / "readthrough_fragments.tsv", sep="\t", index=False)
    wn = pd.DataFrame(win_rows)
    wn.to_csv(chk / "readthrough_windows.tsv", sep="\t", index=False)
    cv = pd.DataFrame(cov_rows)
    cv.to_csv(chk / "readthrough_coverage.tsv", sep="\t", index=False)

    # figure: group means of normalised depth, + strand above, - strand below, gene track
    groups = list(dict.fromkeys(meta["group"]))
    mean = cv.groupby(["group", "strand", "bin_start"])["depth_norm"].mean().reset_index()
    fig, axes = plt.subplots(3, 1, figsize=(11, 7), sharex=True,
                             gridspec_kw={"height_ratios": [3, 3, 1.1], "hspace": 0.28})
    x0 = lambda v: (np.asarray(v) + BIN / 2) / 1000  # noqa: E731  bin centre in kb
    for ax, s, title in ((axes[0], "+", "plus strand (tssM3 sense)"),
                         (axes[1], "-", "minus strand (PP_2628 sense = tssM3 antisense)")):
        for k, grp in enumerate(groups):
            m = mean[(mean["group"] == grp) & (mean["strand"] == s)]
            ax.plot(x0(m["bin_start"]), m["depth_norm"].clip(lower=0.1), lw=1.6,
                    color=SERIES[k % len(SERIES)], label=f"{grp} (mean, n={int((meta['group'] == grp).sum())})")
        ax.set_yscale("log")
        ax.set_ylim(0.1, None)
        ax.axvspan(G[0] / 1000, G[1] / 1000, color="#999999", alpha=0.25, lw=0)
        ax.set_ylabel("fragment depth /\nsize factor", color="#333333")
        ax.set_title(title, loc="left", fontsize=10, color="#333333")
        ax.grid(axis="y", color="#e6e6e6", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    h, lab = axes[0].get_legend_handles_labels()       # one legend row above the panels
    fig.legend(h, lab, loc="lower left", bbox_to_anchor=(0.12, 0.905), ncol=len(lab),
               frameon=False, fontsize=8.5, handlelength=1.6, columnspacing=1.4)
    tr = axes[2]
    for x in genes:
        y = 0.65 if x["strand"] == "+" else 0.15
        hl = col = "#7a7a7a"
        if x["old"] == "PP_2627":
            col = "#191919"
        if x["old"] == "PP_2628":
            col = "#191919"
        tr.add_patch(plt.Rectangle((max(x["start"], REGION[0]) / 1000, y),
                                   (min(x["end"], REGION[1]) - max(x["start"], REGION[0])) / 1000,
                                   0.2, color=col, alpha=0.85 if col != hl else 0.5, lw=0))
        lab = {"PP_2627": "tssM3 (PP_2627) →", "PP_2628": "← PP_2628",
               "PP_2626": "tssA3 →"}.get(x["old"], "")
        if lab:
            tr.text((max(x["start"], REGION[0]) + min(x["end"], REGION[1])) / 2000, y + 0.25,
                    lab, ha="center", va="bottom", fontsize=8.5, color="#333333")
    tr.axvspan(G[0] / 1000, G[1] / 1000, color="#999999", alpha=0.25, lw=0)
    tr.set_ylim(0, 1.25)
    tr.set_yticks([])
    for sp in ("top", "right", "left"):
        tr.spines[sp].set_visible(False)
    tr.set_xlabel(f"{CHROM} position (kb); shaded: {G[1] - G[0] + 1} bp gap between tssM3 and "
                  f"PP_2628", color="#333333")
    tr.set_xlim(REGION[0] / 1000, REGION[1] / 1000)
    fig.suptitle(f"{out.name}: strand-specific fragment coverage, MAPQ ≥ {MIN_MAPQ}, {BIN} bp bins",
                 x=0.125, y=0.985, ha="left", fontsize=11)
    fig.savefig(chk / "readthrough_coverage.png", dpi=150, bbox_inches="tight")
    print(fr.to_string(index=False))
    print(wn.to_string(index=False))


if __name__ == "__main__":
    main()

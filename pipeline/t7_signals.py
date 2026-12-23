#!/usr/bin/env python3
"""Task T7: two unexplained signals inside tssM3 (PP_2627), checked in every stranded dataset.

  1. a plus-strand (tssM3-sense) read stack starting at 3,005,146 (found in GSE287362, solid
     surface: one 51-nt sequence, 66-68 % of the tssM3 reads);
  2. a minus-strand (tssM3-antisense) peak at ~3,005.2-3,005.5 kb that did not follow PP_2628
     (found in GSE333645).

For each study in STUDIES (pipeline output in results/<GSE>/, coverage from data/cache/<GSE>/ via cache_locus):
  * fragments: paired-end = proper pairs, both mates MAPQ >= 10; single-end = reads, MAPQ >= 10;
    primary only. RNA strand from the library type (strandedness_call.txt).
  * which RNA ends are observable depends on the protocol (dUTP RF reads come from the fragment's
    3' end, FR single-end reads from its 5' end):
        paired-end (RF):      5' and 3' ends of both strands
        single-end RF (-s 2): 3' ends only
        single-end FR (-s 1): 5' ends only
  * per sample (counts per million of the study's size factors, see below):
      stack_depth   mean plus-strand depth over 3,005,146-3,005,196 (the 51-nt stack)
      stack_up      mean plus-strand depth over 3,005,060-3,005,140 (just upstream)
      stack_ratio   (stack_depth + 1) / (stack_up + 1)
      stack_5p      plus-strand fragments with a 5' end at 3,005,143-3,005,148 (if observable)
      as_body       mean minus-strand depth over 3,005,280-3,005,420 (inside the antisense RNA)
      as_left       mean minus-strand depth over 3,005,060-3,005,200 (beyond its 3' end)
      as_right      mean minus-strand depth over 3,005,480-3,005,620 (upstream of its 5' end)
      as_ratio      (as_body + 1) / (mean(as_left, as_right) + 1)
      as_5p, as_3p  minus-strand fragments with a 5' end at 3,005,436-3,005,458 / a 3' end at
                    3,005,226-3,005,236 or 3,005,266-3,005,276 (if observable)
      PP_2628       sense pairs / reads (featureCounts at the called strandedness) / size factor
    Depths are divided by the study's DESeq2-style size factors (median of ratios on the sense
    count table), so values compare within a study, not between studies.
  * most common end positions per study and group (ends.tsv).
Writes results/t7_signals/{per_sample.tsv, ends.tsv, SUMMARY.md, profiles.png}.

Usage: t7_signals.py        (run from the repository root)
"""
import collections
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

CHROM = "NC_002947.4"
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
LO, HI = 3_004_900, 3_005_700          # profile window (1-based, inclusive)
STACK, STACK_UP = (3_005_146, 3_005_196), (3_005_060, 3_005_140)
STACK_5P = (3_005_143, 3_005_148)
AS_BODY, AS_LEFT, AS_RIGHT = (3_005_280, 3_005_420), (3_005_060, 3_005_200), (3_005_480, 3_005_620)
AS_5P = (3_005_436, 3_005_458)
AS_3P = ((3_005_226, 3_005_236), (3_005_266, 3_005_276))
END_WIN = {"+5'": (3_005_100, 3_005_250), "-5'": (3_005_400, 3_005_500), "-3'": (3_005_200, 3_005_300)}
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]   # categorical slots 1-4 (dataviz palette)


def study_info(st: str) -> tuple[str, bool]:
    out = Path("results") / st
    call = (out / "strandedness_call.txt").read_text().strip()
    lay = out / "counts/layout.txt"
    paired = lay.read_text().strip() == "PAIRED" if lay.exists() else True   # T1 predates layout.txt
    return call, paired


def fc_table(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def size_factors(counts: pd.DataFrame) -> pd.Series:
    c = counts[(counts > 0).all(axis=1)]
    lg = np.log(c)
    return np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))


def fragments(z, call: str, paired: bool):
    """Yield (rna_strand, left, right, five_prime, three_prime); unobservable ends are None.

    Fragments come from pipeline/cache_locus.py, which has already applied the MAPQ >= 10 and
    proper-pair filters and resolved each fragment's transcript strand from the library's
    layout and called strandedness. What is left here is which END the protocol can see: a
    paired fragment shows both, a single-end FR read shows only the fragment's 5' end and a
    single-end RF read only its 3' end."""
    for s, L, R in cache_locus.fragments(z, LO - 1000, HI + 1000):
        if s not in ("+", "-"):
            continue
        if paired:
            yield s, L, R, (L if s == "+" else R), (R if s == "+" else L)
        elif call == "1":           # FR: read = fragment 5' part -> 5' end observable
            yield s, L, R, (L if s == "+" else R), None
        else:                       # RF: read = fragment 3' part -> 3' end observable
            yield s, L, R, None, (R if s == "+" else L)


def in_win(v, w) -> bool:
    return v is not None and w[0] <= v <= w[1]


def main() -> None:
    out_dir = Path("results/t7_signals")
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, end_rows, prof = [], [], []
    for st, sheet in STUDIES.items():
        res = Path("results") / st
        if not (res / "strandedness_call.txt").exists() or not Path(sheet).exists():
            print(f"[t7] {st}: not processed yet; skipped.")
            continue
        call, paired = study_info(st)
        if call not in ("1", "2"):
            print(f"[t7] {st}: library unstranded (-s {call}); skipped, strand is required.")
            continue
        meta = pd.read_csv(sheet, sep="\t", dtype=str).set_index("sample")
        annot, sense = fc_table(Path("results") / st / f"counts/fc_s{call}.txt")
        # A sample sheet can list samples whose BAM exists but that the committed count table
        # predates (the table is only rebuilt when a study is recounted). Use the samples the
        # table actually holds, and say which were left out rather than dropping them quietly.
        ids = [i for i in meta.index if i in sense.columns]
        missing = [i for i in meta.index if i not in sense.columns]
        if missing:
            print(f"[t7] {st}: {len(missing)} sample(s) not in counts/fc_s{call}.txt, left out: "
                  f"{', '.join(missing)}")
        if not ids:
            print(f"[t7] {st}: no counted samples; skipped.")
            continue
        meta = meta.loc[ids]
        sf = size_factors(sense[ids])
        pp28 = annot.index[annot["old_locus_tag"].astype(str) == "PP_2628"][0]
        proto = ("paired-end" if paired else "single-end") + f", -s {call}"
        ends = {g: {k: collections.Counter() for k in END_WIN} for g in dict.fromkeys(meta["group"])}
        for i in ids:
            n = HI - LO + 1
            depth = {s: np.zeros(n + 1) for s in "+-"}
            c = collections.Counter()
            for s, L, R, f5, f3 in fragments(cache_locus.load(st, i), call, paired):
                if R < LO or L > HI:
                    continue
                a, b = max(L, LO) - LO, min(R, HI) - LO + 1
                depth[s][a] += 1
                depth[s][b] -= 1
                g = meta.loc[i, "group"]
                if s == "+" and in_win(f5, END_WIN["+5'"]):
                    ends[g]["+5'"][f5] += 1
                if s == "-" and in_win(f5, END_WIN["-5'"]):
                    ends[g]["-5'"][f5] += 1
                if s == "-" and in_win(f3, END_WIN["-3'"]):
                    ends[g]["-3'"][f3] += 1
                c["stack_5p"] += s == "+" and in_win(f5, STACK_5P)
                c["as_5p"] += s == "-" and in_win(f5, AS_5P)
                c["as_3p"] += s == "-" and any(in_win(f3, w) for w in AS_3P)
            d = {s: np.cumsum(depth[s])[:n] / sf[i] for s in "+-"}
            mean = lambda s, w: float(d[s][w[0] - LO: w[1] - LO + 1].mean())  # noqa: E731
            r = {"study": st, "protocol": proto, "sample": i, "group": meta.loc[i, "group"],
                 "size_factor": round(sf[i], 4),
                 "stack_depth": mean("+", STACK), "stack_up": mean("+", STACK_UP)}
            r["stack_ratio"] = (r["stack_depth"] + 1) / (r["stack_up"] + 1)
            r["stack_5p"] = c["stack_5p"] if (paired or call == "1") else np.nan
            r.update(as_body=mean("-", AS_BODY), as_left=mean("-", AS_LEFT), as_right=mean("-", AS_RIGHT))
            r["as_ratio"] = (r["as_body"] + 1) / ((r["as_left"] + r["as_right"]) / 2 + 1)
            r["as_5p"] = c["as_5p"] if (paired or call == "1") else np.nan
            r["as_3p"] = c["as_3p"] if (paired or call == "2") else np.nan
            r["PP_2628"] = sense.loc[pp28, i] / sf[i]
            rows.append(r)
            for s in "+-":
                for k in range(0, n, 10):            # 10 bp bins for the figure
                    prof.append({"study": st, "group": meta.loc[i, "group"], "sample": i, "strand": s,
                                 "pos": LO + k + 5, "depth": float(d[s][k:k + 10].mean())})
        for g, e in ends.items():
            for k, cnt in e.items():
                obs = paired or (k.endswith("5'") and call == "1") or (k.endswith("3'") and call == "2")
                tot = sum(cnt.values())
                top = ", ".join(f"{p:,} ({v})" for p, v in cnt.most_common(3)) if obs and tot else \
                    ("none" if obs else "not observable")
                end_rows.append({"study": st, "protocol": proto, "group": g, "end": k,
                                 "window": f"{END_WIN[k][0]:,}-{END_WIN[k][1]:,}",
                                 "fragments with an end in window": tot if obs else np.nan,
                                 "most common positions (count)": top})

    ps = pd.DataFrame(rows)
    ps.to_csv(out_dir / "per_sample.tsv", sep="\t", index=False, float_format="%.4g")
    en = pd.DataFrame(end_rows)
    en.to_csv(out_dir / "ends.tsv", sep="\t", index=False)
    pr = pd.DataFrame(prof)

    # group means and within-study correlation of the antisense RNA with PP_2628
    grp = ps.groupby(["study", "protocol", "group"], sort=False)[
        ["stack_depth", "stack_up", "stack_ratio", "stack_5p", "as_body", "as_ratio", "as_5p",
         "as_3p", "PP_2628"]].mean().reset_index()
    cor = []
    for st, x in ps.groupby("study", sort=False):
        cor.append({"study": st, "n samples": len(x),
                    "Spearman as_body vs PP_2628": x["as_body"].corr(x["PP_2628"], method="spearman"),
                    "Spearman as_body vs as_right (read-through level)":
                        x["as_body"].corr(x["as_right"], method="spearman")})
    cor = pd.DataFrame(cor)

    # figure: rows = studies, columns = plus / minus strand, group means
    studies = [st for st in STUDIES if st in set(ps["study"])]   # skipped studies have no rows
    fig, axes = plt.subplots(len(studies), 2, figsize=(11, 2.3 * len(studies)), sharex=True,
                             gridspec_kw={"hspace": 0.55, "wspace": 0.12})
    for row, st in enumerate(studies):
        x = pr[pr["study"] == st]
        groups = list(dict.fromkeys(x["group"]))
        m = x.groupby(["group", "strand", "pos"], sort=False)["depth"].mean().reset_index()
        for col, s in enumerate("+-"):
            ax = axes[row, col]
            for k, g in enumerate(groups):
                y = m[(m["group"] == g) & (m["strand"] == s)]
                ax.plot(y["pos"] / 1000, y["depth"], lw=1.4, color=SERIES[k % len(SERIES)],
                        label=g if col == 1 else None)
            if s == "+":
                ax.axvspan(STACK[0] / 1000, STACK[1] / 1000, color="#999999", alpha=0.25, lw=0)
            else:
                ax.axvspan(3_005_230 / 1000, 3_005_455 / 1000, color="#999999", alpha=0.25, lw=0)
            ax.set_ylim(0, None)
            ax.grid(axis="y", color="#e6e6e6", lw=0.6)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            ax.tick_params(labelsize=8)
            proto = ps.loc[ps["study"] == st, "protocol"].iloc[0]
            ax.set_title(f"{st} ({proto}): {'plus strand, tssM3 sense' if s == '+' else 'minus strand, tssM3 antisense'}",
                         loc="left", fontsize=8.5, color="#333333")
        axes[row, 1].legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    for col in range(2):
        axes[-1, col].set_xlabel(f"{CHROM} position (kb)", fontsize=9, color="#333333")
    fig.text(0.07, 0.5, "depth / size factor (group mean, 10 bp bins)", rotation=90, va="center",
             fontsize=9, color="#333333")
    fig.subplots_adjust(top=0.955)
    fig.suptitle("tssM3 interior: plus-strand stack (shaded, left) and minus-strand RNA (shaded, right)",
                 x=0.125, y=0.985, ha="left", fontsize=11)
    fig.savefig(out_dir / "profiles.png", dpi=150, bbox_inches="tight")

    seq = pysam.FastaFile("data/reference/genome.fna")
    stack_seq = seq.fetch(CHROM, STACK[0] - 1, STACK[1])
    as_seq = seq.fetch(CHROM, 3_005_230 - 1, 3_005_455)
    rc = as_seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    g2 = grp.copy()
    for k in g2.columns[3:]:
        g2[k] = g2[k].round(2)
    md = ["# T7: two signals inside tssM3, in all six stranded datasets", "",
          "Signal 1: plus-strand (tssM3-sense) read stack starting at 3,005,146 (GSE287362, solid "
          "surface). Signal 2: minus-strand (tssM3-antisense) peak at ~3,005.2-3,005.5 kb (GSE333645). "
          "Script: `pipeline/t7_signals.py` (definitions in its header). Depths are divided by each "
          "study's size factors: compare within a study, not between studies.", "",
          "## Group means", "",
          "`stack_ratio` = plus-strand depth over the 51-nt stack / just upstream; `stack_5p` = plus "
          "fragments with a 5′ end at 3,005,143-3,005,148. `as_ratio` = minus-strand depth inside "
          "the antisense RNA / its flanks; `as_5p`, `as_3p` = minus fragments with a 5′ end at "
          "3,005,436-3,005,458 / a 3′ end at 3,005,226-236 or 3,005,266-276. NaN = that end is not "
          "observable with this protocol (single-end RF reads show 3′ ends only, single-end FR reads "
          "5′ ends only).", "", g2.to_markdown(index=False), "",
          "## Most common RNA ends (fragments, summed per group)", "",
          en.drop(columns=["protocol"]).to_markdown(index=False), "",
          "## Does the antisense RNA follow PP_2628 or the read-through level?", "",
          "Spearman correlation across the samples of each study (descriptive; n is small).", "",
          cor.round(2).to_markdown(index=False), "",
          "## Sequences", "",
          f"- Stack, plus strand 3,005,146-3,005,196 (5′→3′): `{stack_seq}`",
          f"- Antisense RNA, minus strand 3,005,455-3,005,230 (5′→3′): `{rc}`", "",
          "Per sample: `per_sample.tsv`; ends: `ends.tsv`; figure: `profiles.png`. Interpretation: "
          "`NOTES.md`.", ""]
    (out_dir / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

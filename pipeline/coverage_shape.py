#!/usr/bin/env python3
"""T10 — reading an unstranded library by coverage shape instead of strand.

HNS_protein is unstranded, so its K3 signal cannot be split into sense and antisense. Position
can still be used. Over tssM3 (PP_2627, 3,003,420-3,007,040, + strand) the two known antisense
sources sit at fixed places:

  * PP_2628 read-through (T3): minus-strand coverage from PP_2628 (3,007,118-3,008,971) crossing
    the 77 bp gap onto the tssM3 3' end, fading within ~1 kb.
  * the ~200 nt antisense RNA (T7): 3,005,230-3,005,455.

Neither reaches the tssM3 5' half. So the share of a gene's coverage that falls in the 5' window
is low when the coverage is antisense and high when it is sense -- and that share can be measured
without knowing the strand.

The statistic is `r53` = log2(mean depth over the tssM3 5' window / mean depth over its 3' kb),
measured strand-blind in every study. In the stranded studies the true sense share of tssM3 is
also known from the counts, which calibrates it; HNS_protein is then placed on that calibration.
The calibration is at the same time the validation the task asks for: a statistic that did not
separate the known antisense groups (GSE281821 ppGpp0, GSE149827 evolved, GSE214391 selenite)
from the known sense ones would not be trustworthy on HNS_protein either.

A second statistic, `f5` (the share of all tssM3 coverage that falls in the 5' window), is kept
because it fails instructively: the GSE287362 solid-surface groups are ~90 % sense but their
coverage is one 51 nt stack (T7), so `f5` reads them as antisense-like. `r53` uses only the two
clean windows and is not disturbed by it. Read `r53`, not `f5`.

Per contrast it also splits the coverage *gain* into the same windows, so a rise confined to the
3' kb or to the antisense RNA can be told from one that lifts the whole gene body.

Outputs (results/controls/shape/): per_sample.tsv, per_group.tsv, per_contrast.tsv,
calibration.png, SHAPE.md

Usage:  /opt/t6ss-venv/bin/python pipeline/coverage_shape.py
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pysam  # noqa: E402

CHROM = "NC_002947.4"
TSSM3 = (3_003_420, 3_007_040)
PP_2628_SPAN = (3_007_118, 3_008_971)
REGION = (2_984_000, 3_009_500)            # all of K3 plus PP_2628, for the per-gene check
K3_RANGE = (2610, 2628)
# windows inside tssM3; 'stack' is the GSE287362-only sense pile-up of T7, kept out of w5
WINDOWS = {
    "w5_tssM3_5prime": (3_003_420, 3_005_100),      # no known antisense source reaches here
    "stack_3005146":   (3_005_101, 3_005_229),
    "asRNA":           (3_005_230, 3_005_455),      # the ~200 nt antisense RNA (T7)
    "w_mid":           (3_005_456, 3_006_099),
    "w3_tssM3_3prime": (3_006_100, 3_007_040),      # PP_2628 read-through footprint (T3)
}
# T7 located the antisense RNA by its ends: 5' (the higher coordinate, it is on the - strand)
# at 3,005,438 and 3,005,451-456; 3' (the lower coordinate) at 3,005,229-233 and 3,005,270-273.
# A library that holds the same molecule should put fragment ends there. Windows are +-2 bp.
ASRNA_WINDOW = (3_005_150, 3_005_520)
ASRNA_LEN = (100, 350)
T7_END_HI = set(range(3_005_436, 3_005_441)) | set(range(3_005_449, 3_005_459))
T7_END_LO = set(range(3_005_227, 3_005_236)) | set(range(3_005_268, 3_005_276))

# The tssM3 windows above cover one gene. The internal-promoter hypothesis is about the 326 bp
# divergent gap between the two units and about unit B as a whole, so those are measured too.
K3_GAP = (3_000_996, 3_001_321)          # PP_2624 ends 3,000,995 (-); PP_2625 starts 3,001,322 (+)
UNIT_B_SLICES = 5

F5_PARTS = ["w5_tssM3_5prime", "stack_3005146", "asRNA", "w_mid", "w3_tssM3_3prime"]
MIN_MAPQ = 10
OUT = Path("results/controls/shape")
SERIES = ["#257de0", "#f47230", "#00b894"]

# Contrasts to score. Verdict = what the strand information already says about tssM3 (T2/T3/T9);
# 'unknown' is what this test is for. Groups are the group labels in results/<study>/samples.tsv.
CONTRASTS = [
    ("GSE281821", "ppGpp0_mutant", "WT_KT2440tel", "antisense (T3 read-through)"),
    ("GSE149827", "Evolved_glucose_M9", "WT_glucose_M9_external_reference",
     "antisense (T2 P016)"),
    ("GSE214391", "Selenite_1mM_1h", "LB_control", "antisense (T2 P021)"),
    ("GSE118554", "Citrate_sole_carbon", "Glucose_sole_carbon_control", "antisense (T2 P013)"),
    ("GSE333645", "RBDO", "Gluconate", "antisense (T4)"),
    ("GSE322955", "M9_glucose_NaCl", "M9_glucose", "sense (T9 P031, +1.32)"),
    ("GSE287362", "Solid_surface_M9_citrate_24h", "Liquid_M9_citrate_24h_control",
     "sense, but a 51 nt stack (T2 P026)"),
    ("ALE", "galETKM_A6", "xylD_A1+xylD_A2+xylD_A3+xylD_A4", "unknown (T10 L3)"),
    ("ALE", "galETKM_A6", "galETKM_A5+galETKM_A8", "unknown (T10 L1)"),
    ("HNS_protein", "turA_pCAR1", "WT_pCAR1", "unknown, unstranded (T10 H1)"),
    ("HNS_protein", "turA_noplasmid", "WT_noplasmid", "unknown, unstranded (T10 H2)"),
    ("HNS_protein", "WT_pCAR1", "WT_noplasmid", "unknown, unstranded (T10 H3)"),
    ("HNS_protein", "turA_pCAR1", "WT_noplasmid", "unknown, unstranded (T10 H4 = João's HNS1)"),
]


def study_call(st: str) -> str | None:
    f = Path("results") / st / "strandedness_call.txt"
    return f.read_text().strip() if f.exists() else None


def layout(st: str) -> str:
    f = Path("results") / st / "counts/layout.txt"
    return f.read_text().strip() if f.exists() else "PAIRED"


def counted_samples(st: str, call: str) -> list[str]:
    """Sample ids the study's count table actually holds."""
    f = Path("results") / st / f"counts/fc_s{call}.txt"
    if not f.exists():
        return []
    head = pd.read_csv(f, sep="\t", comment="#", nrows=0)
    return [Path(c).name.removesuffix(".bam") for c in head.columns if c.endswith(".bam")]


def size_factors(st: str, call: str, ids: list[str]) -> pd.Series:
    """Median-of-ratios over the study's own count table, as in readthrough.py."""
    fc = pd.read_csv(Path("results") / st / f"counts/fc_s{call}.txt", sep="\t", comment="#",
                     low_memory=False).set_index("Geneid")
    cols = {Path(c).name.removesuffix(".bam"): c for c in fc.columns if c.endswith(".bam")}
    c = fc[[cols[i] for i in ids]].astype(float)
    c.columns = ids
    c = c[(c > 0).all(axis=1)]
    lg = np.log(c)
    return np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))


def k3_genes() -> dict:
    """old_locus_tag -> (start, end, strand) for PP_2610..PP_2628, from the GFF."""
    out = {}
    for line in open("data/reference/annotation.gff"):
        f = line.rstrip("\n").split("\t")
        if len(f) != 9 or f[2] not in ("gene", "pseudogene") or f[0] != CHROM:
            continue
        m = re.search(r"old_locus_tag=(PP_\d{4})", f[8])
        if m and K3_RANGE[0] <= int(m.group(1)[3:]) <= K3_RANGE[1]:
            out[m.group(1)] = (int(f[3]), int(f[4]), f[6])
    return out


def depth_profile(bam: Path, paired: bool) -> np.ndarray:
    """Strand-blind per-base fragment depth over REGION, 1-based inclusive.
    Paired: span of a proper pair (both mates MAPQ >= 10). Single: the read's own span."""
    lo, hi = REGION
    dep = np.zeros(hi - lo + 1, dtype=np.int64)

    def add(L, R):
        a, b = max(L, lo), min(R, hi)
        if a <= b:
            dep[a - lo:b - lo + 1] += 1

    with pysam.AlignmentFile(str(bam)) as fh:
        if paired:
            mates: dict[str, list] = {}
            for rd in fh.fetch(CHROM, lo - 1001, hi + 1000):
                if rd.is_secondary or rd.is_supplementary or rd.is_unmapped or not rd.is_proper_pair:
                    continue
                mates.setdefault(rd.query_name, []).append(rd)
            for pair in mates.values():
                if len(pair) != 2 or min(r.mapping_quality for r in pair) < MIN_MAPQ:
                    continue
                add(min(r.reference_start for r in pair) + 1, max(r.reference_end for r in pair))
        else:
            for rd in fh.fetch(CHROM, lo - 1001, hi + 1000):
                if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
                    continue
                if rd.mapping_quality < MIN_MAPQ:
                    continue
                add(rd.reference_start + 1, rd.reference_end)
    return dep


def asrna_ends(bam: Path, strand_of=None) -> dict:
    """How often fragment ends in the antisense-RNA window fall on the T7 ends.

    Paired-end only: in a single-end library a read end is where the read stops, not where the
    RNA does. Fragments must lie inside the window, so an end is the molecule's own end and not
    the window edge. Chance level is the share of the window the end sets cover."""
    lo, hi = ASRNA_WINDOW
    n = m_hi = m_lo = m_both = 0
    lens: list[int] = []
    split = {k: [0, 0, 0, 0] for k in ("plus", "minus")}   # n, hi, lo, both
    with pysam.AlignmentFile(str(bam)) as fh:
        mates: dict[str, list] = {}
        for rd in fh.fetch(CHROM, lo - 801, hi + 800):
            if rd.is_secondary or rd.is_supplementary or rd.is_unmapped or not rd.is_proper_pair:
                continue
            mates.setdefault(rd.query_name, []).append(rd)
        for pair in mates.values():
            if len(pair) != 2 or min(r.mapping_quality for r in pair) < MIN_MAPQ:
                continue
            a_, b_ = min(r.reference_start for r in pair) + 1, max(r.reference_end for r in pair)
            if a_ < lo or b_ > hi or not (ASRNA_LEN[0] <= b_ - a_ <= ASRNA_LEN[1]):
                continue
            n += 1
            lens.append(b_ - a_)
            h, l = b_ in T7_END_HI, a_ in T7_END_LO
            m_hi += h
            m_lo += l
            m_both += h and l
            if strand_of is not None:
                k = strand_of(pair)
                if k is not None:
                    c = split[k]
                    c[0] += 1
                    c[1] += h
                    c[2] += l
                    c[3] += h and l
    pct = lambda k: round(100 * k / n, 1) if n else np.nan      # noqa: E731
    out = {"n_fragments": n, "hi_end_T7_%": pct(m_hi), "lo_end_T7_%": pct(m_lo),
           "both_ends_T7_%": pct(m_both),
           "median_length": int(np.median(lens)) if lens else np.nan}
    for k, (nn, hh, ll, bb) in split.items():
        out[f"n_{k}"] = nn
        out[f"{k}_hi_%"] = round(100 * hh / nn, 1) if nn else np.nan
        out[f"{k}_lo_%"] = round(100 * ll / nn, 1) if nn else np.nan
        out[f"{k}_both_%"] = round(100 * bb / nn, 1) if nn else np.nan
    return out


def fragment_strand(call: str):
    """A function that says which genome strand a proper pair came from, or None if the library
    does not know. For -s 2 (RF) read 2 is on the transcript's own strand; for -s 1 (FR) read 1
    is. 'plus'/'minus' are genome strands, so for tssM3 (+) 'minus' means antisense."""
    if call not in ("1", "2"):
        return None

    def of(pair):
        rd = next((r for r in pair if (r.is_read2 if call == "2" else r.is_read1)), None)
        if rd is None:
            return None
        return "minus" if rd.is_reverse else "plus"
    return of


def sense_share(st: str, call: str, ids: list[str]) -> dict:
    """True sense share of tssM3 per sample, from the stranded count tables. {} if unstranded."""
    if call not in ("1", "2"):
        return {}
    anti = "2" if call == "1" else "1"
    out = {}
    for s_set, key in ((call, "sense"), (anti, "antisense")):
        fc = pd.read_csv(Path("results") / st / f"counts/fc_s{s_set}.txt", sep="\t", comment="#",
                         low_memory=False).set_index("Geneid")
        lt = next(i for i, v in fc["old_locus_tag"].astype(str).items()
                  if "PP_2627" in v.split(","))
        cols = {Path(c).name.removesuffix(".bam"): c for c in fc.columns if c.endswith(".bam")}
        out[key] = {i: float(fc.loc[lt, cols[i]]) for i in ids if i in cols}
    return {i: (out["sense"][i] / (out["sense"][i] + out["antisense"][i])
                if out["sense"][i] + out["antisense"][i] else np.nan) for i in out["sense"]}


def gene_sense_shares(st: str, call: str, ids: list[str], genes: dict) -> dict:
    """(gene, sample) -> true sense share, from the stranded count tables. {} if unstranded."""
    if call not in ("1", "2"):
        return {}
    anti = "2" if call == "1" else "1"
    tab = {}
    for s_set, key in ((call, "sense"), (anti, "antisense")):
        fc = pd.read_csv(Path("results") / st / f"counts/fc_s{s_set}.txt", sep="\t", comment="#",
                         low_memory=False).set_index("Geneid")
        cols = {Path(c).name.removesuffix(".bam"): c for c in fc.columns if c.endswith(".bam")}
        lmap = {}
        for lt, v in fc["old_locus_tag"].astype(str).items():
            for t in v.split(","):
                lmap.setdefault(t.strip(), lt)
        tab[key] = (fc, cols, lmap)
    out = {}
    for g in genes:
        lt = tab["sense"][2].get(g)
        if lt is None:
            continue
        for i in ids:
            se = float(tab["sense"][0].loc[lt, tab["sense"][1][i]])
            an = float(tab["antisense"][0].loc[lt, tab["antisense"][1][i]])
            out[(g, i)] = se / (se + an) if se + an else np.nan
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    # every study that has been counted contributes calibration points, not only the ones that
    # have a contrast in this file: GSE85475 was silently absent while being the widest-ranging
    # stranded study in the repository
    studies = sorted({f.parent.name for f in Path("results").glob("*/strandedness_call.txt")
                      if (f.parent / "counts/fc_s0.txt").exists()}
                     | {c[0] for c in CONTRASTS})
    GENES = k3_genes()
    rows, grows, erows = [], [], []
    for st in studies:
        # studies processed before run_studies.sh existed keep their sheet in config/
        sheet = next((f for f in (Path("results") / st / "samples.tsv",
                                  Path("config") / f"{st}_samples.tsv") if f.exists()), None)
        call = study_call(st)
        if sheet is None or call is None:
            print(f"  skip {st}: not counted yet")
            continue
        sam = pd.read_csv(sheet, sep="\t", dtype=str).set_index("sample")
        # a sample needs both a BAM and a column in the study's count table: while a study is
        # being extended its sheet already lists samples the counts do not have yet
        counted = set(counted_samples(st, call))
        ids = [s for s in sam.index
               if (Path("data/bam") / st / f"{s}.bam").exists() and s in counted]
        if not ids:
            print(f"  skip {st}: no BAMs counted yet")
            continue
        late = [s for s in sam.index if s not in ids]
        if late:
            print(f"  {st}: {len(late)} sample(s) not counted yet, left out: {', '.join(late)}")
        sf = size_factors(st, call, ids)
        share = sense_share(st, call, ids)
        gshare = gene_sense_shares(st, call, ids, GENES)
        paired = layout(st) == "PAIRED"
        for s in ids:
            dep = depth_profile(Path("data/bam") / st / f"{s}.bam", paired)
            r = {"study": st, "sample": s, "group": sam.loc[s, "group"],
                 "call": f"-s {call}", "layout": "PAIRED" if paired else "SINGLE",
                 "size_factor": round(float(sf[s]), 4),
                 "tssM3_sense_share": round(share[s], 4) if s in share else np.nan}
            for name, (a, b) in WINDOWS.items():
                r[name] = round(float(dep[a - REGION[0]:b - REGION[0] + 1].mean() / sf[s]), 4)
            r["PP_2628"] = round(float(
                dep[PP_2628_SPAN[0] - REGION[0]:PP_2628_SPAN[1] - REGION[0] + 1].mean()
                / sf[s]), 4)
            # the divergent gap and unit B, sliced from its 3' end (PP_2610) to its 5' end
            # (PP_2624): a promoter change lifts the whole unit, read-through decays along it
            bstart = min(GENES[g][0] for g in GENES if 2610 <= int(g[3:]) <= 2624)
            bend = max(GENES[g][1] for g in GENES if 2610 <= int(g[3:]) <= 2624)
            mean = lambda lo_, hi_: float(                       # noqa: E731
                dep[lo_ - REGION[0]:hi_ - REGION[0] + 1].mean() / sf[s])
            r["K3_gap_326bp"] = round(mean(*K3_GAP), 4)
            r["K3_unitA"] = round(mean(3_001_322, 3_007_040), 4)
            r["K3_unitB"] = round(mean(bstart, bend), 4)
            step = (bend - bstart + 1) // UNIT_B_SLICES
            for i in range(UNIT_B_SLICES):
                lo_ = bstart + i * step
                hi_ = bend if i == UNIT_B_SLICES - 1 else lo_ + step - 1
                r[f"K3_unitB_{i + 1}of{UNIT_B_SLICES}"] = round(mean(lo_, hi_), 4)
            tot = sum(r[w] * (WINDOWS[w][1] - WINDOWS[w][0] + 1) for w in F5_PARTS)
            w5len = WINDOWS["w5_tssM3_5prime"][1] - WINDOWS["w5_tssM3_5prime"][0] + 1
            r["f5"] = round(r["w5_tssM3_5prime"] * w5len / tot, 4) if tot else np.nan
            r["r53"] = round(float(np.log2((r["w5_tssM3_5prime"] + 0.1)
                                           / (r["w3_tssM3_3prime"] + 0.1))), 4)
            rows.append(r)
            if paired:
                erows.append({"study": st, "sample": s, "group": sam.loc[s, "group"],
                              "call": f"-s {call}",
                              **asrna_ends(Path("data/bam") / st / f"{s}.bam",
                                           strand_of=fragment_strand(call))})
            # same statistic for every K3 gene, on thirds of the gene, to show how far it carries
            for g, (ga, gb, gstrand) in GENES.items():
                if gb - ga + 1 < 300:
                    continue
                k = (gb - ga + 1) // 3
                first = dep[ga - REGION[0]:ga - REGION[0] + k].mean() / sf[s]
                last = dep[gb - REGION[0] - k + 1:gb - REGION[0] + 1].mean() / sf[s]
                w5, w3 = (first, last) if gstrand == "+" else (last, first)
                grows.append({"study": st, "sample": s, "group": sam.loc[s, "group"], "gene": g,
                              "strand": gstrand,
                              "r53": round(float(np.log2((w5 + 0.1) / (w3 + 0.1))), 4),
                              "sense_share": gshare.get((g, s), np.nan)})
            print(f"  {st} {s}: f5 {r['f5']}, sense share {r['tssM3_sense_share']}")
    ps = pd.DataFrame(rows)
    ps.to_csv(OUT / "per_sample.tsv", sep="\t", index=False)

    num = [c for c in ps.columns if ps[c].dtype.kind == "f" and c != "size_factor"]
    pg = ps.groupby(["study", "call", "layout", "group"], as_index=False)[num].mean().round(4)
    pg["n"] = ps.groupby(["study", "call", "layout", "group"]).size().values
    # recompute r53 from the group-mean depths rather than averaging per-sample ratios
    pg["r53"] = np.log2((pg["w5_tssM3_5prime"] + 0.1) / (pg["w3_tssM3_3prime"] + 0.1)).round(4)

    # ---- calibration: how the strand-blind shape tracks the sense share we can see
    cal = pg.dropna(subset=["tssM3_sense_share"]).sort_values("tssM3_sense_share")
    slope = inter = r2 = resid = np.nan
    if len(cal) > 3:
        slope, inter = np.polyfit(cal["r53"], cal["tssM3_sense_share"], 1)
        pred = slope * cal["r53"] + inter
        ss_res = float(((cal["tssM3_sense_share"] - pred) ** 2).sum())
        ss_tot = float(((cal["tssM3_sense_share"] - cal["tssM3_sense_share"].mean()) ** 2).sum())
        r2 = 1 - ss_res / ss_tot if ss_tot else np.nan
        resid = float((cal["tssM3_sense_share"] - pred).std(ddof=2))
    pg["sense_share_from_shape"] = (slope * pg["r53"] + inter).round(3)
    pg.to_csv(OUT / "per_group.tsv", sep="\t", index=False)
    cal = pg.dropna(subset=["tssM3_sense_share"]).sort_values("tssM3_sense_share")
    un = pg[pg["tssM3_sense_share"].isna()]

    # ---- how far the statistic carries: the same test on every K3 gene
    gs = pd.DataFrame(grows)
    gg = gs.groupby(["study", "group", "gene", "strand"], as_index=False)[
        ["r53", "sense_share"]].mean().round(4)
    gcal = []
    for gene, sub in gg.dropna(subset=["sense_share"]).groupby("gene"):
        if len(sub) < 6:
            continue
        gcal.append({"gene": gene, "strand": sub["strand"].iloc[0], "n_groups": len(sub),
                     "spearman": round(float(sub["r53"].corr(sub["sense_share"],
                                                             method="spearman")), 2),
                     "sense_share_min": round(float(sub["sense_share"].min()), 2),
                     "sense_share_max": round(float(sub["sense_share"].max()), 2)})
    gcal = pd.DataFrame(gcal).sort_values("spearman", ascending=False)
    gs.to_csv(OUT / "per_gene_sample.tsv", sep="\t", index=False)
    gcal.to_csv(OUT / "per_gene_calibration.tsv", sep="\t", index=False)

    # ---- per contrast: where the coverage gain sits
    crows = []
    for st, cond, ctrl, known in CONTRASTS:
        def grab(label):
            parts = label.split("+")
            sub = pg[(pg["study"] == st) & (pg["group"].isin(parts))]
            return sub[num].mean() if len(sub) == len(parts) else None
        a, b = grab(cond), grab(ctrl)
        if a is None or b is None:
            print(f"  contrast skipped (groups missing): {st} {cond} vs {ctrl}")
            continue
        r53 = lambda v: float(np.log2((v["w5_tssM3_5prime"] + 0.1) / (v["w3_tssM3_3prime"] + 0.1)))  # noqa: E731
        row = {"study": st, "contrast": f"{cond} vs {ctrl}", "known_tssM3": known,
               "cond_r53": round(r53(a), 2), "ctrl_r53": round(r53(b), 2),
               "cond_sense_share": round(a["tssM3_sense_share"], 3),
               "ctrl_sense_share": round(b["tssM3_sense_share"], 3),
               "cond_sense_from_shape": round(slope * r53(a) + inter, 2),
               "ctrl_sense_from_shape": round(slope * r53(b) + inter, 2)}
        extra = [c for c in ("PP_2628", "K3_gap_326bp", "K3_unitA", "K3_unitB")
                 if c in a.index] + [c for c in a.index if c.startswith("K3_unitB_")]
        for w in F5_PARTS + extra:
            row[f"gain_{w}"] = round(float(np.log2((a[w] + 0.1) / (b[w] + 0.1))), 3)
        row["gain_3prime_minus_5prime"] = round(row["gain_w3_tssM3_3prime"]
                                                - row["gain_w5_tssM3_5prime"], 3)
        row["gain_asRNA_minus_5prime"] = round(row["gain_asRNA"]
                                               - row["gain_w5_tssM3_5prime"], 3)
        crows.append(row)
    pc = pd.DataFrame(crows)
    pc.to_csv(OUT / "per_contrast.tsv", sep="\t", index=False)

    # ---- is the molecule in the antisense-RNA window the one T7 described?
    pe = pd.DataFrame(erows)
    pe.to_csv(OUT / "asrna_ends.tsv", sep="\t", index=False)

    wlen = ASRNA_WINDOW[1] - ASRNA_WINDOW[0] + 1
    c_both = (100 * len(T7_END_HI) / wlen) * (100 * len(T7_END_LO) / wlen) / 100
    # The null is NOT "ends scattered at random over the window". It is "fragments that are not
    # the antisense RNA": tssM3 mRNA passing through. The stranded paired libraries measure both
    # reference rates directly, because there the strand of each fragment is known.
    def wmean(t, col, nc="n_fragments"):
        n = float(t[nc].sum())
        return round(float((t[col].fillna(0) * t[nc]).sum() / n), 1) if n else np.nan

    def pooled(t):
        out = {"n_fragments": int(t["n_fragments"].sum())}
        for c in ("hi_end_T7_%", "lo_end_T7_%", "both_ends_T7_%"):
            out[c] = wmean(t, c)
        for k in ("minus", "plus"):
            out[f"n_{k}"] = int(t[f"n_{k}"].fillna(0).sum())
            out[f"{k}_both_%"] = wmean(t, f"{k}_both_%", f"n_{k}")
        return pd.Series(out)

    pe_st = pe.groupby("study").apply(pooled, include_groups=False).reset_index()
    pe_str = pe[pe["call"] != "-s 0"]
    REF = {}
    for k in ("minus", "plus"):
        n = float(pe_str[f"n_{k}"].fillna(0).sum())
        REF[k] = {c: (round(float((pe_str[f"{k}_{c}_%"].fillna(0)
                                   * pe_str[f"n_{k}"].fillna(0)).sum() / n), 1) if n else np.nan)
                  for c in ("hi", "lo", "both")}
        REF[k]["n"] = int(n)

    def as_fraction(obs, c):
        """Solve obs = f * minus + (1 - f) * plus for f, the antisense share of the window."""
        lo_, hi_ = REF["plus"][c], REF["minus"][c]
        if not np.isfinite(obs) or not np.isfinite(lo_) or not np.isfinite(hi_) or hi_ <= lo_:
            return np.nan
        return round(float(np.clip((obs - lo_) / (hi_ - lo_), 0, 1)), 2)

    pe_st["antisense_share_of_window"] = [as_fraction(v, "both") for v in pe_st["both_ends_T7_%"]]
    # how well does the solved share reproduce the share the strand gives directly? only the
    # stranded studies can answer, and they are the check on what the number means
    pe_st["measured_minus_share"] = [
        round(float(n_m / (n_m + n_p)), 2) if (n_m + n_p) else np.nan
        for n_m, n_p in zip(pe_st["n_minus"].fillna(0), pe_st["n_plus"].fillna(0))]
    chk = pe_st.dropna(subset=["antisense_share_of_window", "measured_minus_share"])
    chk = chk[chk["n_minus"].fillna(0) + chk["n_plus"].fillna(0) > 0]
    solve_err = (chk["antisense_share_of_window"] - chk["measured_minus_share"]).abs()
    # a binomial interval on the unstranded studies' own both-end count, propagated through
    # the mixture, so a single-digit count is not quoted as a point estimate
    span = REF["minus"]["both"] - REF["plus"]["both"]
    pe_st["both_ends_n"] = (pe_st["both_ends_T7_%"] / 100 * pe_st["n_fragments"]).round().astype(
        "Int64")
    se = np.sqrt((pe_st["both_ends_T7_%"] / 100).clip(0, 1)
                 * (1 - (pe_st["both_ends_T7_%"] / 100).clip(0, 1))
                 / pe_st["n_fragments"].replace(0, np.nan)) * 100
    pe_st["share_ci95"] = [
        f"{max(0, v - 1.96 * e / span):.2f} - {min(1, v + 1.96 * e / span):.2f}"
        if np.isfinite(v) and np.isfinite(e) and span > 0 else ""
        for v, e in zip(pe_st["antisense_share_of_window"], se)]
    peg = pe.groupby(["study", "group"]).apply(pooled, include_groups=False).reset_index()
    peg["antisense_share_of_window"] = [as_fraction(v, "both") for v in peg["both_ends_T7_%"]]
    peg.to_csv(OUT / "asrna_ends_per_group.tsv", sep="\t", index=False)
    # per group the same solve is noise: check it against the measured minus share and say so
    pm = peg.dropna(subset=["antisense_share_of_window"]).copy()
    pm["measured"] = [n_m / (n_m + n_p) if (n_m + n_p) else np.nan
                      for n_m, n_p in zip(pm["n_minus"].fillna(0), pm["n_plus"].fillna(0))]
    pm = pm.dropna(subset=["measured"])
    grp_rmse = float(np.sqrt(((pm["antisense_share_of_window"] - pm["measured"]) ** 2).mean())) \
        if len(pm) else np.nan
    grp_clipped = int(((peg["antisense_share_of_window"] == 0)
                       | (peg["antisense_share_of_window"] == 1)).sum())

    # ---- figure
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    ax[0].scatter(cal["r53"], cal["tssM3_sense_share"], c=SERIES[0], s=46, zorder=3,
                  label=f"stranded groups (n = {len(cal)})")
    if np.isfinite(slope):
        xs = np.linspace(pg["r53"].min() - 0.3, pg["r53"].max() + 0.3, 50)
        ax[0].plot(xs, slope * xs + inter, color=SERIES[0], lw=1.2, zorder=2)
        ax[0].fill_between(xs, slope * xs + inter - 2 * resid, slope * xs + inter + 2 * resid,
                           color=SERIES[0], alpha=0.12, zorder=1, lw=0)
    for _, r in un.iterrows():
        ax[0].axvline(r["r53"], color=SERIES[1], lw=1.2, ls="--", zorder=4)
        ax[0].annotate(r["group"], (r["r53"], 0.97), color=SERIES[1], fontsize=7,
                       rotation=90, va="top", ha="right")
    ax[0].set_xlabel("r53 — log2(depth over the tssM3 5′ window / over its 3′ kb), strand-blind")
    ax[0].set_ylabel("true sense share of tssM3\n(from the stranded counts)")
    ax[0].set_title("Calibration: coverage shape predicts the sense share", fontsize=10)
    ax[0].legend(loc="upper left", fontsize=8, frameon=False)
    if np.isfinite(r2):
        rho = cal["tssM3_sense_share"].corr(cal["r53"], method="spearman")
        ax[0].text(0.98, 0.04, f"Spearman {rho:+.2f} · R² {r2:.2f} · band ±2 sd ({resid:.2f})",
                   ha="right", transform=ax[0].transAxes, fontsize=8)
    for i, r in enumerate(pc.itertuples()):
        c = SERIES[1] if "unknown" in r.known_tssM3 else (
            SERIES[2] if r.known_tssM3.startswith("sense") else SERIES[0])
        ax[1].barh(i, r.gain_3prime_minus_5prime, color=c)
    ax[1].set_yticks(range(len(pc)))
    ax[1].set_yticklabels([f"{r.study}: {r.contrast.split(' vs ')[0]}" for r in pc.itertuples()],
                          fontsize=7)
    ax[1].axvline(0, color="#555", lw=0.8)
    ax[1].set_xlabel("log2 gain at the tssM3 3′ kb  minus  gain at its 5′ window")
    ax[1].set_title("Where the coverage gain sits\n(positive = 3′ end only = read-through-like;"
                    " blue known antisense, green known sense, orange unknown)", fontsize=9)
    ax[1].invert_yaxis()
    fig.tight_layout()
    fig.savefig(OUT / "calibration.png", dpi=150)

    md = ["# T10 — reading the unstranded HNS library by coverage shape", "",
          "Strand cannot be recovered from an unstranded library, but position can. Over tssM3 "
          "the two known antisense sources sit at fixed places — PP_2628 read-through on the 3′ "
          "end (T3) and the ~200 nt antisense RNA at 3,005,230-3,005,455 (T7) — and neither "
          "reaches the 5′ half. **r53** = log2(mean depth over the tssM3 5′ window / mean depth "
          "over its 3′ kb), measured **without using strand** in every study, so the stranded "
          "ones calibrate it.", "",
          "Windows (1-based, inclusive): " +
          ", ".join(f"`{k}` {v[0]:,}-{v[1]:,}" for k, v in WINDOWS.items()) +
          f". Fragments are proper pairs (or single reads) with MAPQ >= {MIN_MAPQ}; depth is "
          "divided by each sample's median-of-ratios size factor, so values compare within a "
          "study, not between studies. `r53` is a ratio of two windows in the same sample and "
          "does compare between studies.", "",
          "## Calibration, and what it is worth out of sample", ""]
    # leave one whole study out, refit, predict its groups: the in-sample residual sd is not what
    # a new study would get, and TASKS T10 asked for a held-out check
    loso = []
    for st_out in sorted(cal["study"].unique()):
        tr, te = cal[cal["study"] != st_out], cal[cal["study"] == st_out]
        if len(tr) < 3:
            continue
        sl, it = np.polyfit(tr["r53"], tr["tssM3_sense_share"], 1)
        for _, r in te.iterrows():
            loso.append({"study": st_out, "group": r["group"],
                         "true": round(float(r["tssM3_sense_share"]), 3),
                         "predicted": round(float(sl * r["r53"] + it), 3)})
    loso = pd.DataFrame(loso)
    if len(loso):
        loso["error"] = (loso["predicted"] - loso["true"]).round(3)
        loso.to_csv(OUT / "calibration_loso.tsv", sep="\t", index=False)
    if np.isfinite(r2):
        worst = cal.assign(_e=(slope * cal["r53"] + inter) - cal["tssM3_sense_share"])
        w = worst.loc[worst["_e"].abs().idxmax()]
        md += [f"Over {len(cal)} groups from {cal['study'].nunique()} independent studies, "
               f"spanning sense shares {cal['tssM3_sense_share'].min():.2f}-"
               f"{cal['tssM3_sense_share'].max():.2f}: **Spearman "
               f"{cal['tssM3_sense_share'].corr(cal['r53'], method='spearman'):+.2f}**, "
               f"R² {r2:.2f}, residual sd {resid:.3f} "
               f"(sense share = {slope:.3f} x r53 + {inter:.3f}).", ""]
        if len(loso):
            md += [f"That fit is in-sample. Holding out one whole study at a time and predicting "
                   f"its groups from the other {cal['study'].nunique() - 1} gives mean |error| "
                   f"{loso['error'].abs().mean():.3f} and RMSE "
                   f"{np.sqrt((loso['error'] ** 2).mean()):.3f} over {len(loso)} groups "
                   f"(`calibration_loso.tsv`). That is the figure to read for a new study.", ""]
        md += ["Where it works and where it does not: the statistic separates the "
               "antisense-dominated end cleanly (GSE281821 ppGpp0, GSE149827 evolved, GSE214391 "
               "selenite all sit below r53 = -2.8) and then saturates. Above about r53 = 0.2 it "
               "carries little information: the largest residual in the table is "
               f"**{w['study']} {w['group']}**, truly {w['tssM3_sense_share']:.2f} sense but "
               f"predicted {slope * w['r53'] + inter:.2f}, sitting in the same r53 band as "
               "groups that really are about 0.70. So it is usable over roughly 0.1-0.7, which "
               "is the range the unstranded groups fall in, and it should not be used to call "
               "anything above that.", ""]
    md += [cal[["study", "group", "n", "tssM3_sense_share", "r53", "sense_share_from_shape",
                "f5"]].to_markdown(index=False), ""]
    if len(un):
        md += ["### The unstranded groups, placed on it", "",
               un[["study", "group", "n", "r53", "sense_share_from_shape"]].to_markdown(index=False),
               "", (f"Read with the residual sd, that is an estimated sense share of roughly "
                     f"±{2 * resid:.2f}, and with the leave-one-study-out error "
                     f"±{2 * np.sqrt((loso['error'] ** 2).mean()):.2f} — wide enough that these "
                     f"groups cannot be ordered against each other. What survives the band is "
                     f"that all of them are well under half sense."
                     if np.isfinite(resid) and len(loso) else ""), ""]
    md += ["## Where the coverage gain sits, per contrast", "",
           "`gain_*` are log2 ratios of mean normalised depth, condition over control. A gain "
           "confined to the 3′ kb or to the antisense RNA is read-through-like; one that lifts "
           "the 5′ window as well is sense-like.", "",
           pc[["study", "contrast", "known_tssM3", "gain_w5_tssM3_5prime", "gain_asRNA",
               "gain_w3_tssM3_3prime", "gain_PP_2628", "gain_3prime_minus_5prime"]]
           .to_markdown(index=False), "",
           "### The divergent gap and unit B", "",
           "The windows above are all inside tssM3. The internal-promoter idea is about the "
           f"326 bp gap between the two units ({K3_GAP[0]:,}-{K3_GAP[1]:,}) and about unit B as "
           "a whole, so those are measured too. Unit B is sliced from its 3\u2032 end (PP_2610) "
           "to its 5\u2032 end (PP_2624): a promoter change lifts the slices together, "
           "read-through from the convergent neighbour decays along them. **These gains are strand-blind, and the gap is exactly where they are misleading: the window holds the 3\u2032 end of one transcript and the 5\u2032 end of the other, so a single number over it mixes the two. The same-size window moved into either neighbouring gene gains as much. For the gap, read `../gap/GAP.md`, which splits it by strand; the column here is kept only as the strand-blind view.**", "",
           pc[["study", "contrast", "gain_K3_gap_326bp", "gain_K3_unitA", "gain_K3_unitB"]
              + [c for c in pc.columns if c.startswith("gain_K3_unitB_")]]
           .to_markdown(index=False), "",
           "## How far the statistic carries: every K3 gene", "",
           "The same test was run on thirds of every K3 gene, and correlated against that gene's "
           "own sense share across the stranded groups. It is a genuine test only where the "
           "antisense has a known position. tssM3 is the gene it was designed for, and it is "
           "also the only one that works; for the rest, a strand-blind estimate of the sense "
           "share is not available and the DESeq2 contrasts in `../SUMMARY.md` carry that part. "
           "tssM3 (PP_2627) scores lower here than above because this check splits every "
           "gene into equal thirds, while `r53` uses the windows chosen from where the "
           "read-through and the antisense RNA actually sit.",
           "", gcal.to_markdown(index=False), "",
           "## Caveats", "",
           "- The calibration is for **tssM3 only**, for the reason the table above gives.", "",
           "- It assumes HNS_protein's antisense comes from the same two sources as everywhere "
           "else. PP_2628 is the highest-covered feature of the region there, so read-through is "
           "at least plausible, but this is an inference from position, not a measurement of "
           "strand.", "",
           "- `f5` (the share of tssM3 coverage in the 5′ window) is reported too and should "
           "**not** be read: the GSE287362 solid-surface groups are ~90 % sense yet score low on "
           "it, because their coverage is one 51 nt stack (T7). A localised sense feature looks "
           "antisense-like to `f5`; `r53` avoids that window entirely.", "",
           "## How much of this window is the antisense RNA T7 described?", "",
           "T7 gave the RNA its ends: 5\u2032 (the higher coordinate, it is on the \u2212 strand) "
           "3,005,438 and 3,005,451\u2013456; 3\u2032 3,005,229\u2013233 and 3,005,270\u2013273. "
           "This test takes paired-end fragments lying wholly inside "
           f"{ASRNA_WINDOW[0]:,}\u2013{ASRNA_WINDOW[1]:,} and {ASRNA_LEN[0]}\u2013{ASRNA_LEN[1]} bp "
           "long, and asks how often their ends land on those positions (\u00b12 bp). Single-end "
           "libraries are left out: there a read end is where the read stops, not where the RNA "
           "does.", "",
           "The reference rates come from the stranded libraries, where each fragment's strand "
           "is known, so both ends of the mixture are measured rather than assumed: a "
           f"\u2212-strand (antisense) fragment hits both ends {REF['minus']['both']} % of the "
           f"time (n = {REF['minus']['n']:,}), a +-strand (tssM3 mRNA) fragment "
           f"{REF['plus']['both']} % (n = {REF['plus']['n']:,}). Scattering ends uniformly over "
           f"the window would give {c_both:.2f} %, but that is not the question - the question "
           "is how much of the window is small RNA rather than mRNA passing through, and "
           "`antisense_share_of_window` solves the two-component mixture.", "",
           "**What the solved number actually is.** It is the ANTISENSE share of the window, not "
           "the share that is T7's RNA. The two would be the same only if every minus-strand "
           "fragment there were that RNA, and the stranded studies say they are not: against the "
           "minus share their own strand gives directly, the solve is off by a mean of "
           f"{solve_err.mean():.2f} (max {solve_err.max():.2f}, n = {len(chk)}). The minus-strand "
           "reference pool is itself a mixture of intact antisense RNA and other antisense, so "
           "the number is an upper bound on how much of the window is T7's molecule.", "",
           "**Read the interval, not the point.** The unstranded study rests on a handful of "
           "both-end hits, so a 95 % binomial interval on that count is carried through the "
           "mixture into `share_ci95`.", "",
           pe_st.to_markdown(index=False), "",
           "Per sample: `asrna_ends.tsv`; per group: `asrna_ends_per_group.tsv`.", "",
           f"**`asrna_ends_per_group.tsv` should not be read as an estimate.** Per group the "
           f"same solve has RMSE {grp_rmse:.2f} against the directly measured minus share over "
           f"the {len(pm)} stranded groups, and {grp_clipped} of {len(peg)} rows are clipped at "
           f"0 or 1. Only the per-study table above carries enough fragments.", "",
           "Tables: `per_sample.tsv`, `per_group.tsv`, `per_contrast.tsv`, `asrna_ends.tsv`. "
           "Figure: `calibration.png`.", ""]
    (OUT / "SHAPE.md").write_text("\n".join(md))
    print(f"[shape] {len(ps)} samples, {len(pg)} groups, {len(pc)} contrasts -> {OUT}/SHAPE.md")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Collect QC, strandedness and DE results into OUT/SUMMARY.md and OUT/t6ss_comparison.tsv.

Usage: summarize.py OUT_DIR SAMPLES_TSV TARGETS_TSV
Expects OUT/strandedness_call.txt, OUT/de/de_s0.tsv, OUT/de/de_s<call>.tsv,
OUT/de/de_s<call>_Q10.tsv, OUT/qc/*, OUT/counts/*.summary, OUT/counts/fc_s{1,2}.txt.

Besides the tables, SUMMARY.md lists the K2/K3 genes whose significance (padj < 0.05) or
direction (sign of log2FC) changed between s0 and s<call>, and between s<call> and
s<call>_Q10, and gives per-gene sense / antisense pair counts (stranded libraries only).
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# T6SS clusters by legacy locus range (inclusive). See CLAUDE.md.
CLUSTERS = {"K1": (3088, 3110), "K2": (4071, 4085), "K3": (2610, 2627)}
PARALOGS = {"PP_4082": "hcp2", "PP_2615": "hcp3"}
ALPHA = 0.05
REPRO_TOL = 0.2          # |log2FC(s0) - prev_indep_s0_log2fc| worth a closer look (docs/TASKS.md)
MIN_ALIGN = 90.0         # flag samples below this Bowtie2 overall alignment rate (%)


def fc_raw(path: Path) -> pd.DataFrame:
    """Raw pair counts (genes x samples) from a featureCounts table."""
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return m


def changes(df: pd.DataFrame, a: str, b: str) -> pd.DataFrame:
    """Genes whose significance (padj < ALPHA) or log2FC sign differs between runs a and b.
    Untested genes (padj NaN) count as not significant."""
    sa = df[f"padj_{a}"].lt(ALPHA)
    sb = df[f"padj_{b}"].lt(ALPHA)
    fa, fb = df[f"log2fc_{a}"], df[f"log2fc_{b}"]
    flip = fa.notna() & fb.notna() & (np.sign(fa) != np.sign(fb))
    sig = sa != sb
    out = df.loc[sig | flip, ["cluster", "gene", "old_locus_tag", f"log2fc_{a}", f"padj_{a}",
                              f"log2fc_{b}", f"padj_{b}"]].copy()
    what = []
    for i in out.index:
        w = []
        if sig[i]:
            w.append(f"significance {'gained' if sb[i] else 'lost'}")
        if flip[i]:
            w.append("direction flipped")
        what.append("; ".join(w))
    out["change"] = what
    return out


def cluster_of(tag: str) -> str:
    m = re.fullmatch(r"PP_(\d{4})", str(tag))
    if not m:
        return ""
    n = int(m.group(1))
    return next((k for k, (lo, hi) in CLUSTERS.items() if lo <= n <= hi), "")


def is_paired(out: Path, sample: str) -> bool:
    """Paired-end if flagstat reports reads 'paired in sequencing' (True when flagstat is missing)."""
    fs = out / f"qc/{sample}.flagstat.txt"
    if not fs.exists():
        return True
    m = re.search(r"^(\d+) \+ \d+ paired in sequencing", fs.read_text(), re.M)
    return bool(m and int(m.group(1)) > 0)


def qc_table(out: Path, ids: list[str], call: str) -> pd.DataFrame:
    rows = []
    summ = {s: pd.read_csv(out / f"counts/fc_s{s}.txt.summary", sep="\t", index_col=0)
            for s in sorted({"0", call})}
    for s, df in summ.items():
        df.columns = [Path(c).name.removesuffix(".bam") for c in df.columns]
    for i in ids:
        r = {"sample": i}
        paired = is_paired(out, i)
        # one fastp JSON per run: qc/<ID>.fastp.json (one run) or qc/<ID>.<RUN>.fastp.json
        js = sorted(out.glob(f"qc/{i}.fastp.json")) or sorted(out.glob(f"qc/{i}.*.fastp.json"))
        if js:
            sm = [json.loads(f.read_text())["summary"] for f in js]
            raw = sum(j["before_filtering"]["total_reads"] for j in sm)
            trm = sum(j["after_filtering"]["total_reads"] for j in sm)
            if paired:
                r["read_pairs_raw"], r["read_pairs_trimmed"] = raw // 2, trm // 2
            else:
                r["reads_raw"], r["reads_trimmed"] = raw, trm
            if len(js) > 1:
                r["runs"] = len(js)
        bl = out / f"qc/{i}.bowtie2.log"
        if bl.exists():
            txt = bl.read_text()
            m = re.search(r"([\d.]+)% overall alignment rate", txt)
            r["bowtie2_overall_%"] = float(m.group(1)) if m else np.nan
            if paired:
                m = re.search(r"\(([\d.]+)%\) aligned concordantly exactly 1 time", txt)
                r["concordant_1x_%"] = float(m.group(1)) if m else np.nan
            else:
                m = re.search(r"\(([\d.]+)%\) aligned exactly 1 time", txt)
                r["aligned_1x_%"] = float(m.group(1)) if m else np.nan
        for s, df in summ.items():
            tot = df[i].sum()
            r[f"assigned_s{s}_%"] = round(100 * df.loc["Assigned", i] / tot, 2) if tot else np.nan
        rows.append(r)
    return pd.DataFrame(rows).set_index("sample")


def main() -> None:
    out, samples, targets = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    meta = pd.read_csv(samples, sep="\t", dtype=str).set_index("sample")
    ids = list(meta.index)
    call = (out / "strandedness_call.txt").read_text().strip()
    lab, labq = f"s{call}", f"s{call}_Q10"

    de = {k: pd.read_csv(out / f"de/de_{k}.tsv", sep="\t", index_col=0, low_memory=False)
          for k in dict.fromkeys(["s0", lab, labq])}
    base = de[lab]
    tgt = pd.read_csv(targets, sep="\t", dtype={"old_locus_tag": str})
    # sense / antisense raw pair counts (only meaningful for a stranded call)
    sense = anti = None
    if call in ("1", "2"):
        sense = fc_raw(out / f"counts/fc_s{call}.txt")
        anti = fc_raw(out / f"counts/fc_s{'2' if call == '1' else '1'}.txt")

    # all genes in K1/K2/K3 ranges + every listed target
    b = base.reset_index()
    b["old_locus_tag"] = b["old_locus_tag"].astype(str).str.split(",")   # a few genes list 2 tags
    by_old = b.explode("old_locus_tag").set_index("old_locus_tag")
    keep_old = set(tgt["old_locus_tag"]) | {t for t in by_old.index.dropna() if cluster_of(t)}
    rows = []
    for old in sorted(keep_old, key=lambda t: (cluster_of(t) or "Z", t)):
        t = tgt[tgt["old_locus_tag"] == old]
        r = {"old_locus_tag": old, "cluster": cluster_of(old),
             "gene": t["gene"].iloc[0] if len(t) else "",
             "system": t["system"].iloc[0] if len(t) else ""}
        if old in by_old.index:
            g = by_old.loc[[old]].iloc[0]
            r.update(locus_tag=g["locus_tag"], name_gff=g.get("Name", ""),
                     biotype=g.get("gene_biotype", ""), strand=g.get("Strand", ""))
            for k, d in de.items():
                d2 = d.loc[g["locus_tag"]]
                r[f"log2fc_{k}"] = d2["log2FoldChange"]
                r[f"padj_{k}"] = d2["padj"]
            r[f"baseMean_{lab}"] = de[lab].loc[g["locus_tag"], "baseMean"]
            raw = de[lab].loc[g["locus_tag"], [f"raw_{i}" for i in ids]].sum()
            rawq = de[labq].loc[g["locus_tag"], [f"raw_{i}" for i in ids]].sum()
            r["raw_total"] = raw
            r["raw_total_s0"] = de["s0"].loc[g["locus_tag"], [f"raw_{i}" for i in ids]].sum()
            r["mapq10_retained_%"] = round(100 * rawq / raw, 1) if raw else np.nan
            if sense is not None:
                se = int(sense.loc[g["locus_tag"], ids].sum())
                an = int(anti.loc[g["locus_tag"], ids].sum())
                r["sense_raw"], r["antisense_raw"] = se, an
                r["antisense_%"] = round(100 * an / (se + an), 1) if se + an else np.nan
        else:
            r["locus_tag"] = "NOT IN GFF"
        if len(t):
            r["prev_indep_s0_log2fc"] = t["prev_indep_s0_log2fc"].iloc[0]
            r["prev_geo_log2fc"] = t["prev_geo_log2fc"].iloc[0]
        rows.append(r)
    comp = pd.DataFrame(rows)
    comp.to_csv(out / "t6ss_comparison.tsv", sep="\t", index=False, float_format="%.4g")

    # reproduction of the earlier -s 0 run
    rep = comp.dropna(subset=["prev_indep_s0_log2fc", "log2fc_s0"]).copy()
    rep["diff"] = (rep["log2fc_s0"] - rep["prev_indep_s0_log2fc"]).abs()
    rep_big = rep[rep["diff"] > REPRO_TOL]

    qc = qc_table(out, ids, call)
    low = qc.index[qc["bowtie2_overall_%"] < MIN_ALIGN].tolist() \
        if "bowtie2_overall_%" in qc.columns else []
    strand = pd.read_csv(out / "strandedness.tsv", sep="\t", index_col=0)

    # hcp2 / hcp3 per-sample raw counts, all reads vs MAPQ>=10
    hp = []
    for old, nm in PARALOGS.items():
        if old not in by_old.index:
            continue
        lt = by_old.loc[[old], "locus_tag"].iloc[0]
        for i in ids:
            hp.append({"gene": nm, "sample": i, "group": meta.loc[i, "group"],
                       "raw_all": int(de[lab].loc[lt, f"raw_{i}"]),
                       "raw_mapq10": int(de[labq].loc[lt, f"raw_{i}"])})
    hp = pd.DataFrame(hp)

    cols = ["cluster", "gene", "old_locus_tag", "biotype", "strand", f"baseMean_{lab}",
            "prev_indep_s0_log2fc", "log2fc_s0", "padj_s0", f"log2fc_{lab}", f"padj_{lab}",
            f"log2fc_{labq}", f"padj_{labq}", "mapq10_retained_%", "antisense_%"]
    cols = list(dict.fromkeys(c for c in cols if c in comp.columns))
    core = comp[comp["cluster"].isin(["K2", "K3"]) | comp["old_locus_tag"].isin(PARALOGS)]
    ch_strand = changes(core, "s0", lab) if lab != "s0" else core.iloc[0:0]
    ch_q10 = changes(core, lab, labq)
    sa_cols = [c for c in ["cluster", "gene", "old_locus_tag", "strand", "raw_total_s0",
                           "sense_raw", "antisense_raw", "antisense_%"] if c in core.columns]
    sa_tab = core[sa_cols].copy()
    for c in ("raw_total_s0", "sense_raw", "antisense_raw"):
        if c in sa_tab.columns:
            sa_tab[c] = sa_tab[c].round().astype("Int64")       # integers, not 1.5e+03

    def md_or(df: pd.DataFrame, empty: str) -> str:
        return df.to_markdown(index=False, floatfmt=".3g") if len(df) else empty

    label = {"0": "unstranded", "1": "forward stranded", "2": "reverse stranded (RF / dUTP)"}[call]
    md = [f"# {out.name} recount summary", "",
          f"Strandedness call: **-s {call}** ({label})", "",
          "## Strandedness (featureCounts assigned pairs)", "",
          strand.astype(object).to_markdown(), "",          # object: keep integers unrounded
          "## QC", "", qc.astype(object).to_markdown(), "",
          (f"Samples below {MIN_ALIGN:g} % overall alignment: {', '.join(low)}" if low else
           f"All samples at or above {MIN_ALIGN:g} % overall alignment."), "",
          "## Reproduction of the earlier Colab run (-s 0, prev_indep_s0_log2fc)", "",
          "Expected: small differences only (pseudogenes are now counted, which shifts size factors "
          "slightly). A large difference means something else changed.", "",
          f"Targets compared: {len(rep)}; max |log2FC difference|: "
          f"{rep['diff'].max():.3f}; median: {rep['diff'].median():.3f}" if len(rep) else
          "No overlapping targets to compare.", "",
          f"Targets with |difference| > {REPRO_TOL}:", "",
          md_or(rep_big[["gene", "old_locus_tag", "prev_indep_s0_log2fc", "log2fc_s0", "padj_s0",
                         "diff"]].sort_values("diff", ascending=False), "none"), "",
          "## K2 / K3 genes", "", core[cols].to_markdown(index=False, floatfmt=".3g"), "",
          f"### Significance (padj < {ALPHA}) or direction changed: s0 -> {lab}", "",
          md_or(ch_strand, "none"), "",
          f"### Significance or direction changed: {lab} -> {labq} (MAPQ >= 10)", "",
          md_or(ch_q10, "none"), "",
          "### Sense / antisense raw pair counts (sum over all samples)", "",
          (md_or(sa_tab, "n/a") if "sense_raw" in core.columns else
           "n/a (library called unstranded)"), "",
          "## hcp2 / hcp3 raw pair counts: all vs MAPQ >= 10", "",
          hp.to_markdown(index=False) if len(hp) else "n/a", "",
          "Full table: `t6ss_comparison.tsv`; per-gene DE tables: `de/`."
          + (" Follow-up checks (pipeline/strand_checks.py): `checks/`."
             if (out / "checks").is_dir() else "")
          + (" Interpretation: `NOTES.md`." if (out / "NOTES.md").exists() else ""), ""]
    (out / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

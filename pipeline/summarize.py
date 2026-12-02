#!/usr/bin/env python3
"""Collect QC, strandedness and DE results into OUT/SUMMARY.md and OUT/t6ss_comparison.tsv.

Usage: summarize.py OUT_DIR SAMPLES_TSV TARGETS_TSV
Expects OUT/strandedness_call.txt, OUT/de/de_s0.tsv, OUT/de/de_s<call>.tsv,
OUT/de/de_s<call>_Q10.tsv, OUT/qc/*, OUT/counts/*.summary.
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


def cluster_of(tag: str) -> str:
    m = re.fullmatch(r"PP_(\d{4})", str(tag))
    if not m:
        return ""
    n = int(m.group(1))
    return next((k for k, (lo, hi) in CLUSTERS.items() if lo <= n <= hi), "")


def qc_table(out: Path, ids: list[str], call: str) -> pd.DataFrame:
    rows = []
    summ = {s: pd.read_csv(out / f"counts/fc_s{s}.txt.summary", sep="\t", index_col=0)
            for s in sorted({"0", call})}
    for s, df in summ.items():
        df.columns = [Path(c).name.removesuffix(".bam") for c in df.columns]
    for i in ids:
        r = {"sample": i}
        fj = out / f"qc/{i}.fastp.json"
        if fj.exists():
            j = json.loads(fj.read_text())["summary"]
            r["read_pairs_raw"] = j["before_filtering"]["total_reads"] // 2
            r["read_pairs_trimmed"] = j["after_filtering"]["total_reads"] // 2
        bl = out / f"qc/{i}.bowtie2.log"
        if bl.exists():
            txt = bl.read_text()
            m = re.search(r"([\d.]+)% overall alignment rate", txt)
            r["bowtie2_overall_%"] = float(m.group(1)) if m else np.nan
            m = re.search(r"\(([\d.]+)%\) aligned concordantly exactly 1 time", txt)
            r["concordant_1x_%"] = float(m.group(1)) if m else np.nan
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
            r["mapq10_retained_%"] = round(100 * rawq / raw, 1) if raw else np.nan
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

    qc = qc_table(out, ids, call)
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
            "prev_indep_s0_log2fc", "log2fc_s0", f"log2fc_{lab}", f"padj_{lab}",
            f"log2fc_{labq}", f"padj_{labq}", "mapq10_retained_%"]
    cols = list(dict.fromkeys(c for c in cols if c in comp.columns))
    core = comp[comp["cluster"].isin(["K2", "K3"]) | comp["old_locus_tag"].isin(PARALOGS)]

    label = {"0": "unstranded", "1": "forward stranded", "2": "reverse stranded (RF / dUTP)"}[call]
    md = [f"# {out.name} recount summary", "",
          f"Strandedness call: **-s {call}** ({label})", "",
          "## Strandedness (featureCounts assigned pairs)", "", strand.to_markdown(), "",
          "## QC", "", qc.to_markdown(), "",
          "## Reproduction of the earlier Colab run (-s 0, prev_indep_s0_log2fc)", "",
          "Expected: small differences only (pseudogenes are now counted, which shifts size factors "
          "slightly). A large difference means something else changed.", "",
          f"Targets compared: {len(rep)}; max |log2FC difference|: "
          f"{rep['diff'].max():.3f}; median: {rep['diff'].median():.3f}" if len(rep) else
          "No overlapping targets to compare.", "",
          "## K2 / K3 genes", "", core[cols].to_markdown(index=False, floatfmt=".3g"), "",
          "## hcp2 / hcp3 raw pair counts: all vs MAPQ >= 10", "",
          hp.to_markdown(index=False) if len(hp) else "n/a", "",
          "Full table: `t6ss_comparison.tsv`; per-gene DE tables: `de/`.", ""]
    (out / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""PyDESeq2 (pinned 0.5.2, as in the earlier Colab run) on one featureCounts table.

Same model as before: design ~group, genes with total count < 10 removed before fitting,
refit_cooks=True, Wald test, no LFC shrinkage. Filtered genes are kept in the output with
empty statistics so that low-count K2/K3 genes are still visible.

Usage:
  deseq2.py --counts results/GSE281821/counts/fc_s2.txt --samples config/GSE281821_samples.tsv \
            --label s2 --out results/GSE281821/de [--ref WT_KT2440tel --alt ppGpp0_mutant]
Writes OUT/de_<label>.tsv
"""
import argparse
from pathlib import Path

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ANNOT = ["Chr", "Start", "End", "Strand", "Length", "old_locus_tag", "Name", "gene_biotype"]


def read_featurecounts(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    bam_cols = [c for c in fc.columns if c.endswith(".bam")]
    counts = fc[bam_cols].astype("int64")
    counts.columns = [Path(c).name.removesuffix(".bam") for c in bam_cols]
    annot = fc[[c for c in ANNOT if c in fc.columns]]
    return annot, counts


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True, type=Path)
    ap.add_argument("--samples", required=True, type=Path)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--ref", default=None, help="reference group (default: group of first sample)")
    ap.add_argument("--alt", default=None, help="tested group (default: the other group)")
    ap.add_argument("--min-total", type=int, default=10)
    ap.add_argument("--design", default="~group",
                    help="design formula; every factor in it must be a column of --samples "
                         "(default ~group, the two-group model used everywhere else)")
    ap.add_argument("--contrast", default=None,
                    help="FACTOR:ALT:REF, for a design with more than one factor "
                         "(default: group, --alt vs --ref)")
    a = ap.parse_args()

    meta = pd.read_csv(a.samples, sep="\t", dtype=str).set_index("sample")
    if a.contrast:
        factor, alt, ref = a.contrast.split(":")
    else:
        factor = "group"
        groups = list(dict.fromkeys(meta["group"]))
        ref = a.ref or groups[0]
        alt = a.alt or next(g for g in groups if g != ref)

    annot, counts = read_featurecounts(a.counts)
    missing = set(meta.index) - set(counts.columns)
    if missing:
        raise SystemExit(f"samples missing from count table: {sorted(missing)}")
    counts = counts[meta.index]                       # sample order = samples.tsv order
    kept = counts.loc[counts.sum(axis=1) >= a.min_total]

    cols = [c for c in meta.columns if c in a.design]
    if factor not in cols:
        cols.append(factor)
    m = meta[cols].copy()
    # the tested factor is ordered so that `ref` is the model's baseline; any other factor in the
    # design keeps the order it appears in with its first level as baseline
    m[factor] = pd.Categorical(m[factor], categories=[ref, alt]
                               + [g for g in dict.fromkeys(meta[factor]) if g not in (ref, alt)])
    for c in cols:
        if c != factor:
            m[c] = pd.Categorical(m[c], categories=list(dict.fromkeys(meta[c])))
    dds = DeseqDataSet(counts=kept.T, metadata=m, design=a.design, refit_cooks=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=[factor, alt, ref])
    st.summary()  # prints the results table
    res = st.results_df

    normed = pd.DataFrame(dds.layers["normed_counts"], index=kept.columns, columns=kept.index).T
    out = annot.join(res, how="left")
    out = out.join(counts.add_prefix("raw_")).join(normed.add_prefix("norm_"), how="left")
    out.insert(0, "contrast", f"{alt}_vs_{ref}")
    out.insert(1, "design", a.design)
    out.index.name = "locus_tag"
    a.out.mkdir(parents=True, exist_ok=True)
    dest = a.out / f"de_{a.label}.tsv"
    out.to_csv(dest, sep="\t", float_format="%.6g")
    sizef = dds.obs["size_factors"].round(4).to_dict()
    print(f"[deseq2:{a.label}] design {a.design}; {factor} {alt} vs {ref}; "
          f"genes tested {len(kept)} of {len(counts)}; "
          f"padj<0.05: {(res['padj'] < 0.05).sum()}; size factors {sizef}")
    print(f"[deseq2:{a.label}] wrote {dest}")


if __name__ == "__main__":
    main()

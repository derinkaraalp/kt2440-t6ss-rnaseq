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
import re
from pathlib import Path

import numpy as np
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
    ap.add_argument("--baseline", action="append", default=[], metavar="FACTOR:LEVEL",
                    help="force a design factor's baseline level, repeatable. Without it a "
                         "factor's baseline is whichever level appears first in --samples, which "
                         "fixes the SIGN of an interaction coefficient on row order")
    ap.add_argument("--coef", default=None,
                    help="test a single design-matrix coefficient by name instead of a pairwise "
                         "contrast - the only way to test an interaction term, e.g. "
                         "--design '~turA + plasmid + turA:plasmid' --coef turA:plasmid")
    a = ap.parse_args()

    raw_meta = pd.read_csv(a.samples, sep="\t", dtype=str)
    # a sample listed twice - the same id in both arms of a contrast, or a copy-paste in the
    # sheet - would silently become a duplicated count column and a meaningless test
    dup = raw_meta["sample"][raw_meta["sample"].duplicated()].unique().tolist()
    if dup:
        raise SystemExit(f"sample listed more than once in {a.samples}: {dup}")
    meta = raw_meta.set_index("sample")
    if "group" in meta.columns:
        overlap = {g: sorted(set(meta.index[meta["group"] == g]))
                   for g in dict.fromkeys(meta["group"])}
        for g1, s1 in overlap.items():
            for g2, s2 in overlap.items():
                both = sorted(set(s1) & set(s2))
                if g1 < g2 and both:
                    raise SystemExit(f"groups {g1!r} and {g2!r} share samples: {both}")
    if a.coef and a.contrast:
        raise SystemExit("--coef and --contrast are alternatives; give one")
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

    # the factors of the design formula, matched as whole words - `c in a.design` is a substring
    # test and would pick up a column whose name happens to be inside another term
    terms = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", a.design.replace("~", " ")))
    cols = [c for c in meta.columns if c in terms]
    if factor not in cols:
        cols.append(factor)
    named = [t for t in terms if t not in set(meta.columns) and t not in ("C", "Q")]
    if named:
        raise SystemExit(f"design {a.design!r} names {named}, which are not columns of {a.samples}")
    m = meta[cols].copy()
    # the tested factor is ordered so that `ref` is the model's baseline; any other factor in the
    # design keeps the order it appears in with its first level as baseline
    m[factor] = pd.Categorical(m[factor], categories=[ref, alt]
                               + [g for g in dict.fromkeys(meta[factor]) if g not in (ref, alt)])
    base_of = dict(b.split(":", 1) for b in a.baseline)
    for f_, lv in base_of.items():
        if f_ not in meta.columns:
            raise SystemExit(f"--baseline {f_}:{lv}: {f_} is not a column of {a.samples}")
        if lv not in set(meta[f_]):
            raise SystemExit(f"--baseline {f_}:{lv}: {lv} is not a level of {f_} "
                             f"({sorted(set(meta[f_]))})")
    for c in cols:
        if c != factor:
            levels = list(dict.fromkeys(meta[c]))
            if c in base_of:
                levels = [base_of[c]] + [x for x in levels if x != base_of[c]]
            m[c] = pd.Categorical(m[c], categories=levels)
    dds = DeseqDataSet(counts=kept.T, metadata=m, design=a.design, refit_cooks=True)
    dds.deseq2()
    if a.coef:
        dm = dds.obsm["design_matrix"].columns.tolist()
        hits = [c for c in dm if c == a.coef] or [c for c in dm if a.coef in c]
        if len(hits) != 1:
            raise SystemExit(f"--coef {a.coef!r} matches {hits or 'nothing'} in {dm}")
        vec = np.array([1.0 if c == hits[0] else 0.0 for c in dm])
        st = DeseqStats(dds, contrast=vec)
        tested = hits[0]
    else:
        st = DeseqStats(dds, contrast=[factor, alt, ref])
        tested = f"{alt}_vs_{ref}"
    st.summary()  # prints the results table
    res = st.results_df

    normed = pd.DataFrame(dds.layers["normed_counts"], index=kept.columns, columns=kept.index).T
    out = annot.join(res, how="left")
    out = out.join(counts.add_prefix("raw_")).join(normed.add_prefix("norm_"), how="left")
    out.insert(0, "contrast", tested)
    out.insert(1, "design", a.design)
    out.index.name = "locus_tag"
    a.out.mkdir(parents=True, exist_ok=True)
    dest = a.out / f"de_{a.label}.tsv"
    out.to_csv(dest, sep="\t", float_format="%.6g")
    sizef = dds.obs["size_factors"].round(4).to_dict()
    print(f"[deseq2:{a.label}] design {a.design}; {tested}; "
          f"genes tested {len(kept)} of {len(counts)}; "
          f"padj<0.05: {(res['padj'] < 0.05).sum()}; size factors {sizef}")
    print(f"[deseq2:{a.label}] wrote {dest}")


if __name__ == "__main__":
    main()

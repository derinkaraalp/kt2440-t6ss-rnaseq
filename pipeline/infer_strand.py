#!/usr/bin/env python3
"""Call library strandedness from featureCounts output at -s 1 and -s 2.

For each BAM: frac_s1 = assigned(-s 1) / (assigned(-s 1) + assigned(-s 2)), counted over
PROTEIN-CODING genes only.

  frac_s1 >= 0.8          -> forward stranded   (featureCounts -s 1)
  frac_s1 <= 0.2          -> reverse stranded   (featureCounts -s 2; dUTP / 'RF')
  0.4 <= frac_s1 <= 0.6   -> unstranded         (featureCounts -s 0)
  anything else           -> ambiguous
All samples must agree; otherwise exit 2 and write nothing to strandedness_call.txt.

Why protein-coding only: rRNA dominates the assigned reads of several studies here (82 % of
SRX2012748, 92-95 % of GSE118554), and rRNA's strand assignment is not informative - the operons
are long, highly expressed and overlap other features, so a library whose mRNA is cleanly
stranded can still come out near 0.5 on all features. GSE85475's SRX2012748 is exactly that
case: frac_s1 is 0.5242 over all features and 0.0373 over protein-coding genes, against
0.0372-0.0671 for the other eight runs of the same study. Called on all features it looked like
an unstranded library and broke the study's consensus; it is a reverse-stranded library with a
bad alignment rate (48 %) and a heavy rRNA load. Both fractions are written to
strandedness.tsv; the call uses the protein-coding one. If a count table carries no
gene_biotype column, or protein-coding genes take fewer than 1000 assigned reads, that sample
falls back to all features and is flagged in a 'frac_basis' column.

--exclude leaves named samples out of the consensus. Use it only for a sample already shown to
be bad on independent grounds (a low alignment rate, say), and record the reason where the result
is reported: a sample whose strand fraction disagrees with the rest of its study is evidence
about that sample, so dropping it silently would hide a finding. Excluded samples stay in
strandedness.tsv, flagged in an 'excluded' column.

Usage: infer_strand.py COUNTS_DIR OUT_DIR [--exclude SAMPLE[,SAMPLE...]]
Writes OUT_DIR/strandedness.tsv and OUT_DIR/strandedness_call.txt (0, 1 or 2).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


MIN_PC_READS = 1000   # below this a sample falls back to the all-feature fraction


def assigned(summary: Path) -> pd.Series:
    df = pd.read_csv(summary, sep="\t", index_col=0)
    row = df.loc["Assigned"]
    row.index = [Path(c).name.removesuffix(".bam") for c in row.index]
    return row.astype(int)


def assigned_protein_coding(counts: Path) -> pd.Series | None:
    """Per-sample assigned reads over gene_biotype == protein_coding, or None if unavailable."""
    if not counts.exists():
        return None
    t = pd.read_csv(counts, sep="\t", comment="#", low_memory=False)
    if "gene_biotype" not in t.columns:
        return None
    bam = [c for c in t.columns if c.endswith(".bam")]
    if not bam:
        return None
    m = t.loc[t["gene_biotype"] == "protein_coding", bam].astype(float).sum()
    m.index = [Path(c).name.removesuffix(".bam") for c in m.index]
    return m


def call(frac: float) -> str:
    if frac >= 0.8:
        return "1"
    if frac <= 0.2:
        return "2"
    if 0.4 <= frac <= 0.6:
        return "0"
    return "ambiguous"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("counts_dir", type=Path)
    ap.add_argument("out_dir", type=Path)
    ap.add_argument("--exclude", default="",
                    help="comma-separated samples to leave out of the consensus")
    args = ap.parse_args()
    cnt, out = args.counts_dir, args.out_dir
    drop = [x.strip() for x in args.exclude.split(",") if x.strip()]
    a = {s: assigned(cnt / f"fc_s{s}.txt.summary") for s in (0, 1, 2)}
    tab = pd.DataFrame({f"assigned_s{s}": a[s] for s in (0, 1, 2)})
    tab["frac_s1_all"] = tab["assigned_s1"] / (tab["assigned_s1"] + tab["assigned_s2"])

    pc = {s: assigned_protein_coding(cnt / f"fc_s{s}.txt") for s in (1, 2)}
    if pc[1] is not None and pc[2] is not None:
        tot = pc[1].reindex(tab.index) + pc[2].reindex(tab.index)
        frac_pc = (pc[1].reindex(tab.index) / tot).where(tot >= MIN_PC_READS)
        tab["assigned_s1_pc"] = pc[1].reindex(tab.index).astype("Int64")
        tab["assigned_s2_pc"] = pc[2].reindex(tab.index).astype("Int64")
    else:
        frac_pc = pd.Series(np.nan, index=tab.index)

    tab["frac_basis"] = np.where(frac_pc.notna(), "protein_coding", "all_features")
    tab["frac_s1"] = frac_pc.fillna(tab["frac_s1_all"])
    tab["frac_s2"] = 1 - tab["frac_s1"]
    tab["call"] = tab["frac_s1"].map(call)
    tab["excluded"] = tab.index.isin(drop)
    tab.index.name = "sample"
    tab.round(4).to_csv(out / "strandedness.tsv", sep="\t")
    print(tab.round(4).to_string())
    unknown = [d for d in drop if d not in tab.index]
    if unknown:
        print(f"\n--exclude names samples that are not in the table: {unknown}", file=sys.stderr)
        return 2
    if drop:
        print(f"\nLeft out of the consensus: {', '.join(drop)} "
              f"(their own calls: {', '.join(tab.loc[drop, 'call'])})")
    tab = tab[~tab["excluded"]]
    if tab.empty:
        print("\nEvery sample was excluded; no call possible.", file=sys.stderr)
        return 2

    calls = set(tab["call"])
    target = out / "strandedness_call.txt"
    if len(calls) == 1 and "ambiguous" not in calls:
        s = calls.pop()
        target.write_text(s + "\n")
        label = {"0": "unstranded", "1": "forward", "2": "reverse (RF)"}[s]
        print(f"\nCall: -s {s} ({label}) for all samples")
        return 0
    target.unlink(missing_ok=True)
    print(f"\nNo consistent call across samples: {sorted(calls)}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())

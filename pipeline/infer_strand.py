#!/usr/bin/env python3
"""Call library strandedness from featureCounts summaries at -s 1 and -s 2.

For each BAM: frac_s1 = assigned(-s 1) / (assigned(-s 1) + assigned(-s 2)).
  frac_s1 >= 0.8          -> forward stranded   (featureCounts -s 1)
  frac_s1 <= 0.2          -> reverse stranded   (featureCounts -s 2; dUTP / 'RF')
  0.4 <= frac_s1 <= 0.6   -> unstranded         (featureCounts -s 0)
  anything else           -> ambiguous
All samples must agree; otherwise exit 2 and write nothing to strandedness_call.txt.

Usage: infer_strand.py COUNTS_DIR OUT_DIR
Writes OUT_DIR/strandedness.tsv and OUT_DIR/strandedness_call.txt (0, 1 or 2).
"""
import sys
from pathlib import Path

import pandas as pd


def assigned(summary: Path) -> pd.Series:
    df = pd.read_csv(summary, sep="\t", index_col=0)
    row = df.loc["Assigned"]
    row.index = [Path(c).name.removesuffix(".bam") for c in row.index]
    return row.astype(int)


def call(frac: float) -> str:
    if frac >= 0.8:
        return "1"
    if frac <= 0.2:
        return "2"
    if 0.4 <= frac <= 0.6:
        return "0"
    return "ambiguous"


def main() -> int:
    cnt, out = Path(sys.argv[1]), Path(sys.argv[2])
    a = {s: assigned(cnt / f"fc_s{s}.txt.summary") for s in (0, 1, 2)}
    tab = pd.DataFrame({f"assigned_s{s}": a[s] for s in (0, 1, 2)})
    tab["frac_s1"] = tab["assigned_s1"] / (tab["assigned_s1"] + tab["assigned_s2"])
    tab["frac_s2"] = 1 - tab["frac_s1"]
    tab["call"] = tab["frac_s1"].map(call)
    tab.index.name = "sample"
    tab.round(4).to_csv(out / "strandedness.tsv", sep="\t")
    print(tab.round(4).to_string())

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

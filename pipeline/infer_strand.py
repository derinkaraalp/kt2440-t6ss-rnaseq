#!/usr/bin/env python3
"""Call library strandedness from featureCounts summaries at -s 1 and -s 2.

For each BAM: frac_s1 = assigned(-s 1) / (assigned(-s 1) + assigned(-s 2)).
  frac_s1 >= 0.8          -> forward stranded   (featureCounts -s 1)
  frac_s1 <= 0.2          -> reverse stranded   (featureCounts -s 2; dUTP / 'RF')
  0.4 <= frac_s1 <= 0.6   -> unstranded         (featureCounts -s 0)
  anything else           -> ambiguous
All samples must agree; otherwise exit 2 and write nothing to strandedness_call.txt.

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
    tab["frac_s1"] = tab["assigned_s1"] / (tab["assigned_s1"] + tab["assigned_s2"])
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

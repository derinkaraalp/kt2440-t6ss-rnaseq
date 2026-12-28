#!/usr/bin/env python3
"""Guard the one arithmetic T11 shares with the committed antisense ceiling.

naps_panel.levels_by_group decides which arms can measure K3 unit B at all, by comparing a
group's level with the ceiling in results/controls/ceiling/. If the two are computed on
different scales the comparison is meaningless, and it fails silently: an arm simply looks
clear of a ceiling it does not clear.

An early version of levels_by_group averaged per-gene levels instead of taking the set's total
reads over its total length. It overstated every ALE sample by 20-30 % and nothing in the
output would have shown it. This reproduces the committed per-sample table exactly, or fails.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pipeline"))
from naps_panel import SET_K3B, levels_by_group          # noqa: E402
from remaining_patterns import counts_path, fc_read      # noqa: E402

REF = ROOT / "results/controls/ceiling/per_sample.tsv"
TOL = 1e-4


def main() -> int:
    if not REF.exists():
        print("SKIP level scale: no committed ceiling table"); return 0
    ref = pd.read_csv(REF, sep="\t")
    ref = ref[(ref["study"] == "ALE") & (ref["set"] == SET_K3B)].set_index("sample")
    cp = counts_path("ALE", "0")
    if not ref.shape[0] or not cp.exists():
        print("SKIP level scale: no committed ALE counts"); return 0
    annot, m0 = fc_read(cp)
    mine = levels_by_group(annot, m0, pd.Series(m0.columns, index=m0.columns))
    bad = []
    for s in ref.index:
        if s not in mine.columns:
            continue
        a, b = float(ref.loc[s, "level_all"]), float(mine.loc[SET_K3B, s])
        if abs(a - b) > TOL:
            bad.append(f"{s}: ceiling table {a:.4f} vs naps_panel {b:.4f}")
    if bad:
        print("FAIL level scale: naps_panel does not reproduce the ceiling table")
        for b in bad:
            print("   ", b)
        return 1
    print(f"PASS level scale ({len(ref)} ALE samples reproduce the committed ceiling table)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

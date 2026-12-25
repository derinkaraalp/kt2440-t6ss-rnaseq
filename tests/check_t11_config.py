#!/usr/bin/env python3
"""Keep T11's two config files and the code that reads them in step.

naps_panel.py selects arms with string filters - groups starting "turB_", groups containing
"_noplasmid_", the four factorial levels by exact name. Every one of those is a silent failure
if a group is renamed: the filter simply matches nothing, a section quietly empties, and the
report still prints. This asserts the wiring instead of trusting it.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pipeline"))
from antisense_ceiling import SETS                                            # noqa: E402
from naps_panel import FACTORIAL, REPLICATES, SET_K2B, SET_K3A, SET_K3B       # noqa: E402

SAMPLES = ROOT / "config/t11_samples.tsv"
CONTRASTS = ROOT / "config/t11_contrasts.tsv"


def main() -> int:
    if not SAMPLES.exists() or not CONTRASTS.exists():
        print("SKIP t11 config: files absent"); return 0
    sam = pd.read_csv(SAMPLES, sep="\t")
    con = pd.read_csv(CONTRASTS, sep="\t")
    G = set(sam["group"])
    bad = []

    def need(cond, msg):
        if not cond:
            bad.append(msg)

    need(len(sam) == 28 and sam["sample"].is_unique, "sample sheet is not 28 unique samples")
    vc = sam.groupby("group").size()
    need((vc == 2).all(), f"groups without n=2: {dict(vc[vc != 2])}")
    need(set(FACTORIAL["levels"]) <= G,
         f"factorial levels missing from the sheet: {sorted(set(FACTORIAL['levels']) - G)}")
    used = set(con["cond_group"]) | set(con["ctrl_group"])
    need(used <= G, f"contrast groups missing from the sheet: {sorted(used - G)}")
    need(len([g for g in G if '_noplasmid_' in g]) == 6,
         "the '_noplasmid_' filter no longer matches six arms")
    for pre, n in (("turB_", 4), ("turA_", 4), ("pmr_", 2)):
        need(len([g for g in G if g.startswith(pre)]) == n,
             f"the '{pre}' filter no longer matches {n} arms")
    need(set(con["expect"]) <= {"up", "down"},
         f"expect column has values other than up/down: {sorted(set(con['expect']))}")
    need(set(REPLICATES) <= set(con["pair_id"]),
         f"replication pair_ids absent from the contrasts file: "
         f"{sorted(set(REPLICATES) - set(con['pair_id']))}")
    need(all(n in SETS for n in (SET_K3B, SET_K3A, SET_K2B)),
         "set names no longer match antisense_ceiling.SETS")

    if bad:
        print("FAIL t11 config:")
        for b in bad:
            print("   ", b)
        return 1
    print(f"PASS t11 config ({len(G)} groups, {len(con)} contrasts wired correctly)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

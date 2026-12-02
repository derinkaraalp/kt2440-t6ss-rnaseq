#!/usr/bin/env python3
"""Assertions for tests/run_test.sh (truths are documented in make_test_data.py)."""
import sys
from pathlib import Path

import pandas as pd

out = Path(sys.argv[1])
ok = True


def check(cond: bool, msg: str) -> None:
    global ok
    print(("PASS " if cond else "FAIL ") + msg)
    ok &= bool(cond)


call = (out / "strandedness_call.txt").read_text().strip()
check(call == "2", f"strandedness call is -s 2 (got -s {call})")

comp = pd.read_csv(out / "t6ss_comparison.tsv", sep="\t").set_index("old_locus_tag")
check(comp.loc["PP_4075", "biotype"] == "pseudogene" and comp.loc["PP_4075", "raw_total"] > 0,
      f"pseudogene PP_4075 counted (raw_total={comp.loc['PP_4075', 'raw_total']})")
for g in ("PP_4082", "PP_2615"):
    r = comp.loc[g, "mapq10_retained_%"]
    check(5 < r < 90, f"{g} loses part of its reads at MAPQ>=10 (retained {r}%)")
check(comp.loc["PP_3089", "mapq10_retained_%"] > 99, "unique gene PP_3089 keeps reads at MAPQ>=10")

d = comp
check(d.loc["PP_3089", "log2fc_s2"] < -1.5 and d.loc["PP_3089", "padj_s2"] < 0.05,
      f"PP_3089 down (log2FC {d.loc['PP_3089', 'log2fc_s2']:.2f}, true -2)")
check(d.loc["PP_2627", "log2fc_s2"] > 1.0 and d.loc["PP_2627", "padj_s2"] < 0.05,
      f"PP_2627 up (log2FC {d.loc['PP_2627', 'log2fc_s2']:.2f}, true +1.58)")
for g in ("PP_2615", "PP_4082"):
    a, q = d.loc[g, "log2fc_s2"], d.loc[g, "log2fc_s2_Q10"]
    check(a < -0.4 and q < -0.4 and abs(a - q) < 0.35,
          f"{g} down with all reads ({a:.2f}) and at MAPQ>=10 ({q:.2f}); true -1")

summ = (out / "SUMMARY.md").read_text()
check("Strandedness call: **-s 2**" in summ, "SUMMARY.md written")
sys.exit(0 if ok else 1)

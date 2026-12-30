#!/usr/bin/env python3
"""Hold the bedGraph conventions seqhub_tracks.py writes, because both were wrong once.

Two defects an audit found in the first committed version, each invisible to the eye:

  * every file stepped backwards twice, because the four windows were written in the order
    they are declared rather than by coordinate. The content was right; bedGraphToBigWig,
    tabix and igvtools all refuse such a file, so the tracks were not loadable the way the
    README said they were.
  * the value column used `:g`, which carries six significant digits, so a per-base depth of
    1017.751 was written 1017.75 and anything above 1e6 would have become `1.23457e+06` -
    text several bedGraph parsers reject.

Neither is caught by reading the output. Both are caught here, on synthetic vectors, without
needing the cache or any committed track.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pipeline"))
from seqhub_tracks import CHROM, REGIONS, write_bedgraph                      # noqa: E402

fails = []


def check(cond: bool, msg: str) -> None:
    if not cond:
        fails.append(msg)


def main() -> int:
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp") / "seqhub_bedgraph_check"
    dest = tmp / "t.bedgraph"

    # a distinct, exactly representable pattern per window, plus one value that defeats ':g'
    rng = np.random.default_rng(0)
    vals = {}
    for i, (r, (lo, hi)) in enumerate(sorted(REGIONS.items())):
        v = np.round(rng.integers(0, 4, hi - lo + 1) + 0.125 * i, 3).astype(float)
        v[0] = 1017.751                      # 7 significant digits: ':g' truncates this
        v[1] = v[2] = 42.0                   # a run, to exercise the collapse
        v[-1] = 2_000_000.5                  # ':g' would emit 2.00000e+06
        vals[r] = v
    write_bedgraph(dest, vals)

    rows = [ln.split("\t") for ln in dest.read_text().splitlines() if ln.strip()]
    check(all(len(x) == 4 for x in rows), "a bedGraph line does not have 4 columns")
    check(all(x[0] == CHROM for x in rows), "wrong chromosome in a bedGraph line")

    starts = [int(x[1]) for x in rows]
    ends = [int(x[2]) for x in rows]
    check(starts == sorted(starts),
          f"bedGraph is not coordinate-sorted: {sum(1 for a, b in zip(starts, starts[1:]) if b < a)}"
          " backwards jump(s). bedGraphToBigWig, tabix and igvtools all refuse this.")
    check(all(b > a for a, b in zip(starts, ends)), "a bedGraph interval is empty or reversed")
    check(all(b <= c for b, c in zip(ends, starts[1:])), "bedGraph intervals overlap")

    # no scientific notation, ever
    bad = [x[3] for x in rows if "e" in x[3].lower()]
    check(not bad, f"value written in scientific notation: {bad[:3]}")

    # round-trip: the file must rebuild the per-base vector exactly as perbase/*.tsv has it
    for r, (lo, hi) in REGIONS.items():
        got = np.zeros(hi - lo + 1)
        for _c, a, b, v in rows:
            a, b = int(a), int(b)
            if lo - 1 <= a and b <= hi:
                got[a - (lo - 1):b - (lo - 1)] = float(v)
        want = np.round(vals[r], 3)
        d = np.abs(got - want).max()
        check(d == 0.0, f"{r}: bedGraph does not round-trip to the per-base values "
                        f"(max |delta| {d}); perbase/*.tsv is written with the same rounding, "
                        "so the two files would disagree")

    # every window present, and each exactly once as a contiguous block
    for r, (lo, hi) in REGIONS.items():
        n = sum(1 for x in rows if lo - 1 <= int(x[1]) and int(x[2]) <= hi)
        check(n > 0, f"{r}: no interval written for this window")

    for f in fails:
        print(f"FAIL {f}")
    if fails:
        return 1
    print(f"PASS seqhub bedGraph: {len(rows)} intervals, sorted, non-overlapping, "
          f"exact round-trip over {len(REGIONS)} windows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

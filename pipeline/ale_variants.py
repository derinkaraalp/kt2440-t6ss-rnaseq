#!/usr/bin/env python3
"""T12 - find the mutation behind the A6 state, from the RNA-seq reads themselves.

docs/TASKS.md recorded that "no structural evidence is reachable from these BAMs (bowtie2 ran
end-to-end, so there are no soft clips)" and concluded that a variant is a wet-lab question.
That is right about breakpoints and wrong about point mutations: an RNA-seq read carries the
sequence of the transcript it came from, so any substitution or small indel inside an EXPRESSED
gene is in the reads whether or not anything was clipped. The ALE isolates are clonal and
haploid, so a real mutation sits at ~100 % of the reads over it, not at 50 %.

The comparison is the cleanest the experiment offers: A6 against its two sister lineages, A5
and A8. Same ancestor, same galETKM engineering, same selection, same laboratory, same
sequencing run - so a difference between them is a difference the evolution produced.

Nothing here is a general variant caller. It reports positions where

  - every A6 library agrees on one non-reference base, at >= MIN_ALT_FRAC of its reads, and
  - every control library is reference at >= MIN_REF_FRAC, and
  - both sides are covered at >= MIN_DEPTH

which for a clonal isolate is what a fixed mutation looks like, and which deliberately cannot
see anything heterogeneous, lowly expressed, or inside a gene that is off in one group. That
last exclusion matters here: K2/K3 are off in A5 and A8, so this scan can say nothing about
their own sequence.

Usage: /opt/t6ss-venv/bin/python pipeline/ale_variants.py      (from the repository root)
"""
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd  # noqa: E402

OUT = Path("results/algu")
REF = Path("data/reference/genome.fna")
GFF = Path("data/reference/annotation.gff")
BAM = Path("data/bam/ALE")

CASE = {"SRX8894565": "A6_rep1", "SRX8894566": "A6_rep2"}
CTRL = {"SRX8894563": "A5_rep1", "SRX8894564": "A5_rep2",
        "SRX8894567": "A8_rep1", "SRX8894568": "A8_rep2"}

MIN_DEPTH = 10          # per library, on both sides
MIN_ALT_FRAC = 0.90     # clonal: a fixed mutation is ~all the reads
MIN_REF_FRAC = 0.95     # and the controls should be ~all reference
MAPQ = 10               # drops the hcp2/hcp3-style multi-mappers CLAUDE.md warns about
BASEQ = 20


def genes() -> pd.DataFrame:
    rows, prod = [], {}
    for ln in GFF.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9:
            continue
        a = dict(re.findall(r"(\w+)=([^;]*)", f[8]))
        lt = a.get("locus_tag", "")
        if f[2] in ("gene", "pseudogene"):
            rows.append(dict(locus_tag=lt, old=a.get("old_locus_tag", ""),
                             name=a.get("gene", ""), start=int(f[3]), end=int(f[4]),
                             strand=f[6]))
        elif lt and a.get("product"):
            prod.setdefault(lt, a["product"].replace("%2C", ",").replace("%3B", ";"))
    d = pd.DataFrame(rows)
    d["product"] = d["locus_tag"].map(prod).fillna("")
    return d.sort_values("start").reset_index(drop=True)


def parse_bases(col: str, ref: str) -> Counter:
    """samtools mpileup's base column -> counts of A/C/G/T, indel openings and deletions.

    The column is a small language: ^X starts a read (X is its mapping quality), $ ends one,
    . and , are reference on each strand, +Nxxx and -Nxxx are an indel carried by the PREVIOUS
    base, and * is a deleted base. Mis-parsing it silently invents variants, so the indel
    length is consumed exactly rather than guessed."""
    out, i, n = Counter(), 0, len(col)
    while i < n:
        c = col[i]
        if c == "^":
            i += 2                       # skip the read-start marker and its quality byte
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            j = i + 1
            while j < n and col[j].isdigit():
                j += 1
            ln = int(col[i + 1:j])
            out["indel" + col[i] + col[j:j + ln].upper()] += 1
            i = j + ln
            continue
        if c in ".,":
            out[ref.upper()] += 1
        elif c.upper() in "ACGTN":
            out[c.upper()] += 1
        elif c == "*":
            out["DEL"] += 1
        i += 1
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    have = {s: BAM / f"{s}.bam" for s in list(CASE) + list(CTRL)}
    missing = [s for s, p in have.items() if not p.exists()]
    if missing:
        print(f"[T12] missing BAMs, cannot scan: {missing}")
        print("      run: bash pipeline/run_sample.sh <SRX> results/ALE")
        return
    order = list(CASE) + list(CTRL)
    labels = [CASE.get(s) or CTRL[s] for s in order]
    n_case = len(CASE)

    cmd = ["samtools", "mpileup", "-f", str(REF), "-q", str(MAPQ), "-Q", str(BASEQ),
           "-d", "2000", "--no-output-ends", *[str(have[s]) for s in order]]
    print(f"[T12] {' '.join(cmd[:6])} ... ({len(order)} BAMs)")
    hits, scanned = [], 0
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                          text=True, bufsize=1 << 20) as p:
        for ln in p.stdout:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 3 + 3 * len(order):
                continue
            scanned += 1
            chrom, pos, ref = f[0], int(f[1]), f[2].upper()
            depths = [int(f[3 + 3 * i]) for i in range(len(order))]
            if min(depths) < MIN_DEPTH:
                continue
            cols = [parse_bases(f[4 + 3 * i], ref) for i in range(len(order))]
            # the case libraries must agree on one non-reference allele, near-fixed
            alts = []
            for c, d in zip(cols[:n_case], depths[:n_case]):
                non = [(k, v) for k, v in c.items() if k != ref]
                if not non:
                    break
                k, v = max(non, key=lambda kv: kv[1])
                if v / d < MIN_ALT_FRAC:
                    break
                alts.append(k)
            if len(alts) < n_case or len(set(alts)) != 1:
                continue
            alt = alts[0]
            if any(c.get(ref, 0) / d < MIN_REF_FRAC for c, d in
                   zip(cols[n_case:], depths[n_case:])):
                continue
            hits.append(dict(chrom=chrom, pos=pos, ref=ref, alt=alt,
                             **{f"{lab}_depth": d for lab, d in zip(labels, depths)},
                             **{f"{lab}_alt": c.get(alt, 0) for lab, c in zip(labels, cols)}))
    print(f"[T12] positions with usable depth in all {len(order)} libraries: scanned {scanned:,}")
    print(f"[T12] fixed differences, A6 against A5+A8: {len(hits)}")

    g = genes()
    rows = []
    for h in hits:
        m = g[(g["start"] <= h["pos"]) & (g["end"] >= h["pos"])]
        h = dict(h)
        h["gene"] = m["old"].iloc[0] if len(m) else ""
        h["gene_name"] = m["name"].iloc[0] if len(m) else ""
        h["product"] = m["product"].iloc[0][:60] if len(m) else "(intergenic)"
        h["strand"] = m["strand"].iloc[0] if len(m) else ""
        rows.append(h)
    d = pd.DataFrame(rows)
    if len(d):
        d = d.sort_values("pos")
        d.to_csv(OUT / "a6_variants.tsv", sep="\t", index=False)
        cols = ["pos", "ref", "alt", "gene", "gene_name", "product"]
        print(d[cols].to_string(index=False))
    else:
        (OUT / "a6_variants.tsv").write_text(
            "no position met the thresholds\n")
    print(f"[T12] -> {OUT}/a6_variants.tsv")


if __name__ == "__main__":
    main()

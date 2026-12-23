#!/usr/bin/env python3
"""T12 - look for the mutation behind the A6 state in the RNA-seq reads themselves.

docs/TASKS.md closes the cheap route correctly: PRJNA655507 holds 14 runs, all RNA-Seq, and
its BioSamples carry no runs elsewhere, so no public DNA exists for these isolates. It is also
right that bowtie2 ran end-to-end, so no breakpoint leaves a soft clip. What neither point
covers is that an RNA-seq read carries the sequence of the transcript it came from, so a
substitution or small indel inside an EXPRESSED gene is in the reads already. That is a
narrow opening, not a refutation of TASKS.md, and this script tries only that.

The isolates are clonal and haploid, so a fixed mutation sits at ~100 % of the reads over it,
not at 50 %. The comparison is A6 against its two sister lineages A5 and A8: same ancestor,
same galETKM engineering, same selection regime (results/ALE/samples.tsv), so a difference
between them is one the evolution produced.

A position is reported when

  - every A6 library agrees on one non-reference allele at >= MIN_ALT_FRAC of its reads, and
  - every control library is reference at >= MIN_REF_FRAC AND carries that allele at
    <= MAX_CTRL_ALT, and
  - both sides are covered at >= MIN_DEPTH.

WHAT THIS CANNOT SEE, which is most of what could be responsible:

  - Anything intergenic. gene and pseudogene features cover 5,523,101 of 6,181,873 bp, so
    10.7 % of the chromosome is outside any feature - and untranscribed spacer gets no reads
    at all, whatever the annotation says. A promoter or operator change, which is exactly
    what a trans-acting regulatory lesion might be, is invisible here.
  - Anything in a gene that is off in either group. K2 and K3 are silent in A5 and A8, so
    this scan can say nothing about their own sequence.
  - Any rearrangement, insertion element, duplication or large deletion.
  - Anything heterogeneous in the population, by construction.
  - Anything below MIN_DEPTH in any one of the six libraries. The run prints the usable
    footprint; read it before concluding that a gene was covered.

So a null result here excludes a point mutation in a well-expressed shared gene and nothing
more. A hit would be a lead to confirm by Sanger, not a finished answer.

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
MAX_CTRL_ALT = 0.05     # ...AND must not themselves carry the allele; see below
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
            chrom, pos, ref = f[0], int(f[1]), f[2].upper()
            depths = [int(f[3 + 3 * i]) for i in range(len(order))]
            if min(depths) < MIN_DEPTH:
                continue
            scanned += 1          # positions USABLE in every library, not lines read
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
            # Two control conditions, not one. Requiring only a high reference fraction is
            # wrong for insertions: mpileup writes an inserted base as ".+1C", so the read is
            # counted as reference AND as carrying the insertion, and a +1C present in every
            # library keeps ref_frac at ~1.0 while passing the case test as well. Verified on
            # this pipeline's own BAMs: at NC_002947.4:307,865 six wild-type GSE322955
            # libraries all show ref_frac 1.000 with "indel+C" at 0.92-0.96, which the
            # reference-fraction test alone reports as a fixed case-specific difference.
            if any(c.get(ref, 0) / d < MIN_REF_FRAC for c, d in
                   zip(cols[n_case:], depths[n_case:])):
                continue
            if any(c.get(alt, 0) / d > MAX_CTRL_ALT for c, d in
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

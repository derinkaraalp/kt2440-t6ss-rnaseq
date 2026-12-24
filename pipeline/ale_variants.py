#!/usr/bin/env python3
"""T12 - look for the mutation behind the A6 state in the RNA-seq reads themselves.

docs/TASKS.md closes the cheap route correctly: PRJNA655507 holds 14 runs, all RNA-Seq, and
its BioSamples carry no runs elsewhere, so no public DNA exists for these isolates. It is also
right that bowtie2 ran end-to-end, so no breakpoint leaves a soft clip. What neither point
covers is that an RNA-seq read carries the sequence of the transcript it came from, so a
substitution or small indel inside an EXPRESSED gene is in the reads already. That is a
narrow opening, not a refutation of TASKS.md, and this script tries only that.

The isolates are clonal and haploid, so a fixed mutation sits at ~100 % of the reads over it,
not at 50 %. The three galETKM lineages A5, A6 and A8 share an ancestor, the same engineering
and the same selection regime (results/ALE/samples.tsv), so a difference between them is one
the evolution produced.

EACH LINEAGE IS MADE FOCAL IN TURN, in one pileup pass. That is not symmetry for its own sake:
"A6 carries N fixed differences" is uninterpretable without knowing what a lineage normally
carries, and it is the only way to test whether A6's mutS allele has made it a mutator.

A position is reported for a focal lineage when

  - every focal library agrees on one non-reference allele at >= MIN_ALT_FRAC of its reads, and
  - every other library is reference at >= MIN_REF_FRAC (counting a read that opens an
    indel as non-reference). MAX_CTRL_ALT below is a belt-and-braces check on the same
    quantity, not an independent third criterion: because the base buckets partition the
    reads, >= 95 % reference already forces every single non-reference category under
    5 %, so it has never rejected a position the reference test accepted. It is kept
    because it would fire if the bucketing ever stopped partitioning, and
  - all six libraries are covered at >= MIN_DEPTH.

Each lineage has two libraries, which are two sequencing runs of ONE isolate. Agreement between
them is not biological replication: it rules out a sequencing error, not a mixed culture.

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
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd  # noqa: E402
import pysam  # noqa: E402

OUT = Path("results/algu")
REF = Path("data/reference/genome.fna")
GFF = Path("data/reference/annotation.gff")
BAM = Path("data/bam/ALE")

LINEAGE = {"A5": ["SRX8894563", "SRX8894564"],
           "A6": ["SRX8894565", "SRX8894566"],
           "A8": ["SRX8894567", "SRX8894568"]}
# Every lineage is made focal in turn, in ONE pileup pass. Without that control, "A6 carries
# 10 fixed differences" means nothing: it could be what any lineage carries after the same
# number of generations. It is also the test of the mutS hit - a mismatch-repair lesion should
# show as A6 carrying conspicuously more than its sisters.
FOCAL = ["A6", "A5", "A8"]

# What a null result here is worth depends entirely on WHERE the scan could look, and the
# blind spots are not spread evenly: the filter needs >= 10 reads in all six libraries, and
# K2/K3 are ~100x off in A5 and A8, so the loci this whole project is about are the ones most
# likely to be missing. These are recorded exactly rather than left to a genome-wide average.
REGIONS = {
    "K3 cluster PP_2610-2627":        (2_982_000, 3_007_000),
    "K3 unit B promoter gap":         (3_000_996, 3_001_321),
    "tssB3 PP_2624":                  (3_000_492, 3_000_995),
    "K2 cluster PP_4071-4085":        (4_597_000, 4_619_000),
    "K2 unit B promoter gap":         (4_600_000, 4_600_274),
    "mvaT PP_1366":                   (1_555_436, 1_555_813),
    "convergence window":             (1_150_000, 1_170_000),
}
BIN = 10_000              # footprint resolution for the permutation null

MIN_DEPTH = 10          # per library, on both sides
MIN_ALT_FRAC = 0.90     # clonal: a fixed mutation is ~all the reads
MIN_REF_FRAC = 0.95     # and the controls should be ~all reference
CHROM = "NC_002947.4"
GENOME = 6_181_873
MAX_CTRL_ALT = 0.05     # ...and a redundant guard on the same reads; see the docstring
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
        elif c.upper() in "ACGT":          # N is not an allele: counting it lets an
            #                                   ambiguous base be chosen as the alt
            out[c.upper()] += 1
        elif c == "*":
            out["DEL"] += 1
        i += 1
    return out


_B = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
CODON = {a + b + c: _AA[i] for i, (a, b, c) in enumerate(
    (a, b, c) for a in _B for b in _B for c in _B)}


def _rc(x: str) -> str:
    return x.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def cds_features() -> list:
    out = []
    for ln in GFF.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        a = dict(re.findall(r"(\w+)=([^;]*)", f[8]))
        out.append((int(f[3]), int(f[4]), f[6], a.get("old_locus_tag", "") or
                    a.get("locus_tag", "")))
    return out


def consequence(pos: int, ref: str, alt: str, cds: list, fa) -> tuple:
    """Protein-level effect of a substitution. Returns (effect, codon_change, aa_position).

    A silencer that keeps its sequence and a silencer with a charge change in its DNA-binding
    region are different findings, so the codon is computed rather than left to the reader."""
    if len(alt) != 1 or alt not in "ACGT":
        # An indel still has a reading-frame consequence, and in a cell-division gene that is
        # the whole point - "not translated" threw away the most interpretable part of the call.
        hit = [c for c in cds if c[0] <= pos <= c[1]]
        if not hit:
            return ("non-coding indel", "", 0)
        if str(alt).startswith("indel"):
            bases = str(alt)[6:]
            sign = 1 if str(alt)[5] == "+" else -1
            if len(bases) % 3:
                return (f"FRAMESHIFT {sign * len(bases):+d} nt", str(alt), 0)
            return (f"in-frame indel {sign * len(bases):+d} nt", str(alt), 0)
        return ("complex - not translated", "", 0)
    hit = [c for c in cds if c[0] <= pos <= c[1]]
    if not hit:
        return ("non-coding", "", 0)
    s_, e_, st_, _ = hit[0]
    seq = fa.fetch(CHROM, s_ - 1, e_).upper()
    if st_ == "+":
        off, nt = pos - s_, alt
    else:
        off, nt, seq = e_ - pos, _rc(alt), _rc(seq)
    ci, cp = divmod(off, 3)
    codon = seq[ci * 3:ci * 3 + 3]
    if len(codon) < 3:
        return ("past the end of the CDS", "", 0)
    mut = codon[:cp] + nt + codon[cp + 1:]
    a_r, a_a = CODON.get(codon, "?"), CODON.get(mut, "?")
    kind = ("synonymous" if a_r == a_a else
            "NONSENSE" if a_a == "*" else
            "start/stop lost" if a_r == "*" else "missense")
    return (f"{kind} {a_r}{ci + 1}{a_a}", f"{codon}>{mut}", ci + 1)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    have = {s: BAM / f"{s}.bam" for xs in LINEAGE.values() for s in xs}
    missing = [s for s, p in have.items() if not p.exists()]
    if missing:
        print(f"[T12] missing BAMs, cannot scan: {missing}")
        print("      run: bash pipeline/run_sample.sh <SRX> results/ALE")
        return
    order = [x for ln in ("A6", "A5", "A8") for x in LINEAGE[ln]]
    labels = [f"{ln}_rep{i + 1}" for ln in ("A6", "A5", "A8")
              for i in range(len(LINEAGE[ln]))]
    idx = {ln: [order.index(x) for x in xs] for ln, xs in LINEAGE.items()}

    cmd = ["samtools", "mpileup", "-f", str(REF), "-q", str(MAPQ), "-Q", str(BASEQ),
           "-d", "100000", "--no-output-ends", *[str(have[s]) for s in order]]
    print(f"[T12] {' '.join(cmd[:6])} ... ({len(order)} BAMs)")
    hits, scanned = [], 0
    foot, reg = Counter(), Counter({k: 0 for k in REGIONS})
    # stderr is kept rather than discarded: a scan that died half way through used to look
    # exactly like a scan that found fewer differences.
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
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
            foot[pos // BIN] += 1
            for nm, (lo, hi) in REGIONS.items():
                if lo <= pos <= hi:
                    reg[nm] += 1
            cols = [parse_bases(f[4 + 3 * i], ref) for i in range(len(order))]
            for focal in FOCAL:
                ci, oi = idx[focal], [j for ln2, xs in idx.items() if ln2 != focal for j in xs]
                # the focal libraries must agree on one non-reference allele, near-fixed
                alts = []
                for j in ci:
                    c, d = cols[j], depths[j]
                    non = [(k, v) for k, v in c.items() if k != ref]
                    if not non:
                        break
                    k, v = max(non, key=lambda kv: kv[1])
                    if v / d < MIN_ALT_FRAC:
                        break
                    alts.append(k)
                if len(alts) < len(ci) or len(set(alts)) != 1:
                    continue
                alt = alts[0]
                # A read that opens a deletion still contributes its reference base to this
                # column, so a library full of them reads as 100 % reference. Without this,
                # an indel present in all six libraries but written with a different length
                # is reported as a focal-specific difference.
                if any((cols[j].get(ref, 0)
                        - sum(x for k, x in cols[j].items() if k.startswith("indel")))
                       / depths[j] < MIN_REF_FRAC for j in oi):
                    continue
                if any(cols[j].get(alt, 0) / depths[j] > MAX_CTRL_ALT for j in oi):
                    continue
                hits.append(dict(focal=focal, chrom=chrom, pos=pos, ref=ref, alt=alt,
                                 **{f"{lab}_depth": d for lab, d in zip(labels, depths)},
                                 **{f"{lab}_alt": c.get(alt, 0)
                                    for lab, c in zip(labels, cols)}))
        err = p.stderr.read()
    if p.returncode:
        raise RuntimeError(f"samtools mpileup exited {p.returncode}: {err.strip()[:400]}")
    if err.strip():
        print(f"[T12] samtools mpileup wrote to stderr: {err.strip()[:400]}")

    print(f"[T12] positions with usable depth in all {len(order)} libraries: scanned {scanned:,}")
    fp = {"positions_scanned": scanned, "chromosome_bp": GENOME, "min_depth": MIN_DEPTH,
          "mapq": MAPQ, "baseq": BASEQ, "bin_size": BIN,
          "note": ("Scannable footprint of pipeline/ale_variants.py. 'bins' gives the number "
                   "of positions per BIN-bp window that had >= min_depth reads in ALL six "
                   "libraries; it is the support a permutation null must draw from, because a "
                   "variant cannot be called anywhere else. 'regions' records the same for "
                   "the loci this project is about - they are the least covered, since K2/K3 "
                   "are off in A5 and A8."),
          "regions": {nm: {"bp": hi - lo + 1, "scannable": reg[nm],
                           "fraction": round(reg[nm] / (hi - lo + 1), 4)}
                      for nm, (lo, hi) in REGIONS.items()},
          "bins": {str(k): int(x) for k, x in sorted(foot.items())}}
    (OUT / "ale_scan_footprint.json").write_text(json.dumps(fp, indent=1) + "\n")
    print(f"[T12] -> {OUT}/ale_scan_footprint.json")
    for nm in REGIONS:
        lo, hi = REGIONS[nm]
        print(f"[T12]    {nm:32s} {reg[nm]:7,} / {hi - lo + 1:7,} bp "
              f"= {100 * reg[nm] / (hi - lo + 1):5.1f} % scannable")
    # (printed after the collapse below, and labelled for what it actually counts)

    # ONE DELETION, TWO ROWS. mpileup writes a deletion twice: as "-1C" on the base BEFORE it
    # (an indel opening) and as "*" on the deleted base itself. Both pass the thresholds
    # independently, so a single 1 bp deletion was being counted as two fixed differences -
    # which inflated A5's count from 5 to 6 and the three-lineage total from 19 to 20, and
    # with it every count derived from them. Keep the indel-opening row, which names the
    # allele, and drop the "*" row that reports the same event.
    # A deletion of N bases opens at q and prints "*" at q+1 .. q+N, so the span is matched,
    # not just the one base after the opening.
    covered = set()
    for h in hits:
        if str(h["alt"]).startswith("indel-"):
            for k in range(1, len(str(h["alt"])[6:]) + 1):
                covered.add((h["focal"], h["pos"] + k))
    dropped = [h for h in hits
               if h["alt"] == "DEL" and (h["focal"], h["pos"]) in covered]
    if dropped:
        hits = [h for h in hits if h not in dropped]
        for h in dropped:
            print(f"[T12] collapsed {h['focal']} {h['pos']:,} '*' into the indel opening "
                  f"at {h['pos'] - 1:,} (one deletion, two pileup representations)")

    print(f"[T12] fixed differences, all three focal lineages: {len(hits)}")

    g, cds, fa = genes(), cds_features(), pysam.FastaFile(str(REF))
    rows = []
    for h in hits:
        m = g[(g["start"] <= h["pos"]) & (g["end"] >= h["pos"])]
        h = dict(h)
        h["gene"] = m["old"].iloc[0] if len(m) else ""
        h["gene_name"] = m["name"].iloc[0] if len(m) else ""
        h["product"] = m["product"].iloc[0][:60] if len(m) else "(intergenic)"
        h["strand"] = m["strand"].iloc[0] if len(m) else ""
        h["effect"], h["codon"], h["aa_pos"] = consequence(
            h["pos"], h["ref"], h["alt"], cds, fa)
        rows.append(h)
    d = pd.DataFrame(rows)
    if len(d):
        d = d.sort_values(["focal", "pos"])
        d.to_csv(OUT / "ale_variants.tsv", sep="\t", index=False)
        for f_ in FOCAL:
            sub = d[d["focal"] == f_]
            print(f"\n[T12] {f_} against the other two lineages: {len(sub)} fixed differences")
            if len(sub):
                print(sub[["pos", "ref", "alt", "gene", "gene_name", "effect",
                           "product"]].to_string(index=False))
    else:
        (OUT / "ale_variants.tsv").write_text("no position met the thresholds\n")
    print(f"\n[T12] -> {OUT}/ale_variants.tsv")


if __name__ == "__main__":
    main()

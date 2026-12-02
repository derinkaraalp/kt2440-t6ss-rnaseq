#!/usr/bin/env python3
"""Small synthetic dataset to test the pipeline offline (no ENA/NCBI access needed).

Creates, under OUT_DIR:
  reference/genome.fna, reference/annotation.gff   300 kb 'NC_002947.4' with RefSeq-style GFF
  fastq/TEST0{1..6}_{1,2}.fastq.gz                  reverse-stranded (RF, dUTP) paired reads
  samples_test.tsv                                   3 WT_KT2440tel vs 3 ppGpp0_mutant

Built-in truths the test checks:
  * library is reverse stranded            -> strandedness call must be -s 2
  * PP_4075 is a 'pseudogene' feature       -> must be counted (it was lost with -t gene)
  * PP_4082 (hcp2, + strand) and PP_2615 (hcp3, - strand) share an identical 5' half
    (9 differences in the 3' half)          -> MAPQ>=10 must drop part, not all, of their reads
  * mutant: PP_3089 x0.25, PP_2615 x0.5, PP_4082 x0.5, PP_2627 x3; everything else x1
Usage: make_test_data.py OUT_DIR
"""
import gzip
import random
import sys
from pathlib import Path

import numpy as np

rng = random.Random(7)
nprng = np.random.default_rng(7)
COMP = str.maketrans("ACGT", "TGCA")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def rand_seq(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def main() -> None:
    out = Path(sys.argv[1])
    (out / "reference").mkdir(parents=True, exist_ok=True)
    (out / "fastq").mkdir(parents=True, exist_ok=True)

    glen = 300_000
    genome = list(rand_seq(glen))

    # gene list: (old_locus_tag or None, length, strand, special)
    specs = []
    olds = ([f"PP_{n}" for n in range(3088, 3101)] + [f"PP_{n}" for n in range(4071, 4086)]
            + [f"PP_{n}" for n in range(2610, 2628)] + [f"PP_{n:04d}" for n in range(1, 120)])
    for i, old in enumerate(olds):
        if i % 17 == 5:
            old_tag = None              # some RefSeq genes have no old_locus_tag
        else:
            old_tag = old
        length = 516 if old in ("PP_4082", "PP_2615") else rng.randint(400, 1500)
        strand = "-" if old == "PP_2615" else ("+" if old == "PP_4082" else rng.choice("+-"))
        specs.append((old_tag, length, strand))

    hcp = rand_seq(516)
    hcp2 = list(hcp)
    for p in range(300, 501, 25):                     # 9 nt differences, all in the 3' half:
                                                      # 5' half identical (multi-mapping reads)
        hcp2[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[hcp2[p]]
    hcp2 = "".join(hcp2)

    genes, pos = [], 500
    for k, (old, length, strand) in enumerate(specs):
        start, end = pos, pos + length - 1             # 1-based inclusive
        if old == "PP_4082":
            genome[start - 1:end] = list(hcp2)
        if old == "PP_2615":
            genome[start - 1:end] = list(rc(hcp))
        lt = f"PP_RS{(k + 1) * 5:05d}"
        ftype = "pseudogene" if old == "PP_4075" else "gene"
        genes.append(dict(lt=lt, old=old, start=start, end=end, strand=strand, ftype=ftype))
        pos = end + rng.randint(150, 900)
        assert pos < glen - 2000
    genome = "".join(genome)

    with open(out / "reference/genome.fna", "w") as fh:
        fh.write(">NC_002947.4 synthetic test chromosome\n")
        for i in range(0, glen, 80):
            fh.write(genome[i:i + 80] + "\n")
    with open(out / "reference/annotation.gff", "w") as fh:
        fh.write("##gff-version 3\n##sequence-region NC_002947.4 1 %d\n" % glen)
        fh.write(f"NC_002947.4\tRefSeq\tregion\t1\t{glen}\t.\t+\t.\tID=NC_002947.4:1..{glen}\n")
        for g in genes:
            bio = "pseudogene" if g["ftype"] == "pseudogene" else "protein_coding"
            attrs = f"ID=gene-{g['lt']};Name={g['lt']};gbkey=Gene;gene_biotype={bio};locus_tag={g['lt']}"
            if g["old"]:
                attrs += f";old_locus_tag={g['old']}"
            fh.write(f"NC_002947.4\tRefSeq\t{g['ftype']}\t{g['start']}\t{g['end']}\t.\t{g['strand']}\t.\t{attrs}\n")
            if g["ftype"] == "gene":
                fh.write(f"NC_002947.4\tProtein Homology\tCDS\t{g['start']}\t{g['end']}\t.\t{g['strand']}\t0\t"
                         f"ID=cds-{g['lt']};Parent=gene-{g['lt']};locus_tag={g['lt']}\n")

    fold = {"PP_3089": 0.25, "PP_2615": 0.5, "PP_4082": 0.5, "PP_2627": 3.0}
    base_mean = {g["lt"]: float(nprng.lognormal(5.0, 1.0)) for g in genes}
    for g in genes:                       # well-expressed truth genes, so fold changes are testable
        if g["old"] in fold:
            base_mean[g["lt"]] = 600.0
    samples = [(f"TEST0{i}", "WT_KT2440tel" if i <= 3 else "ppGpp0_mutant") for i in range(1, 7)]
    rlen = 100
    with open(out / "samples_test.tsv", "w") as fh:
        fh.write("sample\tgsm\tgroup\treplicate\n")
        for i, (s, grp) in enumerate(samples):
            fh.write(f"{s}\tNA\t{grp}\t{i % 3 + 1}\n")

    for s, grp in samples:
        depth = nprng.uniform(0.8, 1.2)
        with gzip.open(out / f"fastq/{s}_1.fastq.gz", "wt", compresslevel=1) as f1, \
             gzip.open(out / f"fastq/{s}_2.fastq.gz", "wt", compresslevel=1) as f2:
            n = 0
            for g in genes:
                mu = base_mean[g["lt"]] * depth * (fold.get(g["old"] or "", 1.0) if grp != "WT_KT2440tel" else 1.0)
                k = int(nprng.negative_binomial(50, 50 / (50 + mu)))   # biological CV ~0.14
                gseq = genome[g["start"] - 1:g["end"]]
                tx = gseq if g["strand"] == "+" else rc(gseq)        # transcript (sense)
                L = len(tx)
                for _ in range(k):
                    flen = min(L, rng.randint(180, 350))
                    a = rng.randint(0, L - flen)
                    frag = tx[a:a + flen]
                    if rng.random() < 0.02:                            # 2 % antisense noise
                        frag = rc(frag)
                    r2 = frag[:rlen]                                   # RF: R2 = sense strand
                    r1 = rc(frag)[:rlen]                               #     R1 = antisense
                    n += 1
                    q = "I" * rlen
                    f1.write(f"@{s}.{n}/1\n{r1}\n+\n{q[:len(r1)]}\n")
                    f2.write(f"@{s}.{n}/2\n{r2}\n+\n{q[:len(r2)]}\n")
        print(s, grp, n, "pairs")


if __name__ == "__main__":
    main()

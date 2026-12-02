#!/usr/bin/env python3
"""Follow-up checks after run_all.sh (small tables in OUT/checks/; nothing is re-aligned).

1. reproduction_check.tsv
   Recount at the EARLIER Colab settings (featureCounts -s 0 -t gene) and run the same PyDESeq2
   model. If log2FC(-t gene) equals prev_indep_s0_log2fc, the remaining differences between
   log2fc_s0 and the earlier run come only from counting RefSeq pseudogenes ('-t gene,pseudogene'):
   pairs that also overlap a neighbouring pseudogene become ambiguous (featureCounts without -O).
   The large count table goes to data/checks/ (git-ignored).
2. strand_by_group.tsv
   For K2/K3 genes plus EXTRA_GENES: mean normalised sense and antisense pair counts per group
   (featureCounts at the called strandedness and at the opposite one; DESeq2 size factors of the
   sense table), and log2(mutant/WT) of each, with a pseudocount of 0.5.
3. <gene>_strand_bins.tsv  (for each gene in BIN_GENES)
   R1 reads (proper pairs, primary) per bin along the gene and the intergenic gap to the next
   gene, split by transcript strand inferred from the library type, summed per group.

Usage: strand_checks.py OUT_DIR SAMPLES_TSV [REF_DIR]
"""
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

CLUSTERS = {"K2": (4071, 4085), "K3": (2610, 2627)}
# PP_2628 (ABC transporter ATP-binding protein, - strand) is convergent with tssM3 (PP_2627, +);
# the two stop codons are 77 bp apart.
EXTRA_GENES = ["PP_2628"]
# gene -> (bin size, neighbour): bins run along the gene and on through the gap to the neighbour
BIN_GENES = {"PP_2627": (600, "PP_2628")}
PREV_COLS = ["system", "gene", "old_locus_tag", "prev_indep_s0_log2fc", "prev_indep_s0_padj"]


def fc_table(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def in_cluster(tag: str) -> str:
    m = re.fullmatch(r"PP_(\d{4})", str(tag))
    if not m:
        return ""
    n = int(m.group(1))
    return next((k for k, (lo, hi) in CLUSTERS.items() if lo <= n <= hi), "")


def reproduction(out: Path, samples: Path, ref: Path, bams: list[str], py: str) -> pd.DataFrame:
    work = Path("data/checks") / out.name
    work.mkdir(parents=True, exist_ok=True)
    fc = work / "fc_s0_geneonly.txt"
    if not (work / "fc_s0_geneonly.txt.summary").exists():
        with open(work / "fc_s0_geneonly.log", "w") as log:
            subprocess.run(["featureCounts", "-T", "4", "-p", "--countReadPairs", "-B", "-C",
                            "-s", "0", "-t", "gene", "-g", "locus_tag",
                            "--extraAttributes", "old_locus_tag,Name,gene_biotype",
                            "-a", str(ref / "annotation.gff"), "-o", str(fc), *bams],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
    de_old = work / "de_s0_geneonly.tsv"
    if not de_old.exists():
        with open(work / "deseq2_s0_geneonly.log", "w") as log:
            subprocess.run([py, "pipeline/deseq2.py", "--counts", str(fc), "--samples",
                            str(samples), "--label", "s0_geneonly", "--out", str(work)],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
    old = pd.read_csv(de_old, sep="\t", index_col=0, low_memory=False)
    new = pd.read_csv(out / "de/de_s0.tsv", sep="\t", index_col=0, low_memory=False)
    tgt = pd.read_csv("config/t6ss_targets.tsv", sep="\t", dtype={"old_locus_tag": str})
    raw = [c for c in new.columns if c.startswith("raw_")]
    rows = []
    for _, t in tgt.iterrows():
        r = {c: t[c] for c in PREV_COLS}
        hit = new.index[new["old_locus_tag"].astype(str).str.split(",").map(
            lambda v, o=t["old_locus_tag"]: o in v)]
        if len(hit):
            lt = hit[0]
            r["biotype"] = new.loc[lt, "gene_biotype"]
            if lt in old.index:
                r["log2fc_s0_tgene"] = old.loc[lt, "log2FoldChange"]
                r["padj_s0_tgene"] = old.loc[lt, "padj"]
                r["raw_total_s0_tgene"] = int(old.loc[lt, raw].sum())
            r["log2fc_s0"] = new.loc[lt, "log2FoldChange"]
            r["padj_s0"] = new.loc[lt, "padj"]
            r["raw_total_s0"] = int(new.loc[lt, raw].sum())
        rows.append(r)
    rep = pd.DataFrame(rows)
    rep["diff_tgene_vs_prev"] = (rep["log2fc_s0_tgene"] - rep["prev_indep_s0_log2fc"]).abs()
    rep["diff_s0_vs_prev"] = (rep["log2fc_s0"] - rep["prev_indep_s0_log2fc"]).abs()
    return rep


def strand_by_group(out: Path, meta: pd.DataFrame, call: str) -> pd.DataFrame:
    annot, sense = fc_table(out / f"counts/fc_s{call}.txt")
    _, anti = fc_table(out / f"counts/fc_s{'2' if call == '1' else '1'}.txt")
    de = pd.read_csv(out / f"de/de_s{call}.tsv", sep="\t", index_col=0, low_memory=False)
    sf = pd.Series({i: (de[f"raw_{i}"] / de[f"norm_{i}"]).dropna().median() for i in meta.index})
    groups = list(dict.fromkeys(meta["group"]))
    ref, alt = groups[0], groups[1]
    old = annot["old_locus_tag"].astype(str)
    keep = [lt for lt in annot.index if in_cluster(old[lt]) or old[lt] in EXTRA_GENES]
    rows = []
    for lt in sorted(keep, key=lambda g: (in_cluster(old[g]) or "Z", old[g])):
        r = {"cluster": in_cluster(old[lt]), "old_locus_tag": old[lt], "locus_tag": lt,
             "name_gff": annot.loc[lt, "Name"], "strand": annot.loc[lt, "Strand"]}
        for kind, tab in (("sense", sense), ("antisense", anti)):
            n = tab.loc[lt, meta.index] / sf
            a, b = n[meta["group"] == ref].mean(), n[meta["group"] == alt].mean()
            r[f"{kind}_{ref}"], r[f"{kind}_{alt}"] = round(a, 1), round(b, 1)
            r[f"{kind}_log2({alt}/{ref})"] = round(np.log2((b + 0.5) / (a + 0.5)), 2)
        tot = r[f"sense_{ref}"] + r[f"sense_{alt}"] + r[f"antisense_{ref}"] + r[f"antisense_{alt}"]
        r["antisense_%"] = round(100 * (r[f"antisense_{ref}"] + r[f"antisense_{alt}"]) / tot, 1) \
            if tot else np.nan
        r[f"deseq2_log2fc_s{call}"] = de.loc[lt, "log2FoldChange"]
        r[f"deseq2_padj_s{call}"] = de.loc[lt, "padj"]
        rows.append(r)
    return pd.DataFrame(rows)


def gff_gene(gff: Path, old_tag: str) -> tuple[str, int, int, str]:
    with open(gff) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] in ("gene", "pseudogene") and \
                    re.search(rf"old_locus_tag=([^;]*,)?{old_tag}(;|,|$)", f[8]):
                return f[0], int(f[3]), int(f[4]), f[6]
    raise SystemExit(f"{old_tag} not found in {gff}")


def strand_bins(meta: pd.DataFrame, bam_dir: Path, gff: Path, old_tag: str, step: int,
                neighbour: str, call: str) -> pd.DataFrame:
    chrom, start, end, gstrand = gff_gene(gff, old_tag)
    _, nstart, nend, _ = gff_gene(gff, neighbour)
    edges = list(range(start, end + 1, step)) + [end + 1]
    bins = [(edges[k], edges[k + 1] - 1, "gene") for k in range(len(edges) - 1)]
    if nstart > end + 1:                       # neighbour downstream on the + side
        bins.append((end + 1, nstart - 1, f"gap_to_{neighbour}"))
    elif nend < start - 1:                     # neighbour on the - side
        bins.insert(0, (nend + 1, start - 1, f"gap_to_{neighbour}"))
    rows = []
    for grp in dict.fromkeys(meta["group"]):
        counts = {b: {"+": 0, "-": 0} for b in bins}
        for i in meta.index[meta["group"] == grp]:
            with pysam.AlignmentFile(str(bam_dir / f"{i}.bam")) as bam:
                for b in bins:
                    for rd in bam.fetch(chrom, b[0] - 1, b[1]):
                        if not rd.is_read1 or not rd.is_proper_pair or rd.is_secondary \
                                or rd.is_supplementary:
                            continue
                        # RF (-s 2): R1 is antisense to the transcript; FR (-s 1): R1 is sense
                        r1_plus = not rd.is_reverse
                        tx_plus = r1_plus if call == "1" else not r1_plus
                        counts[b]["+" if tx_plus else "-"] += 1
        for b in bins:
            same = counts[b][gstrand]
            other = counts[b]["-" if gstrand == "+" else "+"]
            rows.append({"group": grp, "bin_start": b[0], "bin_end": b[1], "region": b[2],
                         f"sense_to_{old_tag}": same, f"antisense_to_{old_tag}": other})
    return pd.DataFrame(rows)


def main() -> None:
    out, samples = Path(sys.argv[1]), Path(sys.argv[2])
    ref = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("data/reference")
    py = sys.executable
    meta = pd.read_csv(samples, sep="\t", dtype=str).set_index("sample")
    call = (out / "strandedness_call.txt").read_text().strip()
    bam_dir = Path("data/bam") / out.name
    bams = [str(bam_dir / f"{i}.bam") for i in meta.index]
    chk = out / "checks"
    chk.mkdir(parents=True, exist_ok=True)

    rep = reproduction(out, samples, ref, bams, py)
    rep.to_csv(chk / "reproduction_check.tsv", sep="\t", index=False, float_format="%.4g")
    d = rep.dropna(subset=["diff_tgene_vs_prev"])
    print(f"[checks] reproduction at -s 0 -t gene: {len(d)} targets; max |diff| "
          f"{d['diff_tgene_vs_prev'].max():.4f} (with pseudogenes: "
          f"{rep['diff_s0_vs_prev'].max():.4f})")

    if call not in ("1", "2"):
        print("[checks] library unstranded: no sense/antisense checks")
        return
    sbg = strand_by_group(out, meta, call)
    sbg.to_csv(chk / "strand_by_group.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"[checks] wrote {chk / 'strand_by_group.tsv'} ({len(sbg)} genes)")
    for old_tag, (step, neighbour) in BIN_GENES.items():
        b = strand_bins(meta, bam_dir, ref / "annotation.gff", old_tag, step, neighbour, call)
        b.to_csv(chk / f"{old_tag}_strand_bins.tsv", sep="\t", index=False)
        print(f"[checks] wrote {chk / f'{old_tag}_strand_bins.tsv'}")
        print(b.to_string(index=False))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Descriptive summary for a stranded study without a two-group test (task T4, GSE333645).

Needs pipeline/run_study.sh output (counts at -s 0/1/2, strandedness call, -Q 10 at both
strands) and pipeline/readthrough.py output in OUT/checks/. Writes:
  OUT/counts/normalized_s<call>.tsv  DESeq2 size-factor-normalised counts (PyDESeq2 ratio method)
  OUT/hcp2_hcp3.tsv                  hcp2 / hcp3 sense and antisense, all reads vs MAPQ >= 10
  OUT/hcp3_audit_check.tsv           the earlier audit's read definition, side by side
  OUT/tssM3_PP_2628.tsv              sense / antisense counts and read-through metrics per sample
  OUT/SUMMARY.md
n = 2 per condition: descriptive only, no significance tests.

Usage: describe_study.py OUT_DIR SAMPLES_TSV
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from pydeseq2.dds import DeseqDataSet

sys.path.insert(0, str(Path(__file__).resolve().parent))
from summarize import qc_table  # noqa: E402

CHROM = "NC_002947.4"
HCP = {"PP_4082": "hcp2", "PP_2615": "hcp3"}
PAIR = {"PP_2627": "tssM3", "PP_2628": "PP_2628"}
# Earlier audit (GSE333645 BAMs in Colab): hcp3, R2 reads, proper pairs, MAPQ >= 10, sense/antisense
AUDIT_HCP3 = {"SRR38883650": (1, 42), "SRR38883649": (4, 59), "SRR38883648": (5, 127),
              "SRR38883647": (4, 121), "SRR38883646": (0, 56), "SRR38883645": (0, 92)}


def fc_table(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def locus(annot: pd.DataFrame, old: str) -> str:
    return annot.index[annot["old_locus_tag"].astype(str).str.split(",").map(lambda v: old in v)][0]


def r2_counts(bam: Path, chrom: str, start: int, end: int, gene_strand: str) -> tuple[int, int]:
    """Audit read definition: R2 reads, proper pair, MAPQ >= 10, overlapping [start, end] (1-based);
    RF library, so R2 on the gene's strand = sense."""
    se = an = 0
    with pysam.AlignmentFile(str(bam)) as fh:
        for r in fh.fetch(chrom, start - 1, end):
            if not r.is_read2 or not r.is_proper_pair or r.mapping_quality < 10 \
                    or r.is_secondary or r.is_supplementary:
                continue
            on_plus = not r.is_reverse
            if on_plus == (gene_strand == "+"):
                se += 1
            else:
                an += 1
    return se, an


def main() -> None:
    out, samples = Path(sys.argv[1]), Path(sys.argv[2])
    meta = pd.read_csv(samples, sep="\t", dtype=str).set_index("sample")
    ids = list(meta.index)
    call = (out / "strandedness_call.txt").read_text().strip()
    if call not in ("1", "2"):
        raise SystemExit(f"strandedness call is -s {call}; this summary needs a stranded library")
    anti = "2" if call == "1" else "1"
    annot, sense = fc_table(out / f"counts/fc_s{call}.txt")
    _, antis = fc_table(out / f"counts/fc_s{anti}.txt")
    _, sense_q = fc_table(out / f"counts/fc_s{call}_Q10.txt")
    _, antis_q = fc_table(out / f"counts/fc_s{anti}_Q10.txt")
    sense, antis, sense_q, antis_q = (t[ids] for t in (sense, antis, sense_q, antis_q))

    # DESeq2 size factors (ratio method) on the sense table, all samples, no test
    m = meta[["group"]].copy()
    dds = DeseqDataSet(counts=sense.T, metadata=m, design="~group")
    dds.fit_size_factors()
    sf = pd.Series(np.asarray(dds.obs["size_factors"]), index=ids)
    norm = sense.div(sf, axis=1)
    keep = [c for c in ["old_locus_tag", "Name", "gene_biotype", "Strand"] if c in annot.columns]
    annot[keep].join(norm.round(2)).to_csv(out / f"counts/normalized_s{call}.tsv", sep="\t")

    bam_dir = Path("data/bam") / out.name
    hrows, arows = [], []
    for old, nm in HCP.items():
        lt = locus(annot, old)
        st, s0, e0 = annot.loc[lt, "Strand"], int(annot.loc[lt, "Start"]), int(annot.loc[lt, "End"])
        for i in ids:
            sa, sq, aa, aq = (int(t.loc[lt, i]) for t in (sense, sense_q, antis, antis_q))
            hrows.append({"gene": nm, "old_locus_tag": old, "sample": i, "group": meta.loc[i, "group"],
                          "sense_all": sa, "sense_mapq10": sq,
                          "sense_kept_%": round(100 * sq / sa, 1) if sa else np.nan,
                          "antisense_all": aa, "antisense_mapq10": aq,
                          "antisense_kept_%": round(100 * aq / aa, 1) if aa else np.nan,
                          "antisense_%_all": round(100 * aa / (sa + aa), 1) if sa + aa else np.nan,
                          "antisense_%_mapq10": round(100 * aq / (sq + aq), 1) if sq + aq else np.nan,
                          "sense_norm": round(sa / sf[i], 1)})
            r2s, r2a = r2_counts(bam_dir / f"{i}.bam", CHROM, s0, e0, st)
            row = {"gene": nm, "sample": i, "group": meta.loc[i, "group"],
                   "R2_sense": r2s, "R2_antisense": r2a}
            if nm == "hcp3" and i in AUDIT_HCP3:
                row["audit_sense"], row["audit_antisense"] = AUDIT_HCP3[i]
            arows.append(row)
    hcp = pd.DataFrame(hrows)
    hcp.to_csv(out / "hcp2_hcp3.tsv", sep="\t", index=False)
    aud = pd.DataFrame(arows)
    aud.to_csv(out / "hcp3_audit_check.tsv", sep="\t", index=False)

    # tssM3 / PP_2628
    trow = []
    fr = out / "checks/readthrough_fragments.tsv"
    wn = out / "checks/readthrough_windows.tsv"
    frag = pd.read_csv(fr, sep="\t") if fr.exists() else None
    win = pd.read_csv(wn, sep="\t") if wn.exists() else None
    for i in ids:
        r = {"sample": i, "group": meta.loc[i, "group"], "size_factor": round(sf[i], 4)}
        for old, nm in PAIR.items():
            lt = locus(annot, old)
            r[f"{nm}_sense_raw"] = int(sense.loc[lt, i])
            r[f"{nm}_antisense_raw"] = int(antis.loc[lt, i])
            r[f"{nm}_sense_norm"] = round(sense.loc[lt, i] / sf[i], 1)
            r[f"{nm}_antisense_norm"] = round(antis.loc[lt, i] / sf[i], 1)
        r["tssM3_antisense_%"] = round(100 * r["tssM3_antisense_raw"] /
                                       max(1, r["tssM3_sense_raw"] + r["tssM3_antisense_raw"]), 1)
        if frag is not None:
            fm = frag[(frag["sample"] == i) & (frag["strand"] == "-")].iloc[0]
            r["minus_frag_inside_PP_2628"] = int(fm["inside_PP_2628"])
            r["minus_frag_cross_PP_2628_stop"] = int(fm["across_PP_2628_stop_total"])
            r["cross/inside"] = round(fm["across_PP_2628_stop_total"] / fm["inside_PP_2628"], 3) \
                if fm["inside_PP_2628"] else np.nan
        if win is not None:
            wm = win[(win["sample"] == i) & (win["strand"] == "-")].iloc[0]
            r["minus_depth_PP_2628_last100"] = wm["PP_2628_last100"]
            r["minus_depth_gap"] = wm["gap"]
            r["minus_depth_tssM3_last100"] = wm["tssM3_last100"]
            r["gap/PP_2628_end"] = round(wm["gap"] / wm["PP_2628_last100"], 2) \
                if wm["PP_2628_last100"] else np.nan
        trow.append(r)
    tm = pd.DataFrame(trow)
    tm.to_csv(out / "tssM3_PP_2628.tsv", sep="\t", index=False)
    rho = tm["PP_2628_sense_norm"].corr(tm["tssM3_antisense_norm"], method="spearman")
    pear = np.corrcoef(np.log2(tm["PP_2628_sense_norm"] + 1), np.log2(tm["tssM3_antisense_norm"] + 1))[0, 1]

    strand = pd.read_csv(out / "strandedness.tsv", sep="\t", index_col=0)
    qc = qc_table(out, ids, call)
    qc.insert(0, "group", meta.loc[qc.index, "group"])
    h3 = hcp[hcp["gene"] == "hcp3"]
    h2 = hcp[hcp["gene"] == "hcp2"]
    a3 = aud[aud["gene"] == "hcp3"]
    label = {"1": "forward (-s 1)", "2": "reverse (RF, -s 2)"}[call]
    md = [f"# {out.name}: counts, hcp2 / hcp3 and tssM3 / PP_2628 (task T4)", "",
          f"Strandedness call: **-s {call}** ({label}). Conditions: "
          f"{', '.join(dict.fromkeys(meta['group']))}; n = 2 each, so everything below is "
          "descriptive (no tests). Pipeline as for GSE281821 (fastp, Bowtie2 --very-sensitive, "
          "featureCounts `-p --countReadPairs -B -C -t gene,pseudogene`). DESeq2-normalised "
          f"counts (size factors over all six samples, sense table): `counts/normalized_s{call}.tsv`.", "",
          "## Strandedness (featureCounts assigned pairs)", "", strand.astype(object).to_markdown(), "",
          "## QC", "", qc.astype(object).to_markdown(), "",
          "## hcp2 (PP_4082) and hcp3 (PP_2615): sense / antisense, all pairs vs MAPQ ≥ 10", "",
          "featureCounts pairs (`-Q 10`: at least one mate MAPQ ≥ 10). `kept_%` = MAPQ ≥ 10 / all.", "",
          hcp.drop(columns=["old_locus_tag"]).to_markdown(index=False), "",
          f"- hcp3: {int(h3['antisense_all'].sum())} antisense vs {int(h3['sense_all'].sum())} "
          f"sense pairs in total ({100 * h3['antisense_all'].sum() / (h3['antisense_all'].sum() + h3['sense_all'].sum()):.0f} % "
          f"antisense); at MAPQ ≥ 10 {int(h3['antisense_mapq10'].sum())} vs "
          f"{int(h3['sense_mapq10'].sum())}.",
          f"- hcp2: {int(h2['antisense_all'].sum())} antisense vs {int(h2['sense_all'].sum())} "
          f"sense pairs; at MAPQ ≥ 10 {int(h2['antisense_mapq10'].sum())} vs "
          f"{int(h2['sense_mapq10'].sum())}.",
          f"- Sense pairs kept at MAPQ ≥ 10: hcp2 {100 * h2['sense_mapq10'].sum() / max(1, h2['sense_all'].sum()):.0f} %, "
          f"hcp3 {100 * h3['sense_mapq10'].sum() / max(1, h3['sense_all'].sum()):.0f} %; antisense pairs kept: "
          f"hcp2 {100 * h2['antisense_mapq10'].sum() / max(1, h2['antisense_all'].sum()):.0f} %, "
          f"hcp3 {100 * h3['antisense_mapq10'].sum() / max(1, h3['antisense_all'].sum()):.0f} %.", "",
          "### Reproduction of the earlier audit (hcp3; R2 reads, proper pairs, MAPQ ≥ 10)", "",
          a3.drop(columns=["gene"]).to_markdown(index=False), "",
          ("No earlier audit values for these samples." if "audit_sense" not in a3 else
           "Identical to the audit in every sample." if
           (a3["R2_sense"] == a3["audit_sense"]).all() and
           (a3["R2_antisense"] == a3["audit_antisense"]).all() else
           "Differs from the audit in: " + ", ".join(
               a3.loc[(a3["R2_sense"] != a3["audit_sense"]) |
                      (a3["R2_antisense"] != a3["audit_antisense"]), "sample"]) + "."), "",
          "hcp2 with the same read definition:", "",
          aud[aud["gene"] == "hcp2"].drop(columns=["gene"]).dropna(axis=1, how="all").to_markdown(index=False), "",
          "## tssM3 (PP_2627) / PP_2628", "",
          "featureCounts pairs (sense / antisense raw and normalised) and the read-through "
          "metrics of `pipeline/readthrough.py` (minus-strand fragments, proper pairs, both mates "
          "MAPQ ≥ 10; depth = mean fragment depth / size factor; figure "
          "`checks/readthrough_coverage.png`).", "",
          tm.to_markdown(index=False), "",
          f"- Correlation across the {len(ids)} samples between PP_2628 sense and tssM3 antisense "
          f"(normalised): Spearman ρ = {rho:.2f}, Pearson r on log2(x + 1) = {pear:.2f} "
          "(descriptive).", ""]
    if (out / "NOTES.md").exists():
        md += ["Interpretation: `NOTES.md`.", ""]
    (out / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

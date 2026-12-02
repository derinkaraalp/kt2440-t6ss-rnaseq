#!/usr/bin/env python3
"""Task T2: is PP_2628 up wherever tssM3 is 'up on its own' in João's package?

For each contrast in config/tssM3_only_contrasts.tsv whose study has been counted
(results/<GSE>/counts/, by pipeline/run_study.sh):
  * PyDESeq2 (pipeline/deseq2.py, same settings as T1) at -s 0, and also at the called
    strandedness when the study is stranded -> results/<GSE>/de/de_<pair>_s<k>.tsv
  * tssM3 (PP_2627), PP_2628, vasI3 (PP_2625), tssA3 (PP_2626) log2FC / padj
  * stranded studies: tssM3 sense log2FC (DESeq2 at the called strandedness), antisense log2FC
    (descriptive: mean normalised antisense counts, sense-table size factors, pseudocount 0.5)
    and antisense % of all tssM3 reads in the contrast's samples
  * read-start stack check inside tssM3 (sense strand where the library is stranded): the most
    common read start among the condition samples, its share of tssM3 reads (+-75 bp) and the
    descriptive log2FC without those reads. Added after GSE287362, where one read stack inside
    tssM3 carried almost all of the 'tssM3 up' signal.
Writes results/tssM3_only/{SUMMARY.md, contrasts.tsv (incl. the stack check columns),
per_sample_counts.tsv, qc.tsv}.

Reading rules (docs/TASKS.md): tssM3 up together with PP_2628 up (log2FC > 1) fits read-through;
tssM3 up while PP_2628 is flat argues against it; in a stranded study the sense / antisense split
decides. Thresholds used here: 'up' = log2FC > 0.5 for tssM3 (our count), PP_2628 'up' > 1,
'flat' = |log2FC| < 0.5.

Usage: tssM3_only.py      (run from the repository root)
"""
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
from summarize import qc_table  # noqa: E402

CONTRASTS = Path("config/tssM3_only_contrasts.tsv")
SAMPLES = Path("config/tssM3_only_samples.tsv")
OUT = Path("results/tssM3_only")
GENES = {"PP_2627": "tssM3", "PP_2628": "PP_2628", "PP_2625": "vasI3", "PP_2626": "tssA3"}
UP, RT, FLAT, ALPHA = 0.5, 1.0, 0.5, 0.05
CHROM = "NC_002947.4"
STACK_HALF = 75          # bp either side of the top read start
STACK_FLAG = 30.0        # % of condition tssM3 reads in the stack window that gets flagged
LABEL = {"0": "unstranded", "1": "forward (-s 1)", "2": "reverse (-s 2)"}


def fc_table(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def locus(annot: pd.DataFrame, old: str) -> str:
    hit = annot.index[annot["old_locus_tag"].astype(str).str.split(",").map(lambda v: old in v)]
    if not len(hit):
        raise SystemExit(f"{old} not in annotation")
    return hit[0]


def size_factors(counts: pd.DataFrame) -> pd.Series:
    """DESeq2 median-of-ratios over genes with a non-zero count in every sample."""
    c = counts[(counts > 0).all(axis=1)]
    lg = np.log(c)
    return np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))


def deseq(counts: Path, sheet: Path, label: str, outdir: Path, ref: str, alt: str) -> pd.DataFrame:
    dest = outdir / f"de_{label}.tsv"
    if not dest.exists():
        outdir.mkdir(parents=True, exist_ok=True)
        with open(outdir / f"de_{label}.log", "w") as log:
            subprocess.run([sys.executable, "pipeline/deseq2.py", "--counts", str(counts),
                            "--samples", str(sheet), "--label", label, "--out", str(outdir),
                            "--ref", ref, "--alt", alt],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
    return pd.read_csv(dest, sep="\t", index_col=0, low_memory=False)


def fmt(lfc: float, padj: float | None = None) -> str:
    if pd.isna(lfc):
        return "n.t."                                  # not tested (filtered: total < 10)
    s = f"{lfc:+.2f}"
    if padj is not None:
        s += f" ({padj:.2g})" if pd.notna(padj) else " (n.a.)"
    return s


def read_starts(bam: Path, start: int, end: int, gene_plus: bool, call: str | None) -> Counter:
    """Leftmost positions of primary MAPQ >= 10 reads starting inside [start, end] on the gene's
    sense strand (both strands when the library is unstranded). Single-end reads count as R1."""
    out: Counter = Counter()
    with pysam.AlignmentFile(str(bam)) as fh:
        for r in fh.fetch(CHROM, start - 1, end):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < 10:
                continue
            if not (start - 1 <= r.reference_start < end):
                continue
            if call in ("1", "2"):
                first = r.is_read1 or not r.is_paired
                plus = not r.is_reverse
                tx_plus = (plus if first else not plus) if call == "1" else \
                          ((not plus) if first else plus)
                if tx_plus != gene_plus:
                    continue
            out[r.reference_start + 1] += 1
    return out


def stack_check(starts: dict, sf: pd.Series, cond: list, ctrl: list) -> dict:
    pooled = sum((starts[i] for i in cond), Counter())
    if not pooled:
        return {}
    top = pooled.most_common(1)[0][0]
    win = lambda c: sum(v for k, v in c.items() if abs(k - top) <= STACK_HALF)  # noqa: E731
    tot = {i: sum(starts[i].values()) for i in cond + ctrl}
    st = {i: win(starts[i]) for i in cond + ctrl}
    share = lambda ids: 100 * sum(st[i] for i in ids) / max(1, sum(tot[i] for i in ids))  # noqa: E731
    mean = lambda ids, k: np.mean([(tot[i] - k * st[i]) / sf[i] for i in ids])  # noqa: E731
    lf = lambda k: np.log2((mean(cond, k) + 0.5) / (mean(ctrl, k) + 0.5))  # noqa: E731
    return {"stack_top_start": top, "stack_share_cond_%": round(share(cond), 1),
            "stack_share_ctrl_%": round(share(ctrl), 1),
            "tssM3_reads_log2fc_all": lf(0), "tssM3_reads_log2fc_without_stack": lf(1)}


def verdict(r: dict) -> str:
    m3, p28 = r["tssM3_log2fc_s0"], r["PP_2628_log2fc_s0"]
    if pd.isna(m3):
        return "no data"
    if m3 <= UP:
        out = [f"tssM3 not up in our -s 0 count ({m3:+.2f})"]
    elif pd.isna(p28):
        out = ["tssM3 up; PP_2628 not tested"]
    elif p28 > RT:
        out = [f"tssM3 up ({m3:+.2f}) with PP_2628 up ({p28:+.2f}): fits read-through"]
    elif abs(p28) < FLAT:
        out = [f"tssM3 up ({m3:+.2f}) while PP_2628 is flat ({p28:+.2f}): argues against read-through"]
    elif p28 <= -FLAT:
        out = [f"tssM3 up ({m3:+.2f}) while PP_2628 goes down ({p28:+.2f}): argues against read-through"]
    else:
        out = [f"tssM3 up ({m3:+.2f}), PP_2628 only moderately up ({p28:+.2f}): inconclusive"]
    if r.get("stranded"):
        se, sp, an = r["tssM3_sense_log2fc"], r["tssM3_sense_padj"], r["tssM3_antisense_log2fc"]
        if pd.notna(se) and se > UP and pd.notna(sp) and sp < ALPHA:
            out.append(f"stranded: tssM3 sense itself is up ({se:+.2f}, padj {sp:.2g})")
        elif pd.notna(an) and an > UP:
            out.append(f"stranded: the rise is antisense (sense {fmt(se, sp)}, antisense {an:+.2f})")
        else:
            out.append(f"stranded: neither strand clearly up (sense {fmt(se, sp)}, antisense "
                       f"{fmt(an)})")
    if pd.notna(r.get("stack_share_cond_%")) and r["stack_share_cond_%"] >= STACK_FLAG:
        out.append(f"caution: {r['stack_share_cond_%']:.0f} % of the condition's tssM3 reads start "
                   f"within {STACK_HALF} bp of {r['stack_top_start']:,} (one read stack); without "
                   f"them tssM3 changes {r['tssM3_reads_log2fc_without_stack']:+.2f} instead of "
                   f"{r['tssM3_reads_log2fc_all']:+.2f}")
    return "; ".join(out)


def main() -> None:
    con = pd.read_csv(CONTRASTS, sep="\t")
    sam = pd.read_csv(SAMPLES, sep="\t", dtype=str).set_index("sample")
    OUT.mkdir(parents=True, exist_ok=True)
    rows, per_sample, qcs, strands, notes = [], [], [], [], []

    for st in dict.fromkeys(con["study"]):
        out = Path("results") / st
        ids = list(sam.index[sam["study"] == st])
        if not (out / "counts/fc_s0.txt.summary").exists():
            notes.append(f"{st}: not counted (see logs/{st}.log); its contrasts are skipped.")
            continue
        layout = (out / "counts/layout.txt").read_text().strip()
        callf = out / "strandedness_call.txt"
        call = callf.read_text().strip() if callf.exists() else None
        stranded = call in ("1", "2")
        if call is None:
            notes.append(f"{st}: no consistent strandedness call; -s 0 only.")
        if (out / "strandedness.tsv").exists():
            s = pd.read_csv(out / "strandedness.tsv", sep="\t", index_col=0)
            s.insert(0, "study", st)
            strands.append(s)
        q = qc_table(out, ids, call or "0")
        annot, c0 = fc_table(out / "counts/fc_s0.txt")
        paired = layout == "PAIRED"
        pick = lambda pe, se: q[pe if paired else se] if (pe if paired else se) in q else np.nan  # noqa: E731
        u = pd.DataFrame(index=q.index)
        u["study"], u["group"], u["layout"] = st, sam.loc[q.index, "group"], layout
        u["input (pairs / reads)"] = pick("read_pairs_raw", "reads_raw")
        u["after fastp"] = pick("read_pairs_trimmed", "reads_trimmed")
        u["runs"] = q["runs"].fillna(1) if "runs" in q else 1
        u["aligned_%"] = q["bowtie2_overall_%"]
        u["aligned_once_%"] = pick("concordant_1x_%", "aligned_1x_%")
        u["assigned_s0_%"] = q["assigned_s0_%"]
        u["assigned_called_s_%"] = q[f"assigned_s{call}_%"] if call and f"assigned_s{call}_%" in q \
            else np.nan
        rrna = annot.index[annot["gene_biotype"].astype(str) == "rRNA"]
        u["rRNA_%_of_assigned_s0"] = (100 * c0.loc[rrna, ids].sum() / c0[ids].sum()).round(1)
        for k in ("input (pairs / reads)", "after fastp", "runs"):
            u[k] = pd.to_numeric(u[k], errors="coerce").round().astype("Int64")
        qcs.append(u)

        lt = {g: locus(annot, g) for g in GENES}
        if stranded:
            _, cs = fc_table(out / f"counts/fc_s{call}.txt")
            _, ca = fc_table(out / f"counts/fc_s{'2' if call == '1' else '1'}.txt")
        sf = size_factors(c0[ids])
        tss = annot.loc[lt["PP_2627"]]
        bam_dir = Path("data/bam") / st
        starts = {i: read_starts(bam_dir / f"{i}.bam", int(tss["Start"]), int(tss["End"]),
                                 tss["Strand"] == "+", call) for i in ids}
        for i in ids:
            r = {"study": st, "sample": i, "group": sam.loc[i, "group"], "size_factor_s0": sf[i]}
            for g in ("PP_2627", "PP_2628"):
                r[f"{g}_raw_s0"] = int(c0.loc[lt[g], i])
                r[f"{g}_norm_s0"] = round(c0.loc[lt[g], i] / sf[i], 1)
                if stranded:
                    r[f"{g}_sense_raw"] = int(cs.loc[lt[g], i])
                    r[f"{g}_antisense_raw"] = int(ca.loc[lt[g], i])
            per_sample.append(r)

        for _, x in con[con["study"] == st].iterrows():
            pid = x["pair_id"]
            cond_ids, ctrl_ids = x["cond_srx"].split(","), x["ctrl_srx"].split(",")
            alt, ref = sam.loc[cond_ids[0], "group"], sam.loc[ctrl_ids[0], "group"]
            sheet = out / "contrasts" / f"{pid}.tsv"
            sheet.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame({"sample": ctrl_ids + cond_ids,
                          "group": [ref] * len(ctrl_ids) + [alt] * len(cond_ids)}
                         ).to_csv(sheet, sep="\t", index=False)
            d0 = deseq(out / "counts/fc_s0.txt", sheet, f"{pid}_s0", out / "de", ref, alt)
            r = {"pair_id": pid, "study": st, "contrast": x["contrast"],
                 "n_cond": len(cond_ids), "n_ctrl": len(ctrl_ids), "layout": layout,
                 "strandedness": LABEL.get(call, "no consistent call"), "stranded": stranded,
                 "joao_tssM3": x["joao_log2fc_tssM3"], "joao_tssA3": x["joao_log2fc_tssA3"],
                 "joao_vasI3": x["joao_log2fc_vasI3"]}
            for g, nm in GENES.items():
                r[f"{nm}_log2fc_s0"] = d0.loc[lt[g], "log2FoldChange"]
                r[f"{nm}_padj_s0"] = d0.loc[lt[g], "padj"]
            if stranded:
                ds = deseq(out / f"counts/fc_s{call}.txt", sheet, f"{pid}_s{call}", out / "de",
                           ref, alt)
                for g, nm in (("PP_2627", "tssM3_sense"), ("PP_2628", "PP_2628_sense")):
                    r[f"{nm}_log2fc"] = ds.loc[lt[g], "log2FoldChange"]
                    r[f"{nm}_padj"] = ds.loc[lt[g], "padj"]
                sfs = pd.Series({i: (ds[f"raw_{i}"] / ds[f"norm_{i}"]).dropna().median()
                                 for i in cond_ids + ctrl_ids})
                na = ca.loc[lt["PP_2627"], cond_ids + ctrl_ids] / sfs
                a_c, a_r = na[cond_ids].mean(), na[ctrl_ids].mean()
                r["tssM3_antisense_log2fc"] = np.log2((a_c + 0.5) / (a_r + 0.5))
                se = cs.loc[lt["PP_2627"], cond_ids + ctrl_ids].sum()
                an = ca.loc[lt["PP_2627"], cond_ids + ctrl_ids].sum()
                r["tssM3_antisense_%"] = round(100 * an / (se + an), 1) if se + an else np.nan
            sfc = pd.Series({i: (ds if stranded else d0)[f"raw_{i}"].div(
                (ds if stranded else d0)[f"norm_{i}"]).dropna().median() for i in cond_ids + ctrl_ids})
            r.update(stack_check(starts, sfc, cond_ids, ctrl_ids))
            r["verdict"] = verdict(r)
            rows.append(r)

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "contrasts.tsv", sep="\t", index=False, float_format="%.4g")
    ps = pd.DataFrame(per_sample)
    ps.to_csv(OUT / "per_sample_counts.tsv", sep="\t", index=False, float_format="%.4g")
    qc = pd.concat(qcs) if qcs else pd.DataFrame()
    qc.to_csv(OUT / "qc.tsv", sep="\t", float_format="%.4g")

    md = ["# tssM3-only contrasts (task T2): is PP_2628 up as well?", "",
          "João's package shows tssM3 (PP_2627) up on its own in these six contrasts. In GSE281821 "
          "the tssM3 signal was antisense, next to the convergent PP_2628 (− strand), which was "
          "itself up (`results/GSE281821/NOTES.md`). Here each contrast is recounted from the "
          "FASTQ files with the same pipeline as T1 (featureCounts `-t gene,pseudogene`; "
          "PyDESeq2 0.5.2, `~group`, total count ≥ 10, no shrinkage).", "",
          "João's log2FC is log2((mean TPM + 1) ratio) minus the genome-median shift: compare "
          "direction and rough size, not exact values. Thresholds used for the verdict: tssM3 "
          f"'up' = our log2FC > {UP}; PP_2628 'up' > {RT}; 'flat' = |log2FC| < {FLAT}. "
          "n.t. = not tested (total count < 10). padj in brackets.", ""]
    if len(res):
        t = pd.DataFrame({
            "pair": res["pair_id"], "study": res["study"], "contrast": res["contrast"],
            "n (cond/ctrl)": res["n_cond"].astype(str) + "/" + res["n_ctrl"].astype(str),
            "layout": res["layout"], "strandedness": res["strandedness"],
            "João tssM3": res["joao_tssM3"].map(lambda v: f"{v:+.2f}"),
            "tssM3 s0": [fmt(a, b) for a, b in zip(res["tssM3_log2fc_s0"], res["tssM3_padj_s0"])],
            "PP_2628 s0": [fmt(a, b) for a, b in zip(res["PP_2628_log2fc_s0"],
                                                     res["PP_2628_padj_s0"])],
            "vasI3 s0 (João)": [f"{fmt(a, b)} ({j:+.2f})" for a, b, j in
                                zip(res["vasI3_log2fc_s0"], res["vasI3_padj_s0"], res["joao_vasI3"])],
            "tssA3 s0 (João)": [f"{fmt(a, b)} ({j:+.2f})" for a, b, j in
                                zip(res["tssA3_log2fc_s0"], res["tssA3_padj_s0"], res["joao_tssA3"])],
        })
        md += ["## Per contrast (-s 0, unstranded count)", "", t.to_markdown(index=False), ""]
        sr = res[res["stranded"]]
        if len(sr):
            t2 = pd.DataFrame({
                "pair": sr["pair_id"], "strandedness": sr["strandedness"],
                "tssM3 sense": [fmt(a, b) for a, b in zip(sr["tssM3_sense_log2fc"],
                                                          sr["tssM3_sense_padj"])],
                "tssM3 antisense (descriptive)": sr["tssM3_antisense_log2fc"].map(fmt),
                "tssM3 antisense %": sr["tssM3_antisense_%"],
                "PP_2628 sense": [fmt(a, b) for a, b in zip(sr["PP_2628_sense_log2fc"],
                                                            sr["PP_2628_sense_padj"])]})
            md += ["## Stranded studies: tssM3 sense vs antisense", "",
                   "Sense: DESeq2 on the count at the called strandedness. Antisense: mean "
                   "normalised antisense counts (sense-table size factors), log2((cond + 0.5) / "
                   "(ctrl + 0.5)), no test. Antisense %: share of all tssM3 reads in the "
                   "contrast's samples.", "", t2.to_markdown(index=False), ""]
        if "stack_share_cond_%" in res.columns:
            t3 = pd.DataFrame({
                "pair": res["pair_id"], "top read start": res["stack_top_start"].map(
                    lambda v: f"{int(v):,}" if pd.notna(v) else ""),
                f"cond reads within ±{STACK_HALF} bp (%)": res["stack_share_cond_%"],
                f"ctrl reads within ±{STACK_HALF} bp (%)": res["stack_share_ctrl_%"],
                "tssM3 reads log2FC, all": res["tssM3_reads_log2fc_all"].map(fmt),
                "without the stack": res["tssM3_reads_log2fc_without_stack"].map(fmt)})
            md += ["## Read-start stacks inside tssM3", "",
                   "Primary reads, MAPQ ≥ 10, starting inside tssM3 on its sense strand (both "
                   "strands for unstranded studies). Top read start = most common start among the "
                   "condition samples. log2FC here is descriptive (reads / DESeq2 size factors, "
                   f"pseudocount 0.5). A contrast is flagged when ≥ {STACK_FLAG:.0f} % of the "
                   "condition's tssM3 reads come from one stack: then the 'tssM3 up' signal is a "
                   "short RNA (or duplicate) species, not tssM3 mRNA.", "",
                   t3.to_markdown(index=False), ""]
        rt = []
        for st in dict.fromkeys(res["study"]):
            ck = Path("results") / st / "checks"
            if not (ck / "readthrough_fragments.tsv").exists():
                continue
            f = pd.read_csv(ck / "readthrough_fragments.tsv", sep="\t")
            w = pd.read_csv(ck / "readthrough_windows.tsv", sep="\t")
            m = f[f["strand"] == "-"].set_index("sample")
            pl = f[f["strand"] == "+"].set_index("sample")
            wm = w[w["strand"] == "-"].set_index("sample")
            d = pd.DataFrame({"study": st, "group": m["group"],
                              "PP_2628 3' end depth": wm["PP_2628_last100"],
                              "cross / inside": m["across_PP_2628_stop_total"] / m["inside_PP_2628"],
                              "gap / PP_2628 end": wm["gap"] / wm["PP_2628_last100"],
                              "tssM3 last 100 bp / PP_2628 end": wm["tssM3_last100"] / wm["PP_2628_last100"],
                              "plus-strand crossing": pl["across_PP_2628_stop_total"]})
            rt.append(d.groupby(["study", "group"], sort=False).mean().round(3).reset_index())
        if rt:
            md += ["## Read-through fragment test (paired-end stranded studies)", "",
                   "`pipeline/readthrough.py` (as in T3): minus-strand fragments (PP_2628 sense = "
                   "tssM3 antisense), proper pairs, both mates MAPQ ≥ 10; group means. cross / "
                   "inside = fragments crossing the PP_2628 stop per fragment inside PP_2628; depth "
                   "ratios relative to the last 100 bp of PP_2628. Read-through predicts a similar "
                   "cross / inside ratio in every group and gap depth close to the PP_2628 end. "
                   "Figure: `results/<GSE>/checks/readthrough_coverage.png`.", "",
                   pd.concat(rt).to_markdown(index=False, floatfmt=".3g"), ""]
        md += ["## Reading, per contrast", ""]
        md += [f"- **{r.pair_id}** ({r.study}, {r.contrast}): {r.verdict}." for r in res.itertuples()]
        md += [""]
    if notes:
        md += ["## Skipped / incomplete", ""] + [f"- {n}" for n in notes] + [""]
    if strands:
        md += ["## Strandedness (featureCounts assigned; frac_s1 = s1 / (s1 + s2))", "",
               pd.concat(strands).astype(object).to_markdown(), ""]
    if len(qc):
        md += ["## QC", "",
               "Paired-end: read pairs, `aligned_once_%` = concordantly exactly once; single-end: "
               "reads, aligned exactly once. `assigned_called_s_%` = featureCounts at the called "
               "strandedness. GSE287362 is known to contain non-KT2440 reads, so a low alignment "
               "rate there is expected. A high rRNA share (GSE118554: > 90 %) leaves few mRNA reads "
               "and many multi-mapped reads (rRNA operons), hence the low `aligned_once_%`.", "",
               qc.astype(object).to_markdown(), ""]
    if len(ps):
        md += ["## PP_2627 (tssM3) and PP_2628 per sample", "",
               "Raw -s 0 counts (read pairs for paired-end, reads for single-end) and counts "
               "divided by study-wide DESeq2-style size factors; for stranded studies also sense "
               "and antisense raw counts.", "",
               ps.astype(object).to_markdown(index=False), ""]
    md += ["Tables: `contrasts.tsv`, `per_sample_counts.tsv`, `qc.tsv`; DESeq2 per contrast: "
           "`results/<GSE>/de/de_<pair>_s<k>.tsv`.", ""]
    (OUT / "SUMMARY.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

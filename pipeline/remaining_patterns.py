#!/usr/bin/env python3
"""Task T9: do the other two K3 patterns of João's package survive strand-aware counting?

Patterns (config/remaining_patterns_contrasts.tsv):
  both_units  - ALE GalactoseA6 and HNS_protein delta-turA; the main support for an internal
                promoter around PP_2624/PP_2625.
  unitB_only  - NaCl in two independent studies (GSE85475 at 7 and 60 min, GSE322955), peaking
                at tssB3 (PP_2624).

K3 unit A (PP_2625-2627, + strand) and unit B (PP_2610-2624, - strand) are on opposite strands,
so an unstranded count can produce either pattern without any sense transcription (T6, T8).

For each contrast this runs PyDESeq2 (pipeline/deseq2.py, settings as in T1/T2) at -s 0 and, when
the study is stranded, at the called strandedness, then reports per gene and per unit:
João's log2FC, ours unstranded, ours sense-only, and the antisense share of the reads.

Two cases the task calls out:
  * SRX2012748 is the shared control of both GSE85475 contrasts and is a known bad run (45.77 %
    alignment in João's processing, 48.05 % in the owner's; he excluded it). Each GSE85475
    contrast is therefore run twice, with and without it, and our own alignment rate is reported.
  * ALE1 is cross-study: the condition is in results/ALE/ and the control is the GSE149827 WT
    glucose M9 samples in results/GSE149827/. Their count tables are merged on Geneid. Condition
    and control differ in carbon source and in strain as well as in study, so the contrast is
    confounded; this is stated in the output.

Writes results/remaining_patterns/{per_gene.tsv, per_unit.tsv, qc.tsv, SUMMARY.md} and the
per-contrast DESeq2 tables under results/remaining_patterns/de/.

Usage: remaining_patterns.py        (run from the repository root)
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CONTRASTS = Path("config/remaining_patterns_contrasts.tsv")
SAMPLES = Path("config/remaining_patterns_samples.tsv")
OUT = Path("results/remaining_patterns")
WORK = Path("data/checks/remaining_patterns")        # git-ignored scratch for merged tables
EXTRA_SHEETS = {"GSE149827": "results/GSE149827/samples.tsv"}   # studies used only as controls
BAD_RUN = "SRX2012748"
UNITS = {"K3": {"A": (2625, 2627, "+"), "B": (2610, 2624, "-")},
         "K2": {"A": (4071, 4073, "-"), "B": (4074, 4085, "+")}}
# João reports these genes by name; keep his column order
JOAO_GENES = {"tssM3": "PP_2627", "tssA3": "PP_2626", "vasI3": "PP_2625",
              "tssB3": "PP_2624", "hcp3": "PP_2615", "tke5": "PP_2612"}
PP_2628 = "PP_2628"


def fc_read(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fc = pd.read_csv(path, sep="\t", comment="#", low_memory=False).set_index("Geneid")
    cols = [c for c in fc.columns if c.endswith(".bam")]
    m = fc[cols].astype("int64")
    m.columns = [Path(c).name.removesuffix(".bam") for c in cols]
    return fc.drop(columns=cols), m


def study_call(st: str) -> str | None:
    f = Path("results") / st / "strandedness_call.txt"
    return f.read_text().strip() if f.exists() else None


def counts_path(st: str, s: str) -> Path:
    return Path("results") / st / f"counts/fc_s{s}.txt"


def merged_counts(studies: dict, label: str) -> Path:
    """Merge several studies' featureCounts tables on Geneid into one file deseq2.py can read.
    studies: {study: -s setting}. Annotation columns come from the first study."""
    WORK.mkdir(parents=True, exist_ok=True)
    dest = WORK / f"fc_{label}.txt"
    if dest.exists():
        return dest
    annot, frames = None, []
    for st, s in studies.items():
        a, m = fc_read(counts_path(st, s))
        if annot is None:
            annot = a
        else:
            if not annot.index.equals(a.index):
                raise SystemExit(f"{label}: gene order differs between studies")
        frames.append(m.rename(columns=lambda c: f"{c}.bam"))
    out = annot.join(pd.concat(frames, axis=1))
    out.index.name = "Geneid"
    with open(dest, "w") as fh:
        fh.write(f"# merged for {label}: " + ", ".join(f"{k} -s {v}" for k, v in studies.items()) + "\n")
        out.to_csv(fh, sep="\t")
    return dest


def run_deseq(counts: Path, sheet: Path, label: str, ref: str, alt: str) -> pd.DataFrame:
    dest = OUT / "de" / f"de_{label}.tsv"
    if not dest.exists():
        (OUT / "de").mkdir(parents=True, exist_ok=True)
        with open(OUT / "de" / f"de_{label}.log", "w") as log:
            subprocess.run([sys.executable, "pipeline/deseq2.py", "--counts", str(counts),
                            "--samples", str(sheet), "--label", label, "--out", str(OUT / "de"),
                            "--ref", ref, "--alt", alt], check=True, stdout=log,
                           stderr=subprocess.STDOUT)
    return pd.read_csv(dest, sep="\t", index_col=0, low_memory=False)


def locus_map(annot: pd.DataFrame) -> dict:
    old = annot["old_locus_tag"].astype(str).str.split(",")
    out = {}
    for lt, tags in old.items():
        for t in tags:
            out.setdefault(t.strip(), lt)
    return out


def unit_tags(lo: int, hi: int) -> list[str]:
    return [f"PP_{n:04d}" for n in range(lo, hi + 1)]


def qc_row(st: str, sample: str) -> dict:
    """Alignment rate and read count from the committed QC files."""
    r = {"study": st, "sample": sample}
    bl = Path("results") / st / f"qc/{sample}.bowtie2.log"
    if bl.exists():
        txt = bl.read_text()
        m = re.search(r"([\d.]+)% overall alignment rate", txt)
        r["aligned_%"] = float(m.group(1)) if m else np.nan
    js = sorted((Path("results") / st / "qc").glob(f"{sample}.fastp.json")) or \
        sorted((Path("results") / st / "qc").glob(f"{sample}.*.fastp.json"))
    if js:
        tot = sum(json.loads(f.read_text())["summary"]["after_filtering"]["total_reads"] for f in js)
        r["reads_after_fastp"] = tot
    fs = Path("results") / st / f"qc/{sample}.flagstat.txt"
    if fs.exists():
        m = re.search(r"^(\d+) \+ \d+ paired in sequencing", fs.read_text(), re.M)
        r["layout"] = "PAIRED" if (m and int(m.group(1)) > 0) else "SINGLE"
    return r


def main() -> None:
    con = pd.read_csv(CONTRASTS, sep="\t")
    sam = pd.read_csv(SAMPLES, sep="\t", dtype=str).set_index("sample")
    for st, sheet in EXTRA_SHEETS.items():
        if Path(sheet).exists():
            extra = pd.read_csv(sheet, sep="\t", dtype=str).set_index("sample")
            extra["study"] = st
            sam = pd.concat([sam, extra[["study", "group"]]])
    OUT.mkdir(parents=True, exist_ok=True)
    gene_rows, unit_rows, notes, qc_rows = [], [], [], []

    done_qc = set()
    for st in dict.fromkeys(sam["study"]):
        for s in sam.index[sam["study"] == st]:
            if (st, s) not in done_qc and (Path("results") / st / f"qc/{s}.bowtie2.log").exists():
                qc_rows.append(qc_row(st, s))
                done_qc.add((st, s))

    for _, x in con.iterrows():
        pid, st = x["pair_id"], x["study"]
        cond_ids = [s.strip() for s in x["cond_srx"].split(",")]
        ctrl_ids = [s.strip() for s in x["ctrl_srx"].split(",")]
        missing = [s for s in cond_ids + ctrl_ids if s not in sam.index]
        if missing:
            notes.append(f"{pid}: samples not in the sheets: {missing}; skipped.")
            continue
        ctrl_st = sam.loc[ctrl_ids[0], "study"]
        cross = ctrl_st != st
        if study_call(st) is None or (cross and study_call(ctrl_st) is None):
            notes.append(f"{pid}: {st}" + (f" or {ctrl_st}" if cross else "") +
                         " not counted yet; skipped.")
            continue
        alt = sam.loc[cond_ids[0], "group"]
        ref = sam.loc[ctrl_ids[0], "group"]
        call = study_call(st)
        ctrl_call = study_call(ctrl_st)
        stranded = call in ("1", "2") and ctrl_call in ("1", "2")

        variants = [("", cond_ids, ctrl_ids)]
        if BAD_RUN in ctrl_ids:
            variants.append(("_noBad", cond_ids, [s for s in ctrl_ids if s != BAD_RUN]))

        for suffix, cids, rids in variants:
            sheet = OUT / "contrasts" / f"{pid}{suffix}.tsv"
            sheet.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame({"sample": rids + cids,
                          "group": [ref] * len(rids) + [alt] * len(cids)}
                         ).to_csv(sheet, sep="\t", index=False)

            settings = [("s0", {st: "0", ctrl_st: "0"})]
            if stranded:
                settings.append(("sense", {st: call, ctrl_st: ctrl_call}))
                anti = {st: ("2" if call == "1" else "1"),
                        ctrl_st: ("2" if ctrl_call == "1" else "1")}
                settings.append(("antisense", anti))

            de, annot = {}, None
            for name, per_study in settings:
                if cross:
                    cpath = merged_counts({st: per_study[st], ctrl_st: per_study[ctrl_st]},
                                          f"{pid}{suffix}_{name}")
                else:
                    cpath = counts_path(st, per_study[st])
                de[name] = run_deseq(cpath, sheet, f"{pid}{suffix}_{name}", ref, alt)
                if annot is None:
                    annot, _ = fc_read(cpath)
            lmap = locus_map(annot)
            raw = {n: [c for c in d.columns if c.startswith("raw_")] for n, d in de.items()}

            def val(name, tag, field):
                lt = lmap.get(tag)
                if lt is None or name not in de or lt not in de[name].index:
                    return np.nan
                return de[name].loc[lt, field]

            def reads(name, tag):
                lt = lmap.get(tag)
                if lt is None or name not in de or lt not in de[name].index:
                    return np.nan
                return float(de[name].loc[lt, raw[name]].sum())

            # ---- per gene: the six genes João names, plus PP_2628
            for gname, tag in list(JOAO_GENES.items()) + [("PP_2628", PP_2628)]:
                jo = x.get(f"joao_{gname}", np.nan)
                se, an = reads("sense", tag), reads("antisense", tag)
                gene_rows.append({
                    "pair_id": pid, "variant": suffix.lstrip("_") or "all", "study": st,
                    "contrast": x["contrast"], "pattern": x["pattern"], "gene": gname,
                    "old_locus_tag": tag, "joao_log2fc": jo,
                    "log2fc_s0": val("s0", tag, "log2FoldChange"),
                    "padj_s0": val("s0", tag, "padj"),
                    "log2fc_sense": val("sense", tag, "log2FoldChange"),
                    "padj_sense": val("sense", tag, "padj"),
                    "sense_reads": se, "antisense_reads": an,
                    "antisense_%": round(100 * an / (se + an), 1) if se + an else np.nan,
                })

            # ---- per unit: median log2FC over the unit's genes
            for cl, units in UNITS.items():
                for u, (lo, hi, strand) in units.items():
                    tags = unit_tags(lo, hi)
                    row = {"pair_id": pid, "variant": suffix.lstrip("_") or "all", "study": st,
                           "contrast": x["contrast"], "pattern": x["pattern"], "cluster": cl,
                           "unit": u, "strand": strand, "n_genes": len(tags)}
                    jo_key = f"joao_unit{u}_median"
                    row["joao_median_log2fc"] = x.get(jo_key, np.nan) if cl == "K3" else np.nan
                    for name in ("s0", "sense"):
                        vals = [val(name, t, "log2FoldChange") for t in tags]
                        vals = [v for v in vals if pd.notna(v)]
                        row[f"median_log2fc_{name}"] = float(np.median(vals)) if vals else np.nan
                        row[f"n_tested_{name}"] = len(vals)
                    se = sum(v for v in (reads("sense", t) for t in tags) if pd.notna(v))
                    an = sum(v for v in (reads("antisense", t) for t in tags) if pd.notna(v))
                    row["sense_reads"], row["antisense_reads"] = se, an
                    row["antisense_%"] = round(100 * an / (se + an), 1) if se + an else np.nan
                    unit_rows.append(row)

        if cross:
            notes.append(f"{pid}: cross-study contrast — condition from {st}, control from "
                         f"{ctrl_st}. They differ in carbon source and strain as well as in "
                         f"study, so the comparison is confounded.")
        if not stranded:
            notes.append(f"{pid}: {st} is unstranded (-s {call}); sense and antisense cannot be "
                         f"separated, so this pattern can be neither confirmed nor refuted here.")

    pg = pd.DataFrame(gene_rows)
    pu = pd.DataFrame(unit_rows)
    qc = pd.DataFrame(qc_rows)
    pg.to_csv(OUT / "per_gene.tsv", sep="\t", index=False, float_format="%.4g")
    pu.to_csv(OUT / "per_unit.tsv", sep="\t", index=False, float_format="%.4g")
    qc.to_csv(OUT / "qc.tsv", sep="\t", index=False, float_format="%.4g")

    # ---------------- SUMMARY.md ----------------
    strand = []
    for st in dict.fromkeys(sam["study"]):
        c = study_call(st)
        f = Path("results") / st / "strandedness.tsv"
        if c is None and not f.exists():
            continue
        row = {"study": st, "call": f"-s {c}" if c else "no consistent call"}
        if f.exists():
            t = pd.read_csv(f, sep="\t", index_col=0)
            row["samples"] = len(t)
            row["frac_s2 range"] = f"{t['frac_s2'].min():.3f}-{t['frac_s2'].max():.3f}"
            if "excluded" in t.columns and t["excluded"].any():
                row["excluded"] = ", ".join(t.index[t["excluded"]])
        q = qc[qc["study"] == st] if len(qc) else pd.DataFrame()
        if len(q) and "aligned_%" in q:
            row["aligned_%"] = f"{q['aligned_%'].min():.2f}-{q['aligned_%'].max():.2f}"
        strand.append(row)
    sd = pd.DataFrame(strand)

    gshow = pg[pg["variant"] == "all"].copy()
    ushow = pu[(pu["cluster"] == "K3") & (pu["variant"] == "all")].copy()
    bad = pg[pg["variant"] == "noBad"]

    def fmt(df, cols):
        d = df[cols].copy()
        for c in d.columns:
            if d[c].dtype.kind == "f":
                d[c] = d[c].round(2)
        return d.to_markdown(index=False)

    md = ["# T9: the other two K3 patterns under strand-aware counting", "",
          "Do the 'both units up' and 'unit B only' patterns of João's package survive when the "
          "strand is respected? The third pattern, 'tssM3 only', did not (T2, T3): it was "
          "antisense read-through from PP_2628. Script: `pipeline/remaining_patterns.py`; "
          "contrasts and João's values: `config/remaining_patterns_contrasts.tsv`.", "",
          "log2FC here is DESeq2 (PyDESeq2 0.5.2, design ~group, no shrinkage) on our own counts. "
          "João's is log2((mean TPM + 1) ratio) minus the genome-median shift, which compresses "
          "fold changes at low expression, so compare direction and rough size, not exact values.",
          "", "## Strandedness and QC", "", sd.to_markdown(index=False), "",
          "## Per gene, at -s 0 and at the called strandedness", "",
          "`antisense_%` is the share of that gene's reads on the opposite strand. A pattern that "
          "is real sense transcription keeps its log2FC when only sense reads are counted and has "
          "a low antisense share; one that was antisense collapses.", "",
          fmt(gshow, ["pair_id", "pattern", "gene", "joao_log2fc", "log2fc_s0", "padj_s0",
                      "log2fc_sense", "padj_sense", "antisense_%"]), "",
          "## Per K3 unit (median log2FC over the unit's genes)", "",
          fmt(ushow, ["pair_id", "study", "pattern", "unit", "joao_median_log2fc",
                      "median_log2fc_s0", "median_log2fc_sense", "n_tested_sense",
                      "antisense_%"]), ""]
    if len(bad):
        md += ["## GSE85475 with and without the bad control SRX2012748", "",
               "Our alignment rate for SRX2012748 is in the QC table above; it is also the one "
               "sample of the nine with no strand preference, so it was left out of the "
               "strandedness consensus (`STRAND_EXCLUDE`). Each GSE85475 contrast is run both "
               "ways; 'noBad' is 3 v 2, as João had it.", "",
               fmt(pu[(pu["cluster"] == "K3") & (pu["study"] == "GSE85475")],
                   ["pair_id", "variant", "unit", "median_log2fc_s0", "median_log2fc_sense"]), ""]
    if notes:
        md += ["## Notes", ""] + [f"- {n}" for n in dict.fromkeys(notes)] + [""]
    md += ["Tables: `per_gene.tsv`, `per_unit.tsv`, `qc.tsv`; DESeq2 per contrast: `de/`. "
           "Unit ratio: `results/unit_ratio/`. Read-through and the T7 signals: "
           "`results/<study>/checks/` and `results/t7_signals/`. Interpretation: `NOTES.md`.", ""]
    (OUT / "SUMMARY.md").write_text("\n".join(md))
    print(f"[T9] {len(pg)} gene rows, {len(pu)} unit rows, {len(qc)} QC rows -> {OUT}/SUMMARY.md")
    for n in dict.fromkeys(notes):
        print("  note:", n)


if __name__ == "__main__":
    main()

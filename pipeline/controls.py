#!/usr/bin/env python3
"""T10 — matched controls for the two "both units up" supports of T9.

T9 left that pattern resting on two contrasts that cannot carry it:

  ALE1   a galactose-evolved isolate against a WT control from a *different study*.
         PRJNA655507 contains no wild type at all, so the cross-study control cannot be
         replaced; what it does contain is sister lineages in the same batch.
  HNS1   KT2440(pCAR1) dturA against KT2440 *without the plasmid*, i.e. two variables at once,
         in a library that turned out to be unstranded.

This script runs the seven matched contrasts of `config/controls_contrasts.tsv` with the same
DESeq2 settings as T1/T2/T9, and reports K3 and K2 per gene and per unit. Groups are taken from
`config/controls_samples.tsv`; a contrast may pool several groups on either side (written
`a,b` in the config and relabelled `a+b` in the DESeq2 sample sheet).

Writes results/controls/{per_gene.tsv, per_unit.tsv, qc.tsv, SUMMARY.md} and de/.
Run from the repository root:  /opt/t6ss-venv/bin/python pipeline/controls.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from remaining_patterns import (ALL_FEATURES, JOAO_GENES, PP_2628, UNITS, counts_path,  # noqa: E402
                                fc_read, locus_map, qc_row, run_deseq, study_call,
                                unit_tags, verdict)

CONTRASTS = Path("config/controls_contrasts.tsv")
SAMPLES = Path("config/controls_samples.tsv")
OUT = Path("results/controls")


def groups_of(spec: str) -> list[str]:
    return [g.strip() for g in str(spec).split(",") if g.strip()]


def main() -> None:
    con = pd.read_csv(CONTRASTS, sep="\t")
    sam = pd.read_csv(SAMPLES, sep="\t", dtype=str).set_index("sample")
    OUT.mkdir(parents=True, exist_ok=True)
    gene_rows, unit_rows, qc_rows, notes = [], [], [], []

    for st in dict.fromkeys(sam["study"]):
        for s in sam.index[sam["study"] == st]:
            if (Path("results") / st / f"qc/{s}.bowtie2.log").exists():
                qc_rows.append(qc_row(st, s))

    for _, x in con.iterrows():
        pid, st = x["pair_id"], x["study"]
        call = study_call(st)
        if call is None:
            notes.append(f"{pid}: {st} not counted yet; skipped.")
            continue
        stranded = call in ("1", "2")
        in_study = sam[sam["study"] == st]
        cond = [s for g in groups_of(x["cond_group"]) for s in in_study.index[in_study["group"] == g]]
        ctrl = [s for g in groups_of(x["ctrl_group"]) for s in in_study.index[in_study["group"] == g]]
        if not cond or not ctrl:
            notes.append(f"{pid}: no samples for one of its groups; skipped.")
            continue
        have = set(fc_read(counts_path(st, "0"))[1].columns)
        missing = [s for s in cond + ctrl if s not in have]
        if missing:
            notes.append(f"{pid}: not counted yet ({', '.join(missing)}); skipped.")
            continue
        alt = "+".join(groups_of(x["cond_group"]))
        ref = "+".join(groups_of(x["ctrl_group"]))
        sheet = OUT / "contrasts" / f"{pid}.tsv"
        sheet.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"sample": ctrl + cond,
                      "group": [ref] * len(ctrl) + [alt] * len(cond)}
                     ).to_csv(sheet, sep="\t", index=False)

        settings = [("s0", "0", False)]
        if stranded:
            settings.append(("sense", call, False))
            settings.append(("antisense", "2" if call == "1" else "1", False))
            if counts_path(st, call, True).exists():
                settings.append(("senseQ10", call, True))

        de, annot = {}, None
        for name, s_set, q10 in settings:
            cpath = counts_path(st, s_set, q10)
            de[name] = run_deseq(cpath, sheet, f"{pid}_{name}", ref, alt, out=OUT)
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

        base = {"pair_id": pid, "study": st, "contrast": x["contrast"],
                "question": x["question"], "n_cond": len(cond), "n_ctrl": len(ctrl)}
        for gname, tag, gset in ALL_FEATURES:
            se, an = reads("sense", tag), reads("antisense", tag)
            gene_rows.append({**base, "gene": gname, "old_locus_tag": tag, "set": gset,
                              "log2fc_s0": val("s0", tag, "log2FoldChange"),
                              "padj_s0": val("s0", tag, "padj"),
                              "log2fc_sense": val("sense", tag, "log2FoldChange"),
                              "padj_sense": val("sense", tag, "padj"),
                              "sense_reads": se, "antisense_reads": an,
                              "antisense_%": round(100 * an / (se + an), 1) if se + an else np.nan,
                              "sense_reads_q10": reads("senseQ10", tag),
                              "log2fc_sense_q10": val("senseQ10", tag, "log2FoldChange"),
                              "padj_sense_q10": val("senseQ10", tag, "padj")})

        for cl, units in UNITS.items():
            for u, (lo, hi, strand) in units.items():
                tags = unit_tags(lo, hi)
                row = {**base, "cluster": cl, "unit": u, "strand": strand, "n_genes": len(tags)}
                for name in ("s0", "sense"):
                    vals = [v for v in (val(name, t, "log2FoldChange") for t in tags) if pd.notna(v)]
                    row[f"median_log2fc_{name}"] = float(np.median(vals)) if vals else np.nan
                    row[f"n_tested_{name}"] = len(vals)
                for name in ("s0", "sense"):
                    up = dn = 0
                    for t in tags:
                        lfc, pa = val(name, t, "log2FoldChange"), val(name, t, "padj")
                        if pd.notna(lfc) and pd.notna(pa) and pa < 0.05:
                            up += lfc > 0
                            dn += lfc < 0
                    row[f"n_up_{name}"], row[f"n_down_{name}"] = up, dn
                se = sum(v for v in (reads("sense", t) for t in tags) if pd.notna(v))
                an = sum(v for v in (reads("antisense", t) for t in tags) if pd.notna(v))
                row["sense_reads"], row["antisense_reads"] = se, an
                row["antisense_%"] = round(100 * an / (se + an), 1) if se + an else np.nan
                unit_rows.append(row)

        if not stranded:
            notes.append(f"{pid}: {st} is unstranded (-s {call}); the -s 0 column is all reads on "
                         f"both strands. See the coverage-shape test in `shape.md`.")

    pg, pu, qc = pd.DataFrame(gene_rows), pd.DataFrame(unit_rows), pd.DataFrame(qc_rows)
    for df, name in ((pg, "per_gene"), (pu, "per_unit"), (qc, "qc")):
        df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.4g")

    # ---------------- SUMMARY.md ----------------
    def fmt(df, cols):
        d = df[[c for c in cols if c in df.columns]].copy()
        for c in d.columns:
            if d[c].dtype.kind == "f":
                d[c] = d[c].round(2)
        return d.to_markdown(index=False)

    strand = []
    for st in dict.fromkeys(sam["study"]):
        c = study_call(st)
        f = Path("results") / st / "strandedness.tsv"
        row = {"study": st, "call": f"-s {c}" if c else "no consistent call"}
        if f.exists():
            t = pd.read_csv(f, sep="\t", index_col=0)
            row["samples"] = len(t)
            row["frac_s2 range"] = f"{t['frac_s2'].min():.3f}-{t['frac_s2'].max():.3f}"
        q = qc[qc["study"] == st] if len(qc) else pd.DataFrame()
        if len(q) and "aligned_%" in q:
            row["aligned_%"] = f"{q['aligned_%'].min():.2f}-{q['aligned_%'].max():.2f}"
        strand.append(row)

    md = ["# T10: matched controls for the two 'both units up' supports", "",
          "T9 left that pattern resting on ALE1 (cross-study) and HNS1 (unstranded). Both of "
          "João's contrasts are also mis-designed in a way the same BioProjects can fix. "
          "Script: `pipeline/controls.py`; samples and contrasts: "
          "`config/controls_samples.tsv`, `config/controls_contrasts.tsv`. DESeq2 settings as in "
          "T1/T2/T9 (PyDESeq2 0.5.2, design ~group, no shrinkage).", "",
          "## Contrasts", "",
          fmt(con, ["pair_id", "study", "contrast", "question"]), "",
          "## Strandedness and QC, with the new samples included", "",
          pd.DataFrame(strand).to_markdown(index=False), ""]

    vrows = []
    for _, x in con.iterrows():
        sub = pu[(pu["pair_id"] == x["pair_id"]) & (pu["cluster"] == "K3")]
        if not len(sub):
            continue
        a = sub[sub["unit"] == "A"].iloc[0]
        b = sub[sub["unit"] == "B"].iloc[0]
        col = "sense" if a["n_tested_sense"] else "s0"
        # plain dicts: renaming the Series labels would collide with the columns that are
        # already called n_up_sense / n_tested_sense and make the lookup ambiguous.
        aa = {"n_up_sense": int(a[f"n_up_{col}"]), "n_tested_sense": int(a[f"n_tested_{col}"])}
        bb = {"n_up_sense": int(b[f"n_up_{col}"]), "n_tested_sense": int(b[f"n_tested_{col}"])}
        vrows.append({"pair_id": x["pair_id"], "contrast": x["contrast"],
                      "reads": "sense" if col == "sense" else "all (unstranded)",
                      "unitA_up/tested": f"{aa['n_up_sense']}/{aa['n_tested_sense']}",
                      "unitB_up/tested": f"{bb['n_up_sense']}/{bb['n_tested_sense']}",
                      "K3 verdict": verdict(aa, bb).replace(" in sense", "")})
    if vrows:
        md += ["## Verdict per contrast (K3)", "",
               "A unit counts as 'up' when more than half of the genes DESeq2 could test are "
               "significantly up (padj < 0.05). For the unstranded study the counts are over all "
               "reads, so 'up' there does not distinguish sense from antisense.", "",
               pd.DataFrame(vrows).to_markdown(index=False), ""]

    joao = set(JOAO_GENES) | {"PP_2628"}
    md += ["## K3 per gene — the six genes João names, plus PP_2628", "",
           fmt(pg[pg["gene"].isin(joao)],
               ["pair_id", "gene", "log2fc_s0", "padj_s0", "log2fc_sense", "padj_sense",
                "sense_reads", "antisense_%"]), "",
           "## Per unit", "",
           fmt(pu, ["pair_id", "cluster", "unit", "median_log2fc_s0", "n_up_s0",
                    "median_log2fc_sense", "n_tested_sense", "n_up_sense", "antisense_%"]), ""]
    if notes:
        md += ["## Notes", ""] + [f"- {n}" for n in dict.fromkeys(notes)] + [""]
    md += ["Tables: `per_gene.tsv` (all 18 K3 genes, all 15 K2 genes, PP_2628), `per_unit.tsv`, "
           "`qc.tsv`; DESeq2 per contrast: `de/`. Interpretation: `NOTES.md`.", ""]
    (OUT / "SUMMARY.md").write_text("\n".join(md))
    print(f"[T10] {len(pg)} gene rows, {len(pu)} unit rows, {len(qc)} QC rows -> {OUT}/SUMMARY.md")
    for n in dict.fromkeys(notes):
        print("  note:", n)


if __name__ == "__main__":
    main()

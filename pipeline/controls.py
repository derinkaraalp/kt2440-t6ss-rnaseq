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

FLANK = 25            # genes each side of a cluster, for the neighbourhood control
# K1 is the functional system and is not part of the K2/K3 question, but leaving it out of the
# tables invites the obvious objection: if all three T6SS clusters move together, "an activation
# at the K3 gap" is the wrong description. UNITS (from remaining_patterns) holds K2 and K3 only.
K1_UNITS = {"K1": {"all": (3088, 3110, "both")}}
ALL_UNITS = {**UNITS, **K1_UNITS}
BIOTYPES = ("rRNA", "tRNA", "protein_coding")
# a two-factor design is only possible where the sample sheet's groups are a crossed design;
# HNS_protein's four groups are turA deletion x pCAR1 carriage
FACTORIAL = {"HNS_protein": {
    "design": "~turA + plasmid",
    "levels": {"WT_noplasmid": {"turA": "wt", "plasmid": "none"},
               "WT_pCAR1": {"turA": "wt", "plasmid": "pCAR1"},
               "turA_noplasmid": {"turA": "del", "plasmid": "none"},
               "turA_pCAR1": {"turA": "del", "plasmid": "pCAR1"}},
    "tests": [("plasmid_main", "plasmid:pCAR1:none"), ("turA_main", "turA:del:wt")],
    # ~turA + plasmid + turA:plasmid is the saturated 4-group model and leaves 4 residual
    # degrees of freedom, the same as the four-group design - so the interaction IS estimable
    # baselines are forced so the coefficient is exactly (H1 - H2): the turA effect with the
    # plasmid minus the turA effect without it. Left to row order the sign would flip.
    "interaction": {"label": "turA_x_plasmid", "design": "~turA + plasmid + turA:plasmid",
                    "coef": ":", "baseline": ["turA:wt", "plasmid:none"],
                    "means": "(turA effect with pCAR1) - (turA effect without), i.e. H1 - H2"},
    "genotype": {"turA (PP_1366, mvaT)": "PP_1366"}}}

CONTRASTS = Path("config/controls_contrasts.tsv")
SAMPLES = Path("config/controls_samples.tsv")
OUT = Path("results/controls")


def groups_of(spec: str) -> list[str]:
    return [g.strip() for g in str(spec).split(",") if g.strip()]


def genome_context(de: pd.DataFrame) -> dict:
    """How big is the whole-transcriptome move this contrast sits in?

    T9 learned the hard way that a unit-level "up" means little when half the genome is moving;
    these columns put every verdict next to that number."""
    lf = de["log2FoldChange"].dropna()
    pa = de["padj"].dropna()
    return {"genes_tested": len(lf),
            "padj<0.05_%": round(100 * (pa < 0.05).mean(), 1) if len(pa) else np.nan,
            "|log2FC|>1_%": round(100 * (lf.abs() > 1).mean(), 1) if len(lf) else np.nan,
            "genome_median_log2FC": round(float(lf.median()), 3) if len(lf) else np.nan}


def neighbourhood(de: pd.DataFrame, annot: pd.DataFrame, tags: list[str]) -> dict:
    """Is the cluster a local maximum, or is its whole neighbourhood moving with it?

    Genes are put in chromosome order. The cluster's median log2FC is compared with the median of
    the FLANK genes on each side, and the excess is ranked against the same statistic computed
    for every contiguous block of the same size in the genome - so "up" is read against what an
    arbitrary stretch of chromosome does in this contrast."""
    old = annot["old_locus_tag"].astype(str)
    order = annot.assign(_s=pd.to_numeric(annot["Start"].astype(str).str.split(";").str[0],
                                          errors="coerce")).sort_values("_s").index
    lf = de["log2FoldChange"].reindex(order)
    pos = {lt: i for i, lt in enumerate(order)}
    idx = sorted(pos[lt] for lt in old[old.isin(tags)].index if lt in pos)
    if len(idx) < 3:
        return {}
    n = len(idx)
    a0, b0 = idx[0], idx[-1]
    clus = float(lf.iloc[idx].median())
    flank = pd.concat([lf.iloc[max(0, a0 - FLANK):a0], lf.iloc[b0 + 1:b0 + 1 + FLANK]])
    fl = float(flank.median())
    v = lf.to_numpy(dtype=float)
    blocks = []
    for i in range(0, len(v) - n + 1):
        w = v[i:i + n]
        if np.isnan(w).all():
            continue
        f = np.concatenate([v[max(0, i - FLANK):i], v[i + n:i + n + FLANK]])
        if np.isnan(f).all():
            continue
        blocks.append(np.nanmedian(w) - np.nanmedian(f))
    blocks = np.array(blocks)
    return {"cluster_median_log2FC": round(clus, 3),
            "flank_median_log2FC": round(fl, 3),
            "excess_over_flank": round(clus - fl, 3),
            "excess_percentile": round(100 * float((blocks < clus - fl).mean()), 1),
            "n_blocks": len(blocks)}


def library_composition(st: str) -> pd.DataFrame:
    """Per sample: where the assigned reads went. Depletion efficiency varying between arms moves
    every log2FC a little, and it is not visible in an alignment rate."""
    f = Path("results") / st / "counts/fc_s0.txt"
    if not f.exists():
        return pd.DataFrame()
    annot, m = fc_read(f)
    bio = annot["gene_biotype"].astype(str) if "gene_biotype" in annot else pd.Series(dtype=str)
    tot = m.sum(axis=0)
    rows = []
    for s in m.columns:
        r = {"study": st, "sample": s, "assigned": int(tot[s])}
        for b in BIOTYPES:
            r[f"{b}_%"] = round(100 * float(m.loc[bio == b, s].sum()) / tot[s], 2) if tot[s] else np.nan
        r["top10_genes_%"] = round(100 * float(m[s].nlargest(10).sum()) / tot[s], 2) if tot[s] else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    con = pd.read_csv(CONTRASTS, sep="\t")
    sam = pd.read_csv(SAMPLES, sep="\t", dtype=str).set_index("sample")
    OUT.mkdir(parents=True, exist_ok=True)
    gene_rows, unit_rows, qc_rows, ctx_rows, notes = [], [], [], [], []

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
        # CLAUDE.md asks for a MAPQ >= 10 count next to the all-reads count for hcp2/hcp3,
        # whatever the library is; count.sh writes fc_s<call>_Q10 for the called strandedness,
        # which is fc_s0_Q10 in an unstranded study
        if counts_path(st, call, True).exists():
            settings.append(("senseQ10" if stranded else "allQ10", call, True))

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
                              "padj_sense_q10": val("senseQ10", tag, "padj"),
                              "reads_q10": reads("allQ10", tag),
                              "log2fc_q10": val("allQ10", tag, "log2FoldChange"),
                              "padj_q10": val("allQ10", tag, "padj")})

        for cl, units in ALL_UNITS.items():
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

        # the context columns must come from the same reads as the verdict they qualify: for a
        # stranded study that is the sense table, not -s 0 (an earlier version used -s 0 for
        # every study, which quoted unstranded percentiles beside sense unit medians)
        ctx_from = "sense" if "sense" in de else "s0"
        ctx = {**base, "context_from": ctx_from, **genome_context(de[ctx_from])}
        for cl, units in ALL_UNITS.items():
            tags = [t for u in units.values() for t in unit_tags(u[0], u[1])]
            nb = neighbourhood(de[ctx_from], annot, tags)
            for k, v in nb.items():
                ctx[f"{cl}_{k}"] = v
            if ctx_from != "s0":                      # keep the -s 0 view for the record
                for k, v in neighbourhood(de["s0"], annot, tags).items():
                    if k.endswith(("excess_over_flank", "excess_percentile")):
                        ctx[f"{cl}_{k}_s0"] = v
        ctx_rows.append(ctx)

        if not stranded:
            notes.append(f"{pid}: {st} is unstranded (-s {call}); the -s 0 column is all reads on "
                         f"both strands. See the coverage-shape test in `shape/SHAPE.md` and the "
                         f"level bound in `ceiling/CEILING.md`.")

    pg, pu, qc = pd.DataFrame(gene_rows), pd.DataFrame(unit_rows), pd.DataFrame(qc_rows)
    comp = pd.concat([library_composition(st) for st in dict.fromkeys(sam["study"])],
                     ignore_index=True) if len(sam) else pd.DataFrame()
    if len(qc) and len(comp):
        qc = qc.merge(comp, on=["study", "sample"], how="left")
    ctx = pd.DataFrame(ctx_rows)
    for df, name in ((pg, "per_gene"), (pu, "per_unit"), (qc, "qc"), (ctx, "context")):
        df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.4g")

    # ---------------- the crossed design, fitted as one model ----------------
    # Each pairwise contrast uses 4 of the 8 samples and leaves 2 residual degrees of freedom.
    # Fitting all 8 at once with ~turA + plasmid gives each main effect 5, and separates the two
    # variables instead of telescoping them: H4 is the arithmetic sum of H1 and H3, so it is not
    # a third piece of evidence.
    fac_rows, geno_rows = [], []
    for st, spec in FACTORIAL.items():
        in_study = sam[sam["study"] == st]
        call = study_call(st)
        if call is None or not len(in_study):
            continue
        cpath = counts_path(st, "0")
        have = set(fc_read(cpath)[1].columns)
        ids = [i for i in in_study.index if i in have
               and in_study.loc[i, "group"] in spec["levels"]]
        if len(ids) < len(spec["levels"]) + 1:
            notes.append(f"{st}: not enough samples for the crossed design; skipped.")
            continue
        sheet = OUT / "contrasts" / f"{st}_factorial.tsv"
        sheet.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([{"sample": i, "group": in_study.loc[i, "group"],
                       **spec["levels"][in_study.loc[i, "group"]]} for i in ids]
                     ).to_csv(sheet, sep="\t", index=False)
        annot_f, _ = fc_read(cpath)
        lmap_f = locus_map(annot_f)
        def summarise(d, label, design):
            """One row per cluster-unit for a fitted effect."""
            out = []
            for cl, units in ALL_UNITS.items():
                for u, (lo, hi, _) in units.items():
                    tags = unit_tags(lo, hi)
                    lf, up, sig = [], 0, 0
                    for t in tags:
                        lt = lmap_f.get(t)
                        if lt is None or lt not in d.index:
                            continue
                        v, pa = d.loc[lt, "log2FoldChange"], d.loc[lt, "padj"]
                        if pd.notna(v):
                            lf.append(float(v))
                        sig += bool(pd.notna(pa) and pa < 0.05)
                        up += bool(pd.notna(v) and pd.notna(pa) and pa < 0.05 and v > 0)
                    gm = d["log2FoldChange"].dropna()
                    med = float(np.median(lf)) if lf else np.nan
                    out.append({
                        "study": st, "effect": label, "design": design,
                        "cluster": cl, "unit": u, "n_tested": len(lf),
                        "median_log2fc": round(med, 3) if lf else np.nan,
                        "n_up": up, "n_padj<0.05": sig,
                        "genome_percentile": round(100 * float((gm < med).mean()), 1)
                        if lf and len(gm) else np.nan})
            return out

        for label, contrast in spec["tests"]:
            factor, alt_l, ref_l = contrast.split(":")
            d = run_deseq(cpath, sheet, f"{st}_{label}", ref_l, alt_l, out=OUT,
                          design=spec["design"], contrast=contrast)
            fac_rows += summarise(d, label, spec["design"])
        # the interaction: does the turA effect depend on the plasmid? NOTES once said this was
        # not resolvable at n = 2, which is wrong - the saturated model has the same residual
        # degrees of freedom as the four-group design. Fitted, it is a trend, not a result.
        inter = spec.get("interaction")
        if inter:
            d = run_deseq(cpath, sheet, f"{st}_{inter['label']}", "", "", out=OUT,
                          design=inter["design"], coef=inter["coef"],
                          baseline=inter.get("baseline"))
            fac_rows += summarise(d, inter["label"], inter["design"])
        for name, tag in spec.get("genotype", {}).items():
            lt = lmap_f.get(tag)
            if lt is None:
                continue
            _, m = fc_read(cpath)
            cpm = m.loc[lt] / m.sum(axis=0) * 1e6
            for i in ids:
                geno_rows.append({"study": st, "sample": i, "group": in_study.loc[i, "group"],
                                  "feature": f"{name} [{tag}]", "CPM": round(float(cpm[i]), 2)})
    fac = pd.DataFrame(fac_rows)
    geno = pd.DataFrame(geno_rows)
    for df, name in ((fac, "factorial"), (geno, "genotype")):
        if len(df):
            df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False)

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
          "## Strandedness and QC, over every sample now counted", "",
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
        k2 = pu[(pu["pair_id"] == x["pair_id"]) & (pu["cluster"] == "K2")]
        k2a = k2[k2["unit"] == "A"].iloc[0] if len(k2[k2["unit"] == "A"]) else None
        k2b = k2[k2["unit"] == "B"].iloc[0] if len(k2[k2["unit"] == "B"]) else None
        k1 = pu[(pu["pair_id"] == x["pair_id"]) & (pu["cluster"] == "K1")]
        cx = ctx[ctx["pair_id"] == x["pair_id"]]
        vrows.append({"pair_id": x["pair_id"], "contrast": x["contrast"],
                      "reads": "sense" if col == "sense" else "all (unstranded)",
                      "unitA_up/tested": f"{aa['n_up_sense']}/{aa['n_tested_sense']}",
                      "unitB_up/tested": f"{bb['n_up_sense']}/{bb['n_tested_sense']}",
                      "K3 verdict": verdict(aa, bb).replace(" in sense", ""),
                      "K2 A/B up": (f"{int(k2a[f'n_up_{col}'])}/{int(k2a[f'n_tested_{col}'])}, "
                                    f"{int(k2b[f'n_up_{col}'])}/{int(k2b[f'n_tested_{col}'])}")
                      if k2a is not None and k2b is not None else "",
                      "K1 up": (f"{int(k1.iloc[0][f'n_up_{col}'])}/"
                                f"{int(k1.iloc[0][f'n_tested_{col}'])}") if len(k1) else "",
                      "genome padj<0.05 %": float(cx["padj<0.05_%"].iloc[0]) if len(cx) else np.nan,
                      "K3 excess over flank": float(cx["K3_excess_over_flank"].iloc[0])
                      if len(cx) and "K3_excess_over_flank" in cx else np.nan,
                      "its percentile": float(cx["K3_excess_percentile"].iloc[0])
                      if len(cx) and "K3_excess_percentile" in cx else np.nan})
    if vrows:
        md += ["## Verdict per contrast (K3)", "",
               "A unit counts as 'up' when more than half of the genes DESeq2 could test are "
               "significantly up (padj < 0.05). For the unstranded study the counts are over all "
               "reads, so 'up' there does not distinguish sense from antisense.", "",
               "Read the verdict together with the last three columns. `genome padj<0.05 %` is "
               "how much of the transcriptome is moving in that contrast at all; where it is "
               "large, 'significantly up' is weak on its own. `K3 excess over flank` is the K3 "
               "median minus the median of the 25 genes on each side, and `its percentile` ranks "
               "that excess against the same statistic for every contiguous block of the same "
               "size in the genome - so a K3 rise that its whole neighbourhood shares does not "
               "pass for a K3 effect. For a stranded study these three columns are computed on "
               "the SENSE table, like the verdict they qualify; `context.tsv` keeps the -s 0 "
               "values in its `*_s0` columns. An earlier version used -s 0 for every study.", "",
               "`K1 up` is the functional cluster PP_3088-3110, which is not part of the K2/K3 "
               "question. It is in the table because if all three T6SS clusters move together, "
               "'something acting at the K2/K3 gaps' is the wrong description of the contrast.",
               "", pd.DataFrame(vrows).to_markdown(index=False), ""]

    if len(fac):
        inter_note = ""
        for st_, sp_ in FACTORIAL.items():
            if sp_.get("interaction") and (fac["effect"] == sp_["interaction"]["label"]).any():
                inter_note = (
                    f" The last block is the INTERACTION, `{sp_['interaction']['design']}`: that "
                    f"model is the saturated four-group model and leaves the same residual "
                    f"degrees of freedom, so the interaction is estimable after all. Its "
                    f"coefficient is {sp_['interaction']['means']}; the baselines are forced "
                    f"({', '.join(sp_['interaction']['baseline'])}) so the sign does not depend "
                    f"on the order of rows in the sample sheet. Read `n_padj<0.05` beside the "
                    f"median: an additive main effect averages over this term, so where the "
                    f"interaction is large the main effect is not the effect in either "
                    f"background.")
        md += ["## The crossed design, fitted as one model", "",
               "Each pairwise contrast above uses four of the eight samples and leaves two "
               "residual degrees of freedom; PyDESeq2 says so in its own log. H4 is also not an "
               "independent contrast: in a 2x2 that telescopes through WT_pCAR1, H4 = H1 + H3 by "
               "construction. Fitting all eight samples at once with the design below gives each "
               "main effect five residual degrees of freedom and separates the two variables. "
               "`genome_percentile` places the unit's median in that effect's own genome-wide "
               "distribution." + inter_note, "",
               fac.to_markdown(index=False), ""]
    if len(geno):
        g = geno.pivot_table(index=["study", "feature"], columns="group", values="CPM",
                             aggfunc=lambda v: ", ".join(f"{x:.1f}" for x in v))
        md += ["## Genotype check", "",
               "The deletion the study claims, read off the counts themselves (CPM per sample):",
               "", g.to_markdown(), ""]
    if len(ctx):
        md += ["## How big is the move each contrast sits in", "",
               fmt(ctx, ["pair_id", "contrast", "genes_tested", "padj<0.05_%", "|log2FC|>1_%",
                         "genome_median_log2FC", "K3_cluster_median_log2FC",
                         "K3_flank_median_log2FC", "K3_excess_over_flank",
                         "K3_excess_percentile", "K2_excess_over_flank",
                         "K2_excess_percentile"]), ""]

    joao = set(JOAO_GENES) | {"PP_2628"}
    md += ["## K3 per gene — the six genes João names, plus PP_2628", "",
           fmt(pg[pg["gene"].isin(joao)],
               ["pair_id", "gene", "log2fc_s0", "padj_s0", "log2fc_sense", "padj_sense",
                "sense_reads", "antisense_%"]), "",
           "## hcp2 and hcp3, all reads next to MAPQ >= 10", "",
           "The two are 99.4 % identical at protein level and 516 bp each, so reads multi-map "
           "between them (CLAUDE.md). The Q10 columns are the same contrast counted with "
           "`featureCounts -Q 10` at the study's called strandedness.", "",
           fmt(pg[pg["gene"].isin({"hcp2", "hcp3"})],
               ["pair_id", "gene", "log2fc_s0", "padj_s0", "log2fc_sense", "padj_sense",
                "log2fc_sense_q10", "padj_sense_q10", "log2fc_q10", "padj_q10",
                "sense_reads", "sense_reads_q10", "reads_q10"]), "",
           "## Per unit", "",
           fmt(pu, ["pair_id", "cluster", "unit", "median_log2fc_s0", "n_up_s0",
                    "median_log2fc_sense", "n_tested_sense", "n_up_sense", "antisense_%"]), ""]
    if notes:
        md += ["## Notes", ""] + [f"- {n}" for n in dict.fromkeys(notes)] + [""]
    md += ["Tables: `per_gene.tsv` (all 18 K3 genes, all 15 K2 genes, PP_2628), `per_unit.tsv`, "
           "`context.tsv`, `factorial.tsv`, `genotype.tsv`, `qc.tsv`; DESeq2 per contrast and "
           "per main effect: `de/`. Strand-blind tests: `shape/SHAPE.md`, `ceiling/CEILING.md` "
           "(figure: `ceiling/levels.png`, where each cluster sits per lineage and arm). "
           "Interpretation: `NOTES.md`.", ""]
    (OUT / "SUMMARY.md").write_text("\n".join(md))
    print(f"[T10] {len(pg)} gene rows, {len(pu)} unit rows, {len(qc)} QC rows -> {OUT}/SUMMARY.md")
    for n in dict.fromkeys(notes):
        print("  note:", n)


if __name__ == "__main__":
    main()

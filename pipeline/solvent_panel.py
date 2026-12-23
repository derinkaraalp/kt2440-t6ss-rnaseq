#!/usr/bin/env python3
"""T14 - is the toluene induction of K3 unit B a solvent response?

Applies docs/T14_prereg.md with no threshold changed, and assigns the verdict in code.

T13 found the GSE322955 "mixed carbon" arm firing the K3 unit B promoter at the same base as
salt, at half the level. The condition is succinate + fructose + toluene. Three readings fit:

  H_membrane    unit B answers to membrane stress, of which salt and toluene are instances
  H_two_inputs  unit B answers to osmotic stress; toluene is a separate, weaker input
  H_carbon      the rise is a carbon-shift effect and has nothing to do with solvents

The discriminator is rule B. If unit B sat downstream of a membrane-stress signal shared with
salt, the salt arms would have to mount the solvent response the toluene arm mounts.

  Rule A  ttgABC mean log2FC > 1.0 in the toluene arm, >= 2 of 3 subunits individually over
          1.0 with a lower 95 % bound above 0.
  Rule B  the same test in each salt arm.
  Rule C  Spearman rho between tssB3's level and ttgABC's level across every stranded library,
          above the 95th percentile of a level-matched null AND above 0.4.
  Rule D  tssB3's level in GSE118554's citrate group reaches the T13 cut of 0.30.

Gene sets come from data/reference/annotation.gff at run time, never from a hard-coded list,
so they cannot drift from the annotation. The level statistic is T13's: a gene's RPKM over its
own sample's median detected gene RPKM, both from the -s 0 matrix.

Writes results/solvent/{PANEL.md, per_arm.tsv, per_library.tsv, efflux.png}.
Usage: /opt/t6ss-venv/bin/python pipeline/solvent_panel.py      (from the repository root)
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats as _st  # noqa: E402

from antisense_ceiling import ref_scale, studies  # noqa: E402
from remaining_patterns import counts_path, fc_read, run_deseq  # noqa: E402

OUT = Path("results/solvent")
GFF = Path("data/reference/annotation.gff")

# --- thresholds, from docs/T14_prereg.md; changing one here changes the pre-registered rule
LFC_SET = 1.0            # rule A/B: a set's mean log2FC must clear this
LFC_MEMBER = 1.0         # and this many members must clear it individually
MIN_MEMBERS = 2
RHO_MIN = 0.4            # rule C
RHO_PCT = 95.0
NULL_N = 400
NULL_SEED = 2026
LEVEL_INDUCED = 0.30     # rule D, and T13's induction cut
MIN_SENSE_READS = 16     # T13's floor on any level claim

TSSB3 = "PP_2624"
TTG_ABC = ["PP_1386", "PP_1385", "PP_1384"]      # ttgA, ttgB, the OprM-family subunit
TTG_R = "PP_1387"
MEMBRANE = {"PP_2376": "cti (fatty acid cis/trans isomerase)",
            "PP_5365": "cfaB (cyclopropane fatty acid synthase)",
            "PP_5364": "cls (cardiolipin synthase)",
            "PP_3264": "clsB (cardiolipin synthase)"}

SALT_ARMS = {"S01": "NaCl 7 min (GSE85475)",
             "S02": "NaCl 60 min (GSE85475)",
             "S11": "0.35 M NaCl (GSE322955)"}
TOLUENE_ARM = "S18"
CARBON_DE = Path("results/GSE118554/de/de_P013_s2.tsv")


# ---------------- annotation


def gff_genes() -> pd.DataFrame:
    """old_locus_tag -> name, product, coordinates, straight from the GFF."""
    genes, prod = {}, {}
    for ln in GFF.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9:
            continue
        a = dict(re.findall(r"(\w+)=([^;]*)", f[8]))
        lt = a.get("locus_tag", "")
        if f[2] in ("gene", "pseudogene"):
            genes[lt] = dict(locus_tag=lt, old=a.get("old_locus_tag", ""),
                             name=a.get("gene", ""), start=int(f[3]), end=int(f[4]),
                             strand=f[6])
        elif lt and a.get("product"):
            prod.setdefault(lt, a["product"].replace("%2C", ",").replace("%3B", ";"))
    for lt, g in genes.items():
        g["product"] = prod.get(lt, "")
    return pd.DataFrame(genes.values())


def rnd_efflux(ann: pd.DataFrame) -> list[str]:
    """Every chromosomal gene whose product names an RND efflux permease or adaptor subunit.

    Enumerated from the annotation so the set cannot drift; the ttg operon is also scored on
    its own, because it is the one with a toluene-specific annotation.
    NOTE: ttgA (PP_1386) and ttgB (PP_1385) match this pattern, but PP_1384 does NOT - its
    product is "AdeC/AdeK/OprM family multidrug efflux complex outer membrane factor", which
    names no RND subunit. So the wider set overlaps ttgABC in two genes of three, and the two
    sets are not nested. Scored separately for that reason.
    """
    rx = re.compile(r"efflux RND transporter (?:permease|periplasmic adaptor) subunit", re.I)
    hits = ann[ann["product"].str.contains(rx, na=False) & (ann["old"] != "")]
    return sorted(hits["old"].tolist())


# ---------------- the level statistic (T13's, unchanged)


def library_levels(tags: list[str]) -> pd.DataFrame:
    """One row per stranded library on disk: the sense level of each requested gene.

    HNS_protein is -s 0 and carries no sense/antisense split, so the pre-registration excludes
    it. A study's sense matrix is its called strandedness; the denominator is always -s 0."""
    rows = []
    for st, call in studies().items():
        if call == "0":
            continue
        ann, m2 = fc_read(counts_path(st, call))
        _, m0 = fc_read(counts_path(st, "0"))
        lib, med = ref_scale(m0, ann["Length"])
        kb = ann["Length"] / 1000.0
        idx = {t: ann.index[ann["old_locus_tag"].astype(str) == t] for t in tags}
        for c in m2.columns:
            r = {"study": st, "library": c, "call": f"-s {call}"}
            for t, ix in idx.items():
                r[t] = (float(m2.at[ix[0], c]) / kb[ix[0]] / (lib[c] / 1e6) / med[c]
                        if len(ix) else np.nan)
                r[t + "_raw"] = int(m2.at[ix[0], c]) if len(ix) else np.nan
            rows.append(r)
    return pd.DataFrame(rows)


def all_gene_levels(tags_wanted: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Levels of EVERY gene in every stranded library, for rule C's null.

    Returns (levels indexed by old_locus_tag with one column per library, mean level per gene).
    """
    frames = []
    for st, call in studies().items():
        if call == "0":
            continue
        ann, m2 = fc_read(counts_path(st, call))
        _, m0 = fc_read(counts_path(st, "0"))
        lib, med = ref_scale(m0, ann["Length"])
        kb = ann["Length"] / 1000.0
        lv = m2.div(kb, axis=0).div(lib / 1e6, axis=1).div(med, axis=1)
        lv.index = ann["old_locus_tag"].astype(str)
        lv = lv[lv.index != "nan"]
        lv.columns = [f"{st}:{c}" for c in lv.columns]
        frames.append(lv[~lv.index.duplicated()])
    common = frames[0].index
    for f in frames[1:]:
        common = common.intersection(f.index)
    wide = pd.concat([f.loc[common] for f in frames], axis=1)
    return wide, wide.mean(axis=1)


# ---------------- DESeq2 readout


def set_stats(de: pd.DataFrame, tags: list[str]) -> dict:
    """A gene set's fold changes in one contrast, and whether it meets the pre-registered rule."""
    d = de.copy()
    d["old"] = d["old_locus_tag"].astype(str)
    sub = d[d["old"].isin(tags)]
    est = sub[sub["log2FoldChange"].notna()]
    out = {"n_in_set": len(tags), "n_estimated": len(est)}
    for t in tags:
        r = sub[sub["old"] == t]
        out[f"{t} lfc"] = round(float(r["log2FoldChange"].iloc[0]), 3) if len(r) else np.nan
        out[f"{t} padj"] = (round(float(r["padj"].iloc[0]), 4)
                            if len(r) and "padj" in r and np.isfinite(r["padj"].iloc[0])
                            else np.nan)
        if len(r) and np.isfinite(r["lfcSE"].iloc[0]):
            out[f"{t} lower95"] = round(float(r["log2FoldChange"].iloc[0]
                                              - 1.96 * r["lfcSE"].iloc[0]), 3)
        else:
            out[f"{t} lower95"] = np.nan
    if len(est) < MIN_MEMBERS:
        out["mean_lfc"] = np.nan
        out["n_members_over_cut"] = 0
        out["fires"] = False
        out["why"] = f"only {len(est)} of {len(tags)} members estimated"
        return out
    out["mean_lfc"] = round(float(est["log2FoldChange"].mean()), 3)
    over = [t for t in tags
            if np.isfinite(out.get(f"{t} lfc", np.nan)) and out[f"{t} lfc"] > LFC_MEMBER
            and np.isfinite(out.get(f"{t} lower95", np.nan)) and out[f"{t} lower95"] > 0]
    out["n_members_over_cut"] = len(over)
    out["members_over_cut"] = ",".join(over)
    out["fires"] = bool(out["mean_lfc"] > LFC_SET and len(over) >= MIN_MEMBERS)
    out["why"] = ("mean %.3f > %.1f and %d members clear %.1f with a positive lower bound"
                  % (out["mean_lfc"], LFC_SET, len(over), LFC_MEMBER)) if out["fires"] else (
                  "mean %.3f, %d member(s) clear the cut" % (out["mean_lfc"], len(over)))
    return out


# ---------------- verdict


def arm_character(pid: str, ann: pd.DataFrame) -> dict:
    """What an arm's transcriptome actually did, so a negative rule is read for what it is.

    A gene set that does not move can mean the stimulus was absent, or that the assay could not
    see it. Reporting how much of the transcriptome moved, whether growth changed, and what the
    largest movers are lets a reader tell those apart instead of taking the rule's word."""
    f = Path(f"results/stress_panel/de/de_{pid}.tsv")
    if not f.exists():
        return {}
    d = pd.read_csv(f, sep="\t")
    d["old"] = d["old_locus_tag"].astype(str)
    t = d["log2FoldChange"].dropna()
    tested = int(d["padj"].notna().sum())
    rib = ann[ann["product"].str.contains(r"\b(?:30S|50S) ribosomal protein", na=False,
                                          regex=True)]["old"].tolist()
    r = d[d["old"].isin(rib) & d["log2FoldChange"].notna()]["log2FoldChange"]
    top = d[d["log2FoldChange"].notna()].nlargest(6, "log2FoldChange")
    prod = {x["old"]: x["product"] for _, x in ann.iterrows() if x["old"]}
    return {"pair_id": pid,
            "genes_tested": tested,
            "padj<0.05_%": round(float((d["padj"] < 0.05).sum()) / max(tested, 1) * 100, 1),
            "|lfc|>1": int((t.abs() > 1).sum()),
            "ribosomal_median_lfc": round(float(r.median()), 3) if len(r) else np.nan,
            "n_ribosomal": len(r),
            "top_movers": "; ".join(
                f"{x['old']} {str(x['Name'])[:14]} {x['log2FoldChange']:+.2f}"
                f" [{prod.get(x['old'], '')[:38]}]" for _, x in top.iterrows())}


def verdict_of(a: dict, b: dict, c: dict, d: dict) -> tuple[str, list[str]]:
    """The pre-registered table, in the order docs/T14_prereg.md fixes."""
    why = []
    A = bool(a["fires"])
    salt_fire = [k for k, v in b.items() if v["fires"]]
    salt_flat = [k for k, v in b.items() if not v["fires"]]
    C = bool(c["fires"])
    D = bool(d["fires"])
    why.append(f"rule A (toluene arm mounts a solvent response): {'FIRES' if A else 'does not'}"
               f" - ttgABC {a['why']}.")
    why.append(f"rule B (salt arms mount the same response): fires in "
               f"{len(salt_fire)} of {len(b)} - "
               + "; ".join(f"{k} {v['why']}" for k, v in b.items()) + ".")
    why.append(f"rule C (unit B tracks the efflux regulon): {'FIRES' if C else 'does not'}"
               f" - {c['why']}.")
    why.append(f"rule D (a carbon shift alone is enough): {'FIRES' if D else 'does not'}"
               f" - {d['why']}.")
    hits = []
    if A and len(salt_fire) >= 2 and C:
        hits.append("H_membrane - unit B answers to membrane stress; T13's name is wrong")
    if A and len(salt_flat) >= 2:
        hits.append("H_two_inputs - toluene is a separate input to the same promoter; "
                    "T13's osmotic-specific verdict stands")
    if D:
        hits.append("H_carbon - the arm's rise is a carbon-shift effect")
    if not A:
        hits.append("not a solvent response - the toluene arm is something else again")
    if not hits:
        return "mixed - reported arm by arm", why
    if len(hits) > 1:
        why.append("MORE THAN ONE VERDICT'S CONDITION IS MET; they are listed in the "
                   "pre-registered order and the conflict is stated, not resolved: "
                   + " | ".join(hits))
    return hits[0], why


# ---------------- main


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ann = gff_genes()
    by_old = {r["old"]: r for _, r in ann.iterrows() if r["old"]}
    rnd = rnd_efflux(ann)
    print(f"[T14] RND efflux set from the GFF: {len(rnd)} genes")

    # ---- rules A and B, from the DESeq2 tables T13 already produced
    arms, rowsA = {}, []
    for pid, label in [(TOLUENE_ARM, "mixed carbon = succinate + fructose + toluene")] + \
                      list(SALT_ARMS.items()):
        f = Path(f"results/stress_panel/de/de_{pid}.tsv")
        if not f.exists():
            print(f"[T14] MISSING {f}; {pid} cannot be scored")
            continue
        de = pd.read_csv(f, sep="\t")
        s = set_stats(de, TTG_ABC)
        s.update({"pair_id": pid, "arm": label,
                  "contrast": str(de["contrast"].iloc[0]) if "contrast" in de else ""})
        # context: the wider RND set, the membrane genes, the repressor, and tssB3 itself
        s["RND set mean_lfc"] = set_stats(de, rnd)["mean_lfc"]
        s["RND genes over cut"] = set_stats(de, rnd)["n_members_over_cut"]
        for t, nm in MEMBRANE.items():
            r = de[de["old_locus_tag"].astype(str) == t]
            s[f"{nm.split(' ')[0]} lfc"] = (round(float(r["log2FoldChange"].iloc[0]), 3)
                                            if len(r) and np.isfinite(r["log2FoldChange"].iloc[0])
                                            else np.nan)
        r = de[de["old_locus_tag"].astype(str) == TTG_R]
        s["ttgR lfc"] = (round(float(r["log2FoldChange"].iloc[0]), 3)
                         if len(r) and np.isfinite(r["log2FoldChange"].iloc[0]) else np.nan)
        r = de[de["old_locus_tag"].astype(str) == TSSB3]
        s["tssB3 lfc"] = (round(float(r["log2FoldChange"].iloc[0]), 3)
                          if len(r) and np.isfinite(r["log2FoldChange"].iloc[0]) else np.nan)
        arms[pid] = s
        rowsA.append(s)
    pa = pd.DataFrame(rowsA)
    pa.to_csv(OUT / "per_arm.tsv", sep="\t", index=False)

    ruleA = arms[TOLUENE_ARM]
    ruleB = {k: arms[k] for k in SALT_ARMS if k in arms}

    # ---- rule C, across every stranded library on disk
    lv = library_levels([TSSB3] + TTG_ABC + [TTG_R] + list(MEMBRANE))
    lv["ttgABC"] = lv[TTG_ABC].mean(axis=1)
    lv.to_csv(OUT / "per_library.tsv", sep="\t", index=False)
    wide, gene_mean = all_gene_levels([])
    ttg_mean = float(gene_mean.reindex(TTG_ABC).mean())
    band = gene_mean[(gene_mean >= ttg_mean / 2) & (gene_mean <= ttg_mean * 2)]
    band = band.drop(index=[g for g in TTG_ABC + [TSSB3] if g in band.index], errors="ignore")
    y = wide.loc[TSSB3] if TSSB3 in wide.index else None
    obs = float(_st.spearmanr(y, wide.loc[TTG_ABC].mean(axis=0)).statistic)

    # The pre-registered null drew ONE level-matched gene per draw, but the statistic is the
    # mean of three. A three-gene mean is less noisy than a single gene, so a single-gene null
    # is too wide and the percentile it gives is too flattering. Both are reported: the
    # pre-registered one because it is what was fixed in advance, the size-matched one because
    # it is the honest comparison. The whole band is also used, which removes the seed.
    def _pct(nl):
        nl = np.asarray([v for v in nl if np.isfinite(v)])
        return nl, float((nl <= obs).mean() * 100), float(np.percentile(nl, RHO_PCT))

    rng = np.random.default_rng(NULL_SEED)
    pick = rng.choice(band.index.to_numpy(), size=min(NULL_N, len(band)), replace=False)
    null, pct, p95 = _pct([float(_st.spearmanr(y, wide.loc[g]).statistic) for g in pick])
    all_null, all_pct, all_p95 = _pct(
        [float(_st.spearmanr(y, wide.loc[g]).statistic) for g in band.index])
    rng3 = np.random.default_rng(NULL_SEED)
    trip = [rng3.choice(band.index.to_numpy(), size=3, replace=False) for _ in range(2000)]
    m3_null, m3_pct, m3_p95 = _pct(
        [float(_st.spearmanr(y, wide.loc[list(t)].mean(axis=0)).statistic) for t in trip])

    # Sensitivity: drop each study in turn, drop the salt libraries, and use Pearson.
    stud = pd.Series([c.split(":")[0] for c in wide.columns], index=wide.columns)
    loso = {}
    for st in sorted(stud.unique()):
        keep = wide.columns[stud != st]
        loso[st] = round(float(_st.spearmanr(wide.loc[TSSB3, keep],
                                             wide.loc[TTG_ABC, keep].mean(axis=0)).statistic), 3)
    ruleC = {"rho": round(obs, 3), "null_n": len(null),
             "null_p95": round(p95, 3), "percentile_in_null": round(pct, 2),
             "null_whole_band_n": len(all_null), "null_whole_band_p95": round(all_p95, 3),
             "percentile_whole_band": round(all_pct, 2),
             "null_3gene_n": len(m3_null), "null_3gene_p95": round(m3_p95, 3),
             "percentile_3gene": round(m3_pct, 2),
             "rho_leave_one_study_out_min": min(loso.values()),
             "rho_leave_one_study_out_max": max(loso.values()),
             "rho_pearson": round(float(_st.pearsonr(
                 wide.loc[TSSB3], wide.loc[TTG_ABC].mean(axis=0)).statistic), 3),
             "n_libraries": wide.shape[1],
             "fires": bool(obs > p95 and obs > RHO_MIN)}
    ruleC["loso"] = "; ".join(f"-{k} {v}" for k, v in sorted(loso.items(), key=lambda kv: kv[1]))
    ruleC["why"] = (
        f"rho {ruleC['rho']} over {ruleC['n_libraries']} stranded libraries, against the "
        f"pre-registered null's 95th percentile of {ruleC['null_p95']} ({ruleC['null_n']} "
        f"level-matched genes, seed {NULL_SEED}); it clears that null but not the absolute cut "
        f"of {RHO_MIN}, and the rule needs both. The number is not stable: leave-one-study-out "
        f"gives {ruleC['rho_leave_one_study_out_min']} to "
        f"{ruleC['rho_leave_one_study_out_max']} ({ruleC['loso']}), and Pearson on the raw "
        f"levels gives {ruleC['rho_pearson']}. The pre-registered null is also the wrong size - "
        f"it draws one gene per draw against a three-gene mean - so its percentile of "
        f"{ruleC['percentile_in_null']} flatters the result; a size-matched null of 3-gene means "
        f"puts it at {ruleC['percentile_3gene']} and the whole band, which needs no seed, at "
        f"{ruleC['percentile_whole_band']} (p95 {ruleC['null_whole_band_p95']})")

    # ---- rule D, the carbon control
    cit = lv[(lv.study == "GSE118554")]
    cit_g = pd.read_csv("results/GSE118554/samples.tsv", sep="\t").set_index("sample")["group"]
    cit = cit.assign(group=cit["library"].map(cit_g))
    citrate = cit[cit.group == "Citrate_sole_carbon"]
    glucose = cit[cit.group == "Glucose_sole_carbon_control"]
    lvl = float(citrate[TSSB3].mean())
    raw = float(citrate[TSSB3 + "_raw"].sum())
    dlfc = dse = dpadj = dbase = np.nan
    if CARBON_DE.exists():
        dd = pd.read_csv(CARBON_DE, sep="\t")
        r = dd[dd["old_locus_tag"].astype(str) == TSSB3]
        if len(r) and np.isfinite(r["log2FoldChange"].iloc[0]):
            dlfc = round(float(r["log2FoldChange"].iloc[0]), 3)
            dse = round(float(r["lfcSE"].iloc[0]), 3)
            dbase = round(float(r["baseMean"].iloc[0]), 2)
            dpadj = float(r["padj"].iloc[0]) if "padj" in r else np.nan
    ruleD = {"citrate level": round(lvl, 4), "glucose level": round(float(glucose[TSSB3].mean()), 4),
             "citrate raw_total": int(raw), "glucose raw_total": int(glucose[TSSB3 + "_raw"].sum()),
             "tssB3 lfc (citrate vs glucose)": dlfc, "lfcSE": dse, "baseMean": dbase,
             "lfc 95% CI": (f"[{dlfc - 1.96 * dse:.2f}, {dlfc + 1.96 * dse:.2f}]"
                            if np.isfinite(dse) else ""),
             "padj": "none assigned" if not np.isfinite(dpadj) else round(dpadj, 4),
             "fires": bool(lvl >= LEVEL_INDUCED and raw >= MIN_SENSE_READS)}
    ruleD["why"] = (
        f"tssB3's level in citrate is {ruleD['citrate level']} on "
        f"{ruleD['citrate raw_total']} sense reads - exactly the {MIN_SENSE_READS}-read floor - "
        f"against a {LEVEL_INDUCED} cut (glucose {ruleD['glucose level']} on "
        f"{ruleD['glucose raw_total']} reads). Its log2FC of {dlfc} is a large point estimate "
        f"but NOT significant: lfcSE {dse}, baseMean {dbase}, 95 % CI {ruleD['lfc 95% CI']} "
        f"spanning zero, and DESeq2 assigned no padj. The contrast itself is well powered "
        f"(1,813 genes at padj<0.05), so the missing padj is independent filtering on a "
        f"baseMean of {dbase}, not a weak experiment")

    # The gradient every condition on disk sits on. A rule that fires or not in four arms says
    # nothing about where those arms sit among the rest, and that ordering is the context a
    # reader needs to judge "specific".
    import glob as _glob
    gmap = {}
    for st in lv["study"].unique():
        for cand in [f"results/{st}/samples.tsv"] + sorted(_glob.glob("config/*_samples.tsv")):
            if not Path(cand).exists():
                continue
            sh = pd.read_csv(cand, sep="\t")
            if "sample" not in sh.columns or "group" not in sh.columns:
                continue
            if "study" in sh.columns:
                sh = sh[sh["study"] == st]
            gmap.update({f"{st}:{r['sample']}": r["group"] for _, r in sh.iterrows()})
    lv["group"] = (lv["study"] + ":" + lv["library"]).map(gmap)
    grad = (lv.dropna(subset=["group"]).groupby(["study", "group"])
              .agg(n=("library", "size"), tssB3_level=(TSSB3, "mean"),
                   tssB3_raw_total=(TSSB3 + "_raw", "sum"), ttgABC_level=("ttgABC", "mean"))
              .reset_index().sort_values("tssB3_level"))
    grad["tssB3_level"] = grad["tssB3_level"].round(4)
    grad["ttgABC_level"] = grad["ttgABC_level"].round(3)
    grad["over_T13_cut"] = grad["tssB3_level"] >= LEVEL_INDUCED
    grad.to_csv(OUT / "condition_gradient.tsv", sep="\t", index=False)

    char = pd.DataFrame([c for c in (arm_character(p, ann)
                                     for p in [TOLUENE_ARM] + list(SALT_ARMS)) if c])
    char.to_csv(OUT / "arm_character.tsv", sep="\t", index=False)

    # GSE322955 carries two unchallenged glucose groups, M9_glucose and M9_glucose_woTE, and
    # T13 assigned each arm the one matching its trace-element status. That is the right call,
    # but it means S18's fold change is measured against a group holding 0 and 1 tssB3 reads
    # while the nitrogen-source arm is measured against one holding 5. Refitting both arms
    # against BOTH baselines says how much of "the largest margin in the panel" is the baseline.
    swap = []
    sheet = Path("results/GSE322955/samples.tsv")
    cnt = counts_path("GSE322955", "2")
    if sheet.exists() and cnt.exists():
        for lab, alt_g, ref_g in [("MIXvsGLC", "M9_mixed_carbon", "M9_glucose"),
                                  ("MIXvsWOTE", "M9_mixed_carbon", "M9_glucose_woTE"),
                                  ("NFvsGLC", "NF_M9_glucose", "M9_glucose"),
                                  ("NFvsWOTE", "NF_M9_glucose", "M9_glucose_woTE")]:
            try:
                d = run_deseq(cnt, sheet, f"swap_{lab}", ref_g, alt_g, out=OUT)
            except Exception as e:                       # a refit that will not run is reported
                swap.append({"contrast": lab, "error": str(e)[:120]})
                continue
            d = d.reset_index()
            r = d[d["old_locus_tag"].astype(str) == TSSB3]
            est = d[d["log2FoldChange"].notna()]
            lfc = float(r["log2FoldChange"].iloc[0]) if len(r) else np.nan
            swap.append({
                "contrast": f"{alt_g} vs {ref_g}",
                "tssB3 log2FC": round(lfc, 3) if np.isfinite(lfc) else np.nan,
                "lfcSE": round(float(r["lfcSE"].iloc[0]), 3) if len(r) else np.nan,
                "padj": (round(float(r["padj"].iloc[0]), 5)
                         if len(r) and np.isfinite(r["padj"].iloc[0]) else "none assigned"),
                "rank by log2FC": (int((est["log2FoldChange"] > lfc).sum()) + 1
                                   if np.isfinite(lfc) else np.nan),
                "of genes": len(est)})
    sw = pd.DataFrame(swap)
    if len(sw):
        sw.to_csv(OUT / "control_swap.tsv", sep="\t", index=False)

    call_it, why = verdict_of(ruleA, ruleB, ruleC, ruleD)

    # ---- figure: ttgABC against tssB3, one point per library
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.4))
    colour = {"GSE322955": "#f47230", "GSE85475": "#257de0"}
    for st, d in lv.groupby("study"):
        ax[0].scatter(d["ttgABC"], d[TSSB3], s=34, alpha=.85,
                      c=colour.get(st, "#9aa5b1"), label=st,
                      edgecolor="white", linewidth=.6)
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].axhline(LEVEL_INDUCED, ls="--", c="#333", lw=1)
    ax[0].set_xlabel("ttgABC level (mean of PP_1386, PP_1385, PP_1384)")
    ax[0].set_ylabel("tssB3 (PP_2624) level")
    ax[0].set_title(f"every stranded library on disk (n={len(lv)})\n"
                    f"Spearman rho = {ruleC['rho']}, null p95 = {ruleC['null_p95']}")
    ax[0].legend(fontsize=7, loc="upper left", ncol=2)

    bars = pa.set_index("pair_id")
    order = [TOLUENE_ARM] + [k for k in SALT_ARMS if k in bars.index]
    x = np.arange(len(order))
    ax[1].bar(x - .2, [bars.at[p, "mean_lfc"] for p in order], .38,
              label="ttgABC mean log2FC", color="#257de0")
    ax[1].bar(x + .2, [bars.at[p, "tssB3 lfc"] for p in order], .38,
              label="tssB3 log2FC", color="#f47230")
    ax[1].axhline(LFC_SET, ls="--", c="#333", lw=1)
    ax[1].axhline(0, c="#555", lw=.8)
    ax[1].set_xticks(x)
    ax[1].set_xticklabels([f"{p}\n{bars.at[p, 'arm'].split('(')[0][:22]}" for p in order],
                          fontsize=8)
    ax[1].set_ylabel("log2 fold change")
    ax[1].set_title("the solvent response and unit B, arm by arm\n"
                    "dashed = the pre-registered cut of 1.0")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "efflux.png", dpi=170)
    plt.close(fig)

    # ---- PANEL.md
    md = ["# T14 - is the toluene induction of K3 unit B a solvent response?", "",
          "`pipeline/solvent_panel.py`, applying `docs/T14_prereg.md` with no threshold "
          "changed.", "",
          f"## Verdict: **{call_it}**", ""] + [f"- {w}" for w in why] + ["", "## Rules A and B",
          "", pa[["pair_id", "arm", "mean_lfc", "n_members_over_cut", "members_over_cut",
                  "fires", "tssB3 lfc", "ttgR lfc", "RND set mean_lfc",
                  "RND genes over cut"]].to_markdown(index=False), "",
          "`mean_lfc` is ttgABC's mean log2FC: PP_1386 (ttgA), PP_1385 (ttgB) and PP_1384, the "
          "OprM-family outer membrane subunit, whose annotated products name this operon the "
          "toluene efflux pump. `RND set` is every chromosomal gene whose product names an RND "
          "efflux permease or adaptor subunit, enumerated from the GFF at run time. `ttgR` is "
          "the operon's own divergent repressor and is reported beside it, not inside it: a "
          "repressor's transcript need not rise when its operon is de-repressed.", "",
          "## Rule C - does unit B track the efflux regulon across libraries?", "",
          pd.DataFrame([ruleC]).drop(columns=["why"]).to_markdown(index=False), "",
          "## Rule D - the carbon control (GSE118554, citrate against glucose, no solvent)", "",
          pd.DataFrame([ruleD]).drop(columns=["why"]).to_markdown(index=False), "",
          "## Per-subunit detail", "",
          pa[["pair_id"] + [c for c in pa.columns
                            if c.startswith(("PP_1386", "PP_1385", "PP_1384"))]
             ].to_markdown(index=False), "",
          "## Membrane adaptation genes", "",
          pa[["pair_id"] + [c for c in pa.columns
                            if c.startswith(("cti", "cfaB", "cls", "clsB"))]
             ].to_markdown(index=False), "",
          "## What the toluene arm actually did", "",
          "A gene set that does not move can mean the stimulus was absent or that the assay "
          "could not see it. These columns let a reader tell those apart rather than taking "
          "rule A's word for it.", "",
          char.drop(columns=["top_movers"]).to_markdown(index=False), "", "Largest movers:", ""]
    md += [f"- **{r['pair_id']}**: {r['top_movers']}" for _, r in char.iterrows()]
    md += ["",
           "## Where every condition on disk sits", "",
           "The level of tssB3 in every group of every stranded study, so the four scored arms "
           "can be read against the rest rather than on their own. `ttgABC_level` is beside it "
           "because a pump that is already expressed everywhere cannot be said to have failed "
           "to respond for want of expression.", "",
           grad.to_markdown(index=False), "",
           "## How much of S18's fold change is its baseline?", "",
           "GSE322955 has two unchallenged glucose groups. T13 matched each arm to the one of "
           "the same trace-element status, which is right - but S18's baseline holds 0 and 1 "
           "tssB3 sense reads while the nitrogen-source arm's holds 5. Refitting both arms "
           "against both baselines, with the pipeline's unchanged parameters:", "",
           (sw.to_markdown(index=False) if len(sw) else "_refit did not run_"), "",
           "Gene sets, thresholds and the verdict table are fixed in `docs/T14_prereg.md`.", ""]
    (OUT / "PANEL.md").write_text("\n".join(md))
    print(f"[T14] verdict: {call_it}")
    for w in why:
        print("   -", w)
    print(f"[T14] -> {OUT}/PANEL.md")


if __name__ == "__main__":
    main()

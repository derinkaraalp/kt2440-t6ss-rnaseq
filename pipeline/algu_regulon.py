#!/usr/bin/env python3
"""T12 - why does the A6 lineage switch K2 and K3 on?

The answer this finds: A6 has an activated AlgU (sigma-22 / RpoE-family) envelope stress
sigma factor, and the alginate operon it governs is on with it. The same state appears, in a
completely different experiment, after 60 minutes of salt - where K2 and K3 are also on.

BE CLEAR ABOUT WHAT IS EXPLORATORY HERE. The hypothesis was not pre-registered: it was read
off the data, by asking which genes are on in A6 and in none of the other six lineages. T13
and T14 were pre-registered; this is not, and no amount of downstream testing makes it so.
What the script does instead is split discovery from test:

  DISCOVERY (ALE, 7 lineages)   what else is on in A6, and nothing else explains it
  HELD OUT (the other 9 studies, 81 stranded libraries)   does T6SS track AlgU where the
                                                          hypothesis did not come from?

The AlgU reporter is the algU-mucABCD operon itself, PP_1427-PP_1430. That is a reporter and
not a circular one: AlgU transcribes its own operon, so the operon's level reads out AlgU
activity, and the set is defined by the annotation rather than by anything about T6SS. The
alginate biosynthesis operon PP_1280-PP_1288 is the second, independent reporter - AlgU's
best-known target in Pseudomonas and the one whose constitutive activation defines the mucoid
phenotype.

What this cannot do on its own is name the mutation. pipeline/ale_variants.py now does part
of that job: the ALE BAMs are back on disk and it recovers point mutations in genes expressed
in all three galETKM lineages. Its output is read in here when present. What stays out of
reach is everything that scan cannot see - rearrangements, insertion elements, duplications
and large deletions; intergenic DNA; and any gene silent in A5 or A8, which includes K2 and
K3 themselves. The ENA sweep of 2026-12-21 established that no DNA-seq exists for these
isolates, so nothing closes those gaps from public data. A mucA lesion is the usual cause of
this state in Pseudomonas and remains a guess; the scan did not find one.

Writes results/algu/{REGULON.md, ale_lineages.tsv, held_out.tsv, stress_arms.tsv, algu.png}.
Usage: /opt/t6ss-venv/bin/python pipeline/algu_regulon.py      (from the repository root)
"""
import json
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
from remaining_patterns import counts_path, fc_read  # noqa: E402

OUT = Path("results/algu")
GFF = Path("data/reference/annotation.gff")

ALGU_OP = ["PP_1427", "PP_1428", "PP_1429", "PP_1430"]   # algU(rpoE)-mucA-mucB-mucD
# The contiguous minus-strand alginate block runs PP_1277-PP_1288, twelve genes with 12-141 bp
# gaps. It was cut at 1280 here until the T12 audit; PP_1277 (AlgA) and PP_1278 (AlgF) are part
# of it (PP_1276 is on the plus strand and PP_1289 is 801 bp away, so those are the real ends).
ALGINATE = [f"PP_{n}" for n in range(1277, 1289)]
K3_B = "PP_2624"      # tssB3, promoter-proximal gene of K3 unit B
K2_B = "PP_4074"      # tssB2, the same position in K2
K3_UNIT_B = [f"PP_{n}" for n in range(2610, 2625)]
K3_UNIT_A = [f"PP_{n}" for n in range(2625, 2628)]
K2_UNIT_B = [f"PP_{n}" for n in range(4074, 4086)]
K1 = [f"PP_{n}" for n in range(3088, 3111)]
# Any null band must exclude the target's own clusters: a draw containing another K3 gene is
# not a null draw. The T12 audit found 17.7 % of draws in one band were contaminated this way.
HCP = ["PP_4082", "PP_2615"]        # hcp2, hcp3 - see CLAUDE.md
ALL_T6SS = sorted(set(K3_UNIT_B + K3_UNIT_A + K2_UNIT_B + K1 + [K3_B, K2_B]
                      + [f"PP_{n}" for n in range(4071, 4074)]))

NULL_N = 2000
NULL_SEED = 2026
RHO_PCT = 95.0
DISCOVERY_STUDY = "ALE"


# ---------------- annotation


def gff_genes() -> pd.DataFrame:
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
            genes[lt] = dict(old=a.get("old_locus_tag", ""), name=a.get("gene", ""),
                             start=int(f[3]), end=int(f[4]), strand=f[6])
        elif lt and a.get("product"):
            prod.setdefault(lt, a["product"].replace("%2C", ",").replace("%3B", ";"))
    for lt, g in genes.items():
        g["product"] = prod.get(lt, "")
    d = pd.DataFrame(genes.values())
    return d[d["old"] != ""].set_index("old")


# ---------------- levels (T13's statistic, unchanged)


def study_levels(st: str, call: str, q10: bool = False) -> tuple[pd.DataFrame, pd.Series]:
    """Per-library level of every gene in one study, and raw sense counts for the T6SS genes.

    q10 reads the MAPQ >= 10 table instead. The library size and the median detected gene
    still come from the unfiltered -s 0 matrix, so the scale is the same one every other
    level in this project is on and the two columns can be compared."""
    ann, m2 = fc_read(counts_path(st, call, q10=q10))
    _, m0 = fc_read(counts_path(st, "0"))
    lib, med = ref_scale(m0, ann["Length"])
    kb = ann["Length"] / 1000.0
    lv = m2.div(kb, axis=0).div(lib / 1e6, axis=1).div(med, axis=1)
    tags = ann["old_locus_tag"].astype(str)
    lv.index, raw = tags, m2.copy()
    raw.index = tags
    keep = (tags != "nan").values & ~tags.duplicated().values
    return lv[keep], raw[keep]


def groups_of(st: str) -> pd.Series:
    f = Path("results") / st / "samples.tsv"
    if not f.exists():
        return pd.Series(dtype=object)
    s = pd.read_csv(f, sep="\t")
    return s.set_index("sample")["group"] if "group" in s else pd.Series(dtype=object)


def all_levels() -> tuple[pd.DataFrame, pd.Series]:
    """Every stranded library on disk, columns labelled "<study>:<library>"."""
    frames = []
    for st, call in studies().items():
        if call == "0":          # no sense/antisense split to take
            continue
        lv, _ = study_levels(st, call)
        lv.columns = [f"{st}:{c}" for c in lv.columns]
        frames.append(lv)
    common = frames[0].index
    for f in frames[1:]:
        common = common.intersection(f.index)
    wide = pd.concat([f.loc[common] for f in frames], axis=1)
    return wide, wide.mean(axis=1)


# ---------------- the held-out test


def tracks(wide: pd.DataFrame, gene_mean: pd.Series, target: str, reporter: list[str],
           label: str) -> dict:
    """Does `target` track the mean level of `reporter` better than level-matched genes do?

    The null draws sets of the SAME SIZE as the reporter from genes whose mean level is within
    a factor of two of the reporter's, with the reporter and the target excluded. Matching the
    size matters: a mean of four genes is less noisy than one gene, and a single-gene null
    would make any multi-gene statistic look better than it is (T14 learned this the hard way).
    """
    rep = [g for g in reporter if g in wide.index]
    if target not in wide.index or len(rep) < 2:
        return {"set": label, "note": "reporter or target missing"}
    y = wide.loc[target]
    obs = float(_st.spearmanr(y, wide.loc[rep].mean(axis=0)).statistic)
    m = float(gene_mean.reindex(rep).mean())
    band = gene_mean[(gene_mean >= m / 2) & (gene_mean <= m * 2)]
    band = band.drop(index=[g for g in rep + [target] + ALL_T6SS if g in band.index],
                     errors="ignore")
    rng = np.random.default_rng(NULL_SEED)
    null = []
    for _ in range(NULL_N):
        pick = rng.choice(band.index.to_numpy(), size=min(len(rep), len(band)), replace=False)
        null.append(float(_st.spearmanr(y, wide.loc[list(pick)].mean(axis=0)).statistic))
    null = np.array([v for v in null if np.isfinite(v)])
    p95 = float(np.percentile(null, RHO_PCT))
    return {"set": label, "target": target, "n_libraries": wide.shape[1],
            "reporter_n": len(rep), "rho": round(obs, 3),
            "null_p95": round(p95, 3), "null_n": len(null), "band_n": len(band),
            "percentile": round(float((null <= obs).mean() * 100), 2),
            "above_null_p95": bool(obs > p95)}


# A contrast each appears in several tables (sense, senseQ10, noBad, and the stress panel's own
# copy), and correlating over the lot counts the same experiment up to five times. An earlier
# run of this analysis did exactly that and reported rho 0.388 where the deduplicated answer is
# 0.192, so the list below is explicit rather than globbed.
HELD_OUT_CONTRASTS = [
    ("stress_panel", f"S{n:02d}") for n in (1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 15, 16, 17, 18,
                                            19, 20)
] + [("GSE118554", "P013_s2"), ("GSE149827", "P016_s2"), ("GSE149827", "P020_s2"),
     ("GSE214391", "P021_s2"), ("GSE281821", "s2"), ("GSE287362", "P025_s1"),
     ("GSE287362", "P026_s1"), ("controls", "H1_allQ10"), ("controls", "H2_allQ10"),
     ("controls", "H3_allQ10")]
# controls:H4_allQ10 was in this list and is not independent of the two above it: over the
# 5,516 genes present in all three it equals H1 + H3 at Pearson r = 0.999991 (it is the
# interaction arm of one 2x2 factorial, which results/controls/NOTES.md already records).
# Dropping it is the point of naming contrasts explicitly instead of globbing them.


def contrast_space_test() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Does the T6SS fold change track AlgU's ACROSS CONTRASTS, more than other gene sets do?

    Levels across libraries are dominated by which study a library came from; fold changes
    inside a contrast are not, so this is the better-posed version of the same question. The
    ALE contrasts - the ones the hypothesis came from - are excluded by construction."""
    cols, base = {}, {}
    for st, lab in HELD_OUT_CONTRASTS:
        f = Path("results") / st / "de" / f"de_{lab}.tsv"
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t", low_memory=False)
        if "old_locus_tag" not in d.columns:
            continue
        d["old"] = d["old_locus_tag"].astype(str)
        d = d[d["old"] != "nan"].drop_duplicates("old").set_index("old")
        cols[f"{st}:{lab}"] = d["log2FoldChange"]
        if "baseMean" in d:
            base[f"{st}:{lab}"] = d["baseMean"]
    M, B = pd.DataFrame(cols), pd.DataFrame(base)

    def rho(tags, target):
        s = M.reindex([t for t in tags if t in M.index]).median()
        ok = s.notna() & target.notna()
        return (float(_st.spearmanr(s[ok], target[ok]).statistic) if ok.sum() >= 5
                else np.nan), int(ok.sum())

    mb = B.mean(axis=1)
    out = []
    for target, rep, lab in [(K3_B, ALGU_OP, "tssB3 vs algU operon"),
                             (K2_B, ALGU_OP, "tssB2 vs algU operon"),
                             (K3_B, ALGINATE, "tssB3 vs alginate operon"),
                             (K2_B, ALGINATE, "tssB2 vs alginate operon")]:
        if target not in M.index:
            continue
        y = M.loc[target]
        obs, n = rho(rep, y)
        am = mb.reindex([g for g in rep if g in mb.index]).mean()
        band = mb[(mb >= am / 2) & (mb <= am * 2)].drop(
            index=[g for g in rep + ALL_T6SS if g in mb.index], errors="ignore")
        rng = np.random.default_rng(NULL_SEED)
        null = []
        for _ in range(NULL_N):
            pick = rng.choice(band.index.to_numpy(), size=min(len(rep), len(band)),
                              replace=False)
            null.append(rho(list(pick), y)[0])
        null = np.array([v for v in null if np.isfinite(v)])
        p95 = float(np.percentile(null, RHO_PCT))
        out.append({"set": lab, "n_contrasts": n, "rho": round(obs, 3),
                    "null_p95": round(p95, 3), "band_n": len(band), "null_n": len(null),
                    "percentile": round(float((null <= obs).mean() * 100), 1),
                    "above_null_p95": bool(obs > p95)})
    return pd.DataFrame(out), M, B


MRP_OPERON = [f"PP_{n}" for n in range(2225, 2231)]   # Na+/H+ antiporter subunits G,F,E,D,C,A
SALT_CONTRASTS = ["stress_panel:S01", "stress_panel:S02", "stress_panel:S11"]


def coexpression_scan(M: pd.DataFrame, B: pd.DataFrame, ann: dict) -> tuple:
    """The free route docs/TASKS.md asked for: which operons track K2/K3 across contrasts?

    Ranking every gene by its fold-change correlation with tssB3 over the held-out contrasts
    answers it without new data and without a hypothesis to flatter. Two nulls, because a
    single gene scoring high means little among 5,500: one draws expression-matched sets of
    the same size, the other slides a window of the same size along the genome, which is the
    harder comparison because neighbours are co-regulated by construction."""
    y = M.loc[K3_B]

    def rho(tags, sub=None):
        m_ = sub if sub is not None else M
        yy = m_.loc[K3_B]
        s = m_.reindex([t for t in tags if t in m_.index]).median()
        ok = s.notna() & yy.notna()
        return float(_st.spearmanr(s[ok], yy[ok]).statistic) if ok.sum() >= 8 else np.nan

    per_gene = {}
    for t in M.index:
        v, ok = M.loc[t], M.loc[t].notna() & y.notna()
        if ok.sum() >= 12:
            per_gene[t] = _st.spearmanr(v[ok], y[ok]).statistic
    per_gene = pd.Series(per_gene).dropna().sort_values(ascending=False)

    # the operon, against both nulls and against subsets of the contrasts
    rows = []
    mb = B.mean(axis=1)
    am = mb.reindex(MRP_OPERON).mean()
    band = mb[(mb >= am / 3) & (mb <= am * 3)].drop(
        index=[g for g in MRP_OPERON + ALL_T6SS if g in mb.index], errors="ignore")
    for keep, lab in [(list(M.columns), "all held-out contrasts"),
                      ([c for c in M.columns if c not in SALT_CONTRASTS], "salt contrasts dropped"),
                      ([c for c in M.columns if c.startswith("stress_panel")
                        and c not in SALT_CONTRASTS], "stress panel only, no salt"),
                      ([c for c in M.columns if not c.startswith("stress_panel")],
                       "no stress panel at all")]:
        sub = M[keep]
        obs = rho(MRP_OPERON, sub)
        rng = np.random.default_rng(NULL_SEED)
        null = np.array([rho(list(rng.choice(band.index.to_numpy(), 6, replace=False)), sub)
                         for _ in range(1500)])
        null = null[np.isfinite(null)]
        rows.append({"contrasts": lab, "n": int(sub.loc[K3_B].notna().sum()),
                     "rho": round(obs, 3), "null_p95": round(float(np.percentile(null, 95)), 3),
                     "null_p99": round(float(np.percentile(null, 99)), 3),
                     "percentile": round(float((null <= obs).mean() * 100), 1),
                     "above_null_p99": bool(obs > np.percentile(null, 99))})
    subset = pd.DataFrame(rows)

    # positional null: every 6-gene window of genomic neighbours
    ordered = sorted([t for t in M.index if t in ann], key=lambda t: ann[t]["start"])
    wins = [(rho(ordered[i:i + 6]), ordered[i], ordered[i + 5])
            for i in range(len(ordered) - 5)]   # -5, so the last window is included
    wins = [w for w in wins if np.isfinite(w[0])]
    wins.sort(reverse=True)
    top = pd.DataFrame([{"rho": round(v, 3), "from": a_, "to": b_,
                         "from_product": ann[a_]["product"][:46],
                         "to_product": ann[b_]["product"][:46]} for v, a_, b_ in wins[:8]])
    obs = rho(MRP_OPERON)
    top.attrs["n_windows"] = len(wins)
    top.attrs["beating"] = int(sum(1 for v, _, _ in wins if v > obs))

    # Which clusters does this reach, and where inside them? K1 is the internal negative: if
    # the correlation were "T6SS genes drift with stress", K1 would show it too.
    def one(t):
        if t not in M.index:
            return np.nan
        v, ok = M.loc[t], M.loc[t].notna() & ym0.notna()
        return (float(_st.spearmanr(v[ok], ym0[ok]).statistic) if ok.sum() >= 10 else np.nan)
    ym0 = M.reindex(MRP_OPERON).median()
    p99 = None
    reach = []
    for nm, tags in [("K3 unit B", K3_UNIT_B), ("K3 unit A", K3_UNIT_A),
                     ("K2 unit B", K2_UNIT_B), ("K2 unit A", [f"PP_{n}" for n in range(4071, 4074)]),
                     ("K1", K1)]:
        vals = np.array([one(t) for t in tags])
        vals = vals[np.isfinite(vals)]
        if not len(vals):
            continue
        reach.append({"cluster": nm, "n_genes": len(vals), "median_rho": round(float(np.median(vals)), 3),
                      "max_rho": round(float(vals.max()), 3)})
    reach = pd.DataFrame(reach)

    # And within unit B, which is on the minus strand, so PP_2624 is promoter-proximal.
    grad = [(i, one(f"PP_{n}")) for i, n in enumerate(range(2624, 2609, -1))]
    grad = [(i, v) for i, v in grad if np.isfinite(v)]
    gs = _st.spearmanr([i for i, _ in grad], [v for _, v in grad])

    # The reciprocal test, which is the one that does not depend on a null. Rank the whole
    # genome against the OPERON's median instead of against tssB3: if the link is real, tssB3
    # should come near the top of that list too, and it does not have to.
    ym = M.reindex(MRP_OPERON).median()
    rec = {}
    for t in M.index:
        v, ok = M.loc[t], M.loc[t].notna() & ym.notna()
        if ok.sum() >= 12:
            rec[t] = _st.spearmanr(v[ok], ym[ok]).statistic
    rec = pd.Series(rec).dropna().sort_values(ascending=False)
    others = [t for t in rec.index if t not in MRP_OPERON and t != K3_B]
    top.attrs["recip_rank"] = int(list(rec.index).index(K3_B) + 1)
    top.attrs["recip_n"] = len(rec)
    top.attrs["recip_rho"] = round(float(rec[K3_B]), 3)
    top.attrs["recip_next"] = others[0]
    top.attrs["recip_next_rho"] = round(float(rec[others[0]]), 3)
    top.attrs["recip_p99"] = round(float(rec.abs().quantile(0.99)), 3)
    top.attrs["reach"] = reach
    top.attrs["grad_rho"] = round(float(gs.statistic), 3)
    top.attrs["grad_p"] = round(float(gs.pvalue), 3)
    top.attrs["grad_n"] = len(grad)
    return per_gene, subset, top


# ---------------- main


MVAT = "PP_1366"          # = turA in the HNS study; the GFF calls it mvaT
def _scanned():
    """Positions with >= 10 reads in all six ALE libraries.

    Read from the footprint the scan itself wrote. It used to be a hand-copied
    constant, which drifted 22 positions behind the file it cited.
    """
    import json as _j
    try:
        return int(_j.loads(Path("results/algu/ale_scan_footprint.json").read_text())
                   ["positions_scanned"])
    except Exception:
        return None
# KT2440 carries FIVE MvaT/MvaU-family nucleoid proteins, not one. Grepped from
# data/reference/annotation.gff on the CDS product string; mvaT is only the named member.
MVAT_FAMILY = ["PP_0017", "PP_1366", "PP_2947", "PP_3693", "PP_3765"]


def matched_null(target_vals, target_cov, pool_vals, pool_cov, n=10000, seed=7,
                 greater=True):
    """Is the target set's median unusual AMONG SETS OF THE SAME EXPRESSION?

    The 46-gene set was selected for being OFF in six lineages, i.e. for low expression.
    Comparing it to all genes therefore tests 'are low-expressed genes different', not
    'is this set different'. Each draw replaces every target gene with a pool gene of
    similar coverage."""
    rng = np.random.default_rng(seed)
    o = np.argsort(pool_cov)
    pc, pv = np.asarray(pool_cov)[o], np.asarray(pool_vals)[o]
    obs = float(np.median(target_vals))
    med = np.empty(n)
    for k in range(n):
        idx = np.searchsorted(pc, target_cov)
        lo = np.maximum(0, idx - 25)
        hi = np.minimum(len(pc), idx + 25)
        med[k] = np.median(pv[rng.integers(lo, hi)])
    p = float((med >= obs).mean() if greater else (med <= obs).mean())
    return obs, float(np.median(med)), p


def matched_null_blocks(block_vals, block_cov, block_sizes, pool_vals, pool_cov,
                        n=10000, seed=7, greater=True):
    """matched_null, but each null point is a median over as many genes as the real block.

    The block version of the test used to compare a median over BLOCK MEDIANS against a
    null of medians over SINGLE GENES. A median over k genes is less dispersed than one
    gene, so the null was wider than the target statistic and the test was conservative.
    Here each null draw rebuilds every block from `size` expression-matched pool genes and
    takes their median, so target and null sit on the same footing.
    """
    rng = np.random.default_rng(seed)
    o = np.argsort(pool_cov)
    pc, pv = np.asarray(pool_cov)[o], np.asarray(pool_vals)[o]
    obs = float(np.median(block_vals))
    idx = np.searchsorted(pc, block_cov)
    lo = np.maximum(0, idx - 25)
    hi = np.minimum(len(pc), idx + 25)
    med = np.empty(n)
    for k in range(n):
        draw = [float(np.median(pv[rng.integers(lo[j], hi[j], size=int(block_sizes[j]))]))
                for j in range(len(block_vals))]
        med[k] = np.median(draw)
    p = float((med >= obs).mean() if greater else (med <= obs).mean())
    return obs, float(np.median(med)), p
A6_NAME = "galETKM_A6"


def _cis_block():
    """Can A6's own libraries read the K3 unit-B promoter, and is that sequence reference?

    The scan's footprint is 0 % over this region because it requires >= 10 reads in all
    SIX libraries and the locus is silent in A5/A8. That is not the same as the sequence
    being unreadable in A6, and the first version of this report conflated the two.
    """
    import re as _re
    import subprocess as _sp
    A6_BAMS = ["data/bam/ALE/SRX8894565.bam", "data/bam/ALE/SRX8894566.bam"]
    if not all(Path(b).exists() for b in A6_BAMS):
        return ("_A6's BAMs are not on this machine, so the coverage check below could not "
                "be re-run; see logs/t12_variants.log._")
    rows = []
    for nm, (a, b) in {"K3 unit B promoter gap": (3_000_996, 3_001_321),
                       "tssB3 (PP_2624)": (3_000_492, 3_000_995)}.items():
        out = _sp.run(["samtools", "mpileup", "-f", "data/reference/genome.fna",
                       "-q", "10", "-Q", "20", "-d", "100000", "--no-output-ends",
                       "-r", f"NC_002947.4:{a}-{b}", *A6_BAMS],
                      capture_output=True, text=True).stdout
        n = 0
        dep = []
        worst = 0.0
        for ln in out.splitlines():
            f = ln.split("\t")
            if len(f) < 9:
                continue
            n += 1
            lo = min(int(f[3]), int(f[6]))
            dep.append(lo)
            for d, bs in ((int(f[3]), f[4]), (int(f[6]), f[7])):
                if d < 10:
                    continue
                t = _re.sub(r"[+-](\d+)(?:[ACGTNacgtn]{0,})", "", bs)
                ref = t.count(".") + t.count(",")
                non = sum(t.upper().count(c) for c in "ACGT") + t.count("*")
                if ref + non:
                    worst = max(worst, non / (ref + non))
        rows.append({"region": nm, "bp": b - a + 1, "bp readable in A6": n,
                     "min depth across the region": min(dep) if dep else 0,
                     "worst non-reference fraction": f"{worst:.3f}"})
    return pd.DataFrame(rows).to_markdown(index=False) + "\n"


def variant_section(per: pd.DataFrame, others: list, gain_tags: list, ann: pd.DataFrame) -> list:
    """Read pipeline/ale_variants.py's output and test the obvious story against this repo.

    The scan found a missense in mvaT. This repository already contains a mvaT KNOCKOUT -
    results/controls/NOTES.md records that the HNS study's turA is PP_1366, mvaT - so the
    hypothesis can be checked rather than told. Everything here is computed, because a
    coincidence this convenient is exactly the kind a write-up smooths over."""
    f = OUT / "ale_variants.tsv"
    if not f.exists() or f.stat().st_size < 100:
        # Return the same shape as the success path. It used to return a bare [], which the
        # caller's two-value unpack turned into a ValueError, caught by a blanket except -
        # so a missing scan silently deleted this whole section while the headline above
        # kept asserting what the scan had found.
        return ([f"_The mutation scan has not been run: {f} is missing or empty. "
                 "Run `/opt/t6ss-venv/bin/python pipeline/ale_variants.py` (it needs the six "
                 "ALE BAMs). Everything about the variants below is therefore absent, not "
                 "negative._", ""], None)
    v = pd.read_csv(f, sep="\t")
    for c in ("gene", "gene_name", "product", "effect"):
        if c in v.columns:
            v[c] = v[c].fillna("").replace("nan", "")
    _SC = _scanned()
    md = ["## The mutation scan, and what this repository already knew about mvaT", "",
          "`pipeline/ale_variants.py` piles up the six galETKM libraries already in "
          "data/bam/ALE/ - it aligns nothing itself - and looks for positions where both "
          "libraries of one lineage carry the same non-reference allele at >= 90 % of their "
          "reads while every library of the other two is >= 95 % reference AND carries that "
          "allele in <= 5 % of its reads. Each lineage is made focal in turn, because 'A6 "
          "carries N differences' means nothing without knowing what a lineage normally "
          "carries.", "",
          f"**It saw {_SC:,} positions - {100 * _SC / 6_181_873:.0f} % of the "
          "chromosome.** Each lineage's two libraries are two sequencing runs of ONE isolate, "
          "so agreement between them rules out a sequencing error, not a mixed culture.", ""]
    fjson = OUT / "ale_scan_footprint.json"
    if fjson.exists():
        fpd = json.loads(fjson.read_text())
        rg = fpd["regions"]
        md += ["**And the missing third is not spread evenly - it sits on exactly the loci "
               "this task is about.** The filter needs ten reads in all six libraries, and "
               "K2/K3 are about a hundredfold off in A5 and A8, so the genes whose switch we "
               "are trying to explain are the ones least visible to the scan "
               f"(`{fjson.as_posix()}`):", "",
               pd.DataFrame([{"region": k,
                              "bp": f"{x['bp']:,}",
                              "scannable bp": f"{x['scannable']:,}",
                              "% scannable": f"{100 * x['fraction']:.1f}"}
                             for k, x in rg.items()]).to_markdown(index=False), "",
               "Read the K3 unit-B promoter gap row before taking anything below as a null "
               "result. **A cis lesion in the promoter T13 located could not have been "
               "detected by this SCAN at all.** Nor could one inside tssB3.", "",
               "But that is a limit of the scan's lineage-specificity filter, not of the "
               "data, and I first wrote it as though it were both. The filter needs >= 10 "
               "reads in all six libraries; A5 and A8 have essentially none there because "
               "the locus is OFF in them. A6's own libraries read it deeply:", "",
               _cis_block(),
               "So the simple version of the cis hypothesis - a fixed point mutation or "
               "small indel in A6's K3 unit-B promoter or in tssB3 - **is excluded by data "
               "already on disk**, not merely undetected. That cuts the other way from how I "
               "first framed it, and it raises what weight the mvaT lead can carry. Two "
               "caveats keep it from being decisive: this is RNA-seq, so it tests only "
               "sequence that is transcribed in A6 (it says nothing about A5 and A8, whose "
               "promoters are silent and therefore unreadable), and a large structural "
               "variant further upstream would still be invisible - though the per-base "
               "minimum depth across every one of the 326 bp argues against an insertion "
               "inside the gap itself.", "",
               "The convergence window, by "
               f"contrast, is {100 * rg['convergence window']['fraction']:.0f} % scannable, "
               "which is why the permutation null below draws from the footprint rather than "
               "from the chromosome. That change is a matter of correctness, not of rescuing "
               "the number: drawing uniformly instead moves the scan statistic by less than "
               "Monte-Carlo noise. Where the footprint matters by about sevenfold is the "
               "naive single-window Poisson this replaced.", ""]
    cnt = v.groupby("focal").size().to_dict()
    ti = {"AG", "GA", "CT", "TC"}
    rows = []
    for fo in sorted(cnt):
        sub = v[v["focal"] == fo]
        sm = sub[sub["ref"].isin(list("ACGT")) & sub["alt"].isin(list("ACGT"))]
        t = int(sm.apply(lambda r: (r["ref"] + r["alt"]) in ti, axis=1).sum())
        # The columns must account for every row, or a frameshift silently disappears from
        # the summary - which is what happened to A5's zapE deletion in the first version.
        rows.append({"focal lineage": fo, "fixed differences": len(sub),
                     "transitions": t, "transversions": len(sm) - t,
                     "indels": len(sub) - len(sm),
                     "protein-changing": int(sub["effect"].astype(str).str.startswith(
                         ("missense", "NONSENSE", "FRAMESHIFT", "in-frame")).sum())})
    md += [pd.DataFrame(rows).to_markdown(index=False), ""]
    md += ["A6's differences, with the protein-level effect computed from the CDS:", "",
           v[v["focal"] == "A6"][["pos", "ref", "alt", "gene", "gene_name", "effect",
                                  "product"]].to_markdown(index=False), ""]

    # The control nobody designed: do the lineages converge on the same locus? If the scan
    # were returning noise it would be scattered, and it is not.
    w = v[(v["pos"] > 1_150_000) & (v["pos"] < 1_170_000)]
    exp = len(v) * 20_000 / 6_181_873
    # The window was found, not predicted, so the Poisson tail on it is not a p-value.
    # Permute instead - and permute over the SCANNABLE footprint, not the chromosome: a
    # variant cannot be called where the filter rejected every position, and the convergence
    # window is far better covered than the genome average, so a uniform null would put mass
    # where detection is impossible and make the clustering look stronger than it is.
    GEN, WIN, NPERM = 6_181_873, 20_000, 200_000
    rng = np.random.default_rng(2026)
    cnt = v.groupby("focal").size().to_dict()
    fpath = OUT / "ale_scan_footprint.json"
    fp = json.loads(fpath.read_text()) if fpath.exists() else None
    if fp:
        bs = fp["bin_size"]
        keys = np.array(sorted(int(k) for k in fp["bins"]))
        wts = np.array([fp["bins"][str(k)] for k in keys], dtype=float)
        wts /= wts.sum()

        def _draw(n):
            b = rng.choice(keys, size=n, p=wts)
            return b * bs + rng.integers(0, bs, n)
    else:
        def _draw(n):
            return rng.integers(0, GEN, n)

    def _max_in_window(pos):
        q = np.sort(pos)
        return int((np.searchsorted(q, q + WIN, "left") - np.arange(len(q))).max())

    n1 = sum(_max_in_window(_draw(len(v))) >= len(w) for _ in range(NPERM))
    pv1 = max(n1, 1) / NPERM if n1 else 1.0 / NPERM

    def _all_three(by):
        starts = np.concatenate(list(by.values()))
        return any(all(((q >= s) & (q < s + WIN)).any() for q in by.values())
                   for s in starts)

    n3 = sum(_all_three({k: _draw(c) for k, c in cnt.items()})
             for _ in range(NPERM))
    pv3 = n3 / NPERM
    md += ["### The scan works, and the evidence is not the T6SS", "",
           f"Of the {len(v)} differences across all three lineages, **{len(w)} fall within "
           "5.5 kb of each other** and **all three lineages are in them**. They sit in "
           "PP_1015, PP_1017, PP_1019 and the PP_1019/PP_1020 gap - all inside "
           "**PP_1015-PP_1019** (1,157,868-1,163,576, all plus strand, gaps of 133, -8, 3 and "
           "40 bp), a carbohydrate ABC transporter and porin. The band they were counted in "
           "is wider, 1,150,000-1,170,000, and holds *edd*, *gltR*, *zwf*, *pgl* and - "
           "convergent with PP_1020 on the minus strand - the regulator **HexR**: the sugar "
           "uptake and central carbon catabolism neighbourhood, which is where lineages "
           "selected on sugars would be expected to adapt. The 20 kb band, not the 5.5 kb the "
           "variants occupy, is what the test below prices, so the p-value is the "
           "conservative one:",
           "", w[["focal", "pos", "gene", "effect", "product"]].to_markdown(index=False), "",
           f"Spread uniformly over the 6.18 Mb chromosome, {exp:.2f} variants would be "
           f"expected there. A Poisson tail on that number gives "
           f"p = {_st.poisson.sf(len(w) - 1, exp):.0e}, and **that number is wrong**: the "
           "window was chosen after seeing where the variants fell, so it prices a single "
           "pre-specified window and this one was searched for. Permuting the positions and "
           "asking how often ANY 20 kb window collects five "
           f"gives a fairer figure, **p = {pv1:.0e}** ({n1} of {NPERM:,} permutations). The "
           "draws come from the scannable footprint, not the whole chromosome: a variant "
           "cannot be called where every position failed the depth filter, and this window is "
           "99 % covered against 65 % genome-wide, so a uniform null would put mass where "
           "detection is impossible and flatter the clustering. "
           "Asking the biological question instead - how often all three lineages land in one "
           f"window - gives **p = {pv3:.3f}** ({n3} of {NPERM:,}). The convergence is real at "
           "both, but far less extreme than the uncorrected tail suggests. These "
           "lineages "
           "were evolved on sugars - galETKM on galactose, xylD on xylose - so independent "
           "mutations in a sugar-uptake operon, one of them a nonsense codon, are what "
           "adaptive convergence looks like. That is the strongest evidence that this scan "
           "returns real mutations rather than mapping artefacts, and it arrived as a "
           "by-product rather than by design.", ""]
    n6 = int((v["focal"] == "A6").sum())
    sis = [int((v["focal"] == x).sum()) for x in ("A5", "A8")]
    lam = float(np.mean(sis))
    md += ["### Is A6 a mutator? Not on this evidence", "",
           f"A6 carries {n6} fixed differences against {sis[0]} and {sis[1]} in its sisters, "
           "and one of A6's is a missense in **mutS**, the mismatch-repair protein - which "
           "would be a tidy explanation for carrying more. It does not reach significance "
           "on a test that is specified correctly.", "",
           f"I first wrote Poisson P(X >= {n6} | lambda = {lam:.1f}) = "
           f"{_st.poisson.sf(n6 - 1, lam):.3f}. That treats lambda, estimated from two "
           "sisters, as a known constant, which throws away all the uncertainty in the null "
           "and makes the p-value anti-conservative. It has a tell: correcting the "
           "double-counted deletion made the data cleaner and the p-value *smaller* "
           f"({_st.poisson.sf(n6 - 1, 5.0):.3f} to {_st.poisson.sf(n6 - 1, lam):.3f}), which "
           "is not how a sound test behaves. Conditioning on the "
           f"{n6 + sis[0] + sis[1]} differences the scan actually found and asking whether "
           "A6's share beats a third - the exact test here - gives "
           f"binomial({n6 + sis[0] + sis[1]}, 1/3), "
           f"**P(X >= {n6}) = {_st.binom.sf(n6 - 1, n6 + sis[0] + sis[1], 1 / 3):.3f}**. "
           "Not significant, and that is before charging for having picked the test after "
           "seeing the number.", "",
           "A5 carries a frameshift and a nonsense codon of its own, so a handful of fixed "
           "changes is simply what these lineages do. If anyone ever sequences these isolates "
           "the mutS allele is worth a look; nothing here establishes a mutator phenotype.",
           "",
           "It matters for how much weight the next finding can carry. If a lineage normally "
           f"fixes about {lam:.1f} differences, then one of A6's {n6} landing in an "
           "interesting gene is not by itself surprising - which is the right prior to hold "
           "while reading what follows.", ""]

    mv = v[(v["focal"] == "A6") & (v["gene"] == MVAT)]
    if len(mv):
        eff = str(mv["effect"].iloc[0])
        md += ["### The one that matters, and the experiment I first read backwards", "",
               f"**mvaT (PP_1366) carries a {eff} in A6 and in neither sister.** MvaT is an "
               "H-NS-family nucleoid protein - the GFF calls it "
               "'histone-like nucleoid-structuring protein MvaT' - and proteins of that family "
               "silence horizontally acquired, AT-rich DNA. K2 and K3 are exactly that kind of "
               "locus. The residue is 99 of 125; no domain assignment was retrieved (InterPro "
               "and the EBI Proteins API return nothing for this accession), so whether it "
               "falls in the DNA-binding region is NOT established here.", "",
               "Three things in this repository bear on it, and they do not agree.", ""]
        # 1. the knockout
        h2 = pd.read_csv("results/controls/de/de_H2_s0.tsv", sep="\t")
        h2["old"] = h2["old_locus_tag"].astype(str)
        ub = h2[h2["old"].isin(K3_UNIT_B)].dropna(subset=["log2FoldChange"])
        t3 = h2[h2["old"] == K3_B]
        # Is the knockout a clean test? KT2440 has four other MvaT/MvaU-family proteins.
        fam_rows = []
        for fh in ("H2", "H1"):
            dF = pd.read_csv(f"results/controls/de/de_{fh}_s0.tsv", sep="\t")
            dF["old"] = dF["old_locus_tag"].astype(str)
            for t in MVAT_FAMILY:
                r = dF[dF["old"] == t]
                if len(r):
                    fam_rows.append({"contrast": fh, "gene": t + (" (mvaT/turA)" if t == MVAT
                                                                  else ""),
                                     "baseMean": round(float(r["baseMean"].iloc[0])),
                                     "log2FC": round(float(r["log2FoldChange"].iloc[0]), 2),
                                     "padj": f"{float(r['padj'].iloc[0]):.0e}"})
        famdf = pd.DataFrame(fam_rows)
        lvF = {t: per.loc[t] for t in MVAT_FAMILY if t in per.index}

        # THE CONTRAST I FIRST USED WAS THE ONE THAT COULD NOT SEE THE ANSWER.
        # H1 and H2 are both single-variable turA contrasts - H1 has the plasmid in BOTH arms,
        # so it cancels exactly as the absence of one does in H2. I called H2 "the clean
        # deletion" and drew a negative from it, without checking that H2's libraries sit
        # BELOW this repository's own K3-unit-B antisense ceiling, i.e. cannot measure sense
        # transcription of this unit at all, and that its error bars admit a three-fold rise.
        cst = {}
        for fh in ("H1", "H2"):
            dH = pd.read_csv(f"results/controls/de/de_{fh}_s0.tsv", sep="\t")
            dH["old"] = dH["old_locus_tag"].astype(str)
            uH = dH[dH["old"].isin(K3_UNIT_B)].dropna(subset=["log2FoldChange"])
            tH = dH[dH["old"] == K3_B].iloc[0]
            cst[fh] = dict(med=float(uH["log2FoldChange"].median()),
                           sig=int((uH["padj"] < 0.05).sum()), n=len(uH),
                           bm=float(uH["baseMean"].median()),
                           se=float(uH["lfcSE"].median()),
                           t=float(tH["log2FoldChange"]), tse=float(tH["lfcSE"]),
                           tp=float(tH["padj"]))
        dM = pd.read_csv("results/controls/de/de_HNS_protein_turA_main.tsv", sep="\t")
        dM["old"] = dM["old_locus_tag"].astype(str)
        uM = dM[dM["old"].isin(K3_UNIT_B)].dropna(subset=["log2FoldChange"])
        tM = dM[dM["old"] == K3_B].iloc[0]
        cs = pd.read_csv("results/controls/ceiling/per_sample.tsv", sep="\t")
        SET = "K3 unit B (PP_2610-2624)"
        # Two ceilings, because "the ceiling" is ambiguous and the stricter one weakens
        # this argument at one arm: the 95th percentile of the 77 stranded libraries, and
        # the outright maximum (the column results/controls/ceiling/per_set.tsv calls
        # antisense_ceiling). Both are reported rather than the flattering one.
        ceil = float(cs[(cs["set"] == SET) & (cs["stranded"])]["level_antisense"]
                     .quantile(0.95))
        ceil_max = float(cs[(cs["set"] == SET) & (cs["stranded"])]["level_antisense"].max())
        hc = cs[(cs["set"] == SET) & (cs["study"] == "HNS_protein")]
        arm = {g: sorted(round(x / ceil, 2) for x in d_["level_all"])
               for g, d_ in hc.groupby("group")}
        armx = {g: sorted(round(x / ceil_max, 2) for x in d_["level_all"])
                for g, d_ in hc.groupby("group")}

        from scipy.stats import binom as _binom, mannwhitneyu as _mwu0
        _K1 = [f"PP_{n}" for n in range(3088, 3111)]

        def _crow(label, stem):
            """One contrast, with the two controls the first version of this lacked:
            the background rate of up-significant genes in unit B's own baseMean band,
            and K1, the functional T6SS cluster A6 does NOT switch on."""
            d = pd.read_csv(f"results/controls/de/de_{stem}.tsv", sep="\t")
            d["old"] = d["old_locus_tag"].astype(str)
            d = d.dropna(subset=["log2FoldChange", "padj"])
            u = d[d["old"].isin(K3_UNIT_B)]
            k = d[d["old"].isin(_K1)]
            band = d[(d["baseMean"] >= u["baseMean"].min())
                     & (d["baseMean"] <= u["baseMean"].max())]
            bg = float(((band["padj"] < 0.05) & (band["log2FoldChange"] > 0)).mean())
            sig = int((u["padj"] < 0.05).sum())
            t = d[d["old"] == K3_B]
            t = t.iloc[0] if len(t) else None
            return {"contrast": label,
                    "unit B median log2FC": round(float(u["log2FoldChange"].median()), 3),
                    "significant": f"{sig}/{len(u)}",
                    "sig vs background": f"{100 * bg:.0f}% bg, p="
                                         f"{_binom.sf(sig - 1, len(u), bg):.3f}",
                    "vs K1": f"{float(k['log2FoldChange'].median()):+.2f}, p="
                             f"{_mwu0(u['log2FoldChange'], k['log2FoldChange'], alternative='greater')[1]:.4f}",
                    "tssB3": ("n/a" if t is None else
                              f"{float(t['log2FoldChange']):+.2f} +/- {float(t['lfcSE']):.2f}"),
                    "tssB3 padj": "n/a" if t is None else f"{float(t['padj']):.4f}"}

        # Like for like: the HNS study is unstranded, so A6's fold must be quoted on the
        # all-reads matrix too, not on the sense one.
        def _a6fold(call):
            o = study_levels(DISCOVERY_STUDY, call)
            q = o[0] if isinstance(o, tuple) else o
            sm_ = pd.read_csv(f"results/{DISCOVERY_STUDY}/samples.tsv", sep="\t")
            gmap = dict(zip(sm_["sample"], sm_["group"]))
            q = q.T.groupby([gmap[c] for c in q.columns]).mean().T
            u = q.loc[[t for t in K3_UNIT_B if t in q.index]]
            oth = [c for c in q.columns if c != A6_NAME]
            return float(u[A6_NAME].mean()
                         / max(float(u[oth].mean(axis=0).median()), 1e-9))
        _A6_SENSE, _A6_ALL = _a6fold("2"), _a6fold("0")

        md += ["**1. For, in fact - and I had this backwards.** "
               "The HNS study's `turA` IS this gene: results/controls/NOTES.md records turA as "
               "PP_1366, mvaT, and the counts confirm it - 468 to 631 CPM in the four "
               "wild-type libraries against 0.22 to 9.01 in the four deletion libraries. So "
               "this project already contains a mvaT knockout, and it has four arms, not two.",
               "",
               "I drew a negative from H2 and called it decisive. That was wrong twice over. "
               "H1 is equally a single-variable turA contrast - the plasmid is present in BOTH "
               "its arms, so it cancels exactly as its absence does in H2 - and in H1 the "
               "deletion raises K3 unit B:", "",
               pd.DataFrame([_crow("H1  turA deleted, pCAR1 in both arms", "H1_s0"),
                             _crow("H2  turA deleted, no plasmid", "H2_s0"),
                             _crow("turA main effect, all 8 libraries",
                                   "HNS_protein_turA_main"),
                             _crow("turA x plasmid interaction",
                                   "HNS_protein_turA_x_plasmid"),
                             _crow("plasmid main effect (turA intact)",
                                   "HNS_protein_plasmid_main"),
                             ]).to_markdown(index=False), "",
               "Two columns there are controls the first version of this section did not "
               "have, and they change how the rows read. **`sig vs background`** prices "
               "`significant` against the rate of up-significant genes in unit B's own "
               "baseMean band in that same contrast - H1 is a loud contrast, where 43 % of "
               "the genome moves, so 9 of 15 has to beat 23 %, not zero. **`vs K1`** is this "
               "file's own internal control for T6SS-wide drift: K1 is the functional cluster "
               "that A6 does not switch on.", "",
               "They split the rows. H1 passes both - 9/15 against a 23 % background is "
               "p = 0.002, and unit B rises above K1 at p = 0.0004. The turA main effect "
               "passes neither: 3/15 is exactly its background, and its unit B is "
               "indistinguishable from K1 (p = 0.67), so I should not have called it one of "
               "'the analyses that can see it' - its tssB3 result is a single-gene finding, "
               "not a unit-level one. And the plasmid's own effect passes both more strongly "
               "than turA does.", "",
               "The interaction row is the one this section previously left out altogether, "
               "though the file has been on disk since T10. It is the contrast that would say "
               "whether turA's effect needs the plasmid - which matters, because A6 carries "
               "no plasmid. Its point estimate puts most of the turA effect inside the "
               "plasmid-bearing background, but at padj 0.58 with a 95 % interval from -0.57 "
               "to +1.54 it settles nothing. **Plasmid-dependence is neither demonstrated nor "
               "excluded, and the inference from this knockout to A6 rests on it not being "
               "the case.**", "",
               "**Deleting mvaT raises K3 unit B, and H1 is the one contrast that shows it "
               "while passing both controls.** H2's silence is not a result either:", "",
               f"- H2's unit-B genes sit at baseMean {cst['H2']['bm']:.0f} against "
               f"{cst['H1']['bm']:.0f} in H1, with median lfcSE {cst['H2']['se']:.2f} against "
               f"{cst['H1']['se']:.2f}. Its tssB3 estimate is {cst['H2']['t']:+.2f} +/- "
               f"{cst['H2']['tse']:.2f}, a 95 % interval of "
               f"{2 ** (cst['H2']['t'] - 1.96 * cst['H2']['tse']):.2f}x to "
               f"{2 ** (cst['H2']['t'] + 1.96 * cst['H2']['tse']):.2f}x. It cannot exclude a "
               "three-fold rise, so 0 of 15 is this contrast's detection limit, not an "
               "absence.",
               f"- Worse, the HNS study is unstranded, and by this repository's own K3 unit B "
               f"antisense ceiling - {ceil:.4f}, the 95th percentile of 77 stranded "
               f"libraries, or {ceil_max:.4f} at the outright maximum "
               "(results/controls/ceiling/) - **both H2 arms sit below it on either "
               f"measure**: turA_noplasmid at {arm['turA_noplasmid']} and WT_noplasmid at "
               f"{arm['WT_noplasmid']} times the 95th percentile, "
               f"{armx['turA_noplasmid']} and {armx['WT_noplasmid']} times the maximum. "
               "Antisense alone accounts for everything H2 measures on this unit. H1's arms "
               f"clear it: WT_pCAR1 at {arm['WT_pCAR1']} and turA_pCAR1 at "
               f"{arm['turA_pCAR1']}. Against the strict maximum that weakens at one arm - "
               f"WT_pCAR1 {armx['WT_pCAR1']}, so its second library sits a hair below - while "
               f"the arm the argument turns on, turA_pCAR1, is {armx['turA_pCAR1']} and clears "
               "either ceiling comfortably. The contrast I used "
               "for a negative is the one in which the signal is not measurable; the contrast "
               "I ignored is the one where it is - and there the deletion roughly doubles it.",
               "",
               "Two things still stand against reading this as the answer, though the first "
               "is smaller than I first made it. The effect is a fraction of A6's - but the "
               "comparison has to be like for like, and my first version was not. **A6's "
               f"{_A6_SENSE:.0f}x is a SENSE-only ratio (fc_s2); the HNS study is unstranded, "
               "so the knockout's ~2x is an all-reads number.** Putting A6 on the same "
               f"footing, all reads, gives **{_A6_ALL:.1f}x**, not {_A6_SENSE:.0f}x. The gap "
               "is real but it is about threefold, not thirteenfold. (Either statistic is "
               "A6's mean over the unit's genes against the median of the six sister "
               "lineages' means. This is the same sense/antisense confusion the paragraph "
               "above uses to disqualify H2, and I walked into it one paragraph later.) "
               "And the plasmid's own main effect on this unit is larger than turA's "
               f"({float(pd.read_csv('results/controls/de/de_HNS_protein_plasmid_main.tsv', sep=chr(9)).assign(old=lambda x: x['old_locus_tag'].astype(str)).pipe(lambda x: x[x['old'].isin(K3_UNIT_B)])['log2FoldChange'].median()):+.2f} "
               f"against {float(uM['log2FoldChange'].median()):+.2f}), so mvaT is not the only "
               "thing in that experiment moving K3. But the knockout no longer argues against "
               "the A6 allele. It argues for it - weakly, from one of the five contrasts, "
               "and at a magnitude a few times short of A6's rather than an order of "
               "magnitude short.", "",
               "And KT2440 carries five MvaT/MvaU-family nucleoid proteins, not one "
               "(PP_0017, PP_1366/mvaT, PP_2947, PP_3693, PP_3765, by CDS product in the "
               "annotation). When turA is deleted the others surge:", "",
               famdf.to_markdown(index=False), "",
               "Three paralogues rise 3.3 to 5.9-fold in H2, at padj 3e-13, 2e-15 and 1e-05, "
               "and all three rise again in H1. So even H1 measures 'one silencer gone, three "
               "others surging', which is a floor on what losing MvaT-family silencing does, "
               "not a measure of it. A6's own family levels - "
               + ", ".join(f"{t} {lvF[t][A6_NAME] / max(lvF[t][others].median(), 1e-9):.2f}x"
                           for t in MVAT_FAMILY if t in lvF) +
               " - show nothing like that compensation, which is what a missense that is "
               "still transcribed, and still able to join a complex, would look like. That "
               "last step is a hypothesis, not a result.", ""]

        # the same test against an expression-matched null, which is what it needs
        mrows = []
        for lab, fh, gr in [("H2  mvaT deleted, no plasmid", "H2", True),
                            ("H3  pCAR1 alone, mvaT intact", "H3", True)]:
            d2 = pd.read_csv(f"results/controls/de/de_{fh}_s0.tsv", sep="\t")
            d2["old"] = d2["old_locus_tag"].astype(str)
            d2 = d2.dropna(subset=["log2FoldChange", "baseMean"]).drop_duplicates("old")
            gm = d2[d2["old"].isin(gain_tags)]
            om = d2[~d2["old"].isin(gain_tags)]
            obs, nul, pv = matched_null(gm["log2FoldChange"].values,
                                        np.log10(gm["baseMean"].values + 1),
                                        om["log2FoldChange"].values,
                                        np.log10(om["baseMean"].values + 1), greater=gr)
            mrows.append({"contrast": lab, "observed median": round(obs, 3),
                          "expression-matched null": round(nul, 3),
                          "p (matched)": round(pv, 4),
                          "survives": "no" if pv >= 0.05 else "yes"})
        # 46 genes, but 18 transcription units: operon members share one transcript, so
        # treating them as independent observations overstates the evidence either way.
        # one value per transcription unit, since operon members are not independent
        from scipy.stats import mannwhitneyu as _mwu

        # Computed here, on the same filter as the tables below, because these four were
        # frozen prose: two were from a looser filter and two were H3's numbers leaking out
        # of a loop into a sentence about H2.
        _h2 = pd.read_csv("results/controls/de/de_H2_s0.tsv", sep="\t")
        _h2["old"] = _h2["old_locus_tag"].astype(str)
        _h2 = _h2.dropna(subset=["log2FoldChange", "baseMean"]).drop_duplicates("old")
        _h2g = _h2[_h2["old"].isin(gain_tags)]
        _h2o = _h2[~_h2["old"].isin(gain_tags)]
        _h2obs = float(_h2g["log2FoldChange"].median())
        _h2oth = float(_h2o["log2FoldChange"].median())
        _h2p = float(_mwu(_h2g["log2FoldChange"], _h2o["log2FoldChange"],
                          alternative="greater")[1])
        _h2gm = float(_h2g["baseMean"].median())
        _h2om = float(_h2o["baseMean"].median())

        _strand = {t: r.get("strand") for t, r in ann[~ann.index.duplicated()]
                   .to_dict("index").items()}

        def _blocks(tags, gap):
            """Group gained genes into transcription units.

            Locus-tag adjacency alone is not enough: two genes read off opposite
            strands do not share a transcript, however close they are. Without the
            strand test the gap<=2 grouping fused PP_2620-PP_2624 (minus, K3 unit B)
            with PP_2626 (plus, K3 unit A) - precisely the divergent pair across the
            326 bp K3 gap - and PP_0033-PP_0035 with PP_0037.
            """
            ns = sorted(int(t[3:]) for t in tags
                        if t.startswith("PP_") and t[3:].isdigit())
            out = [[ns[0]]]
            for n in ns[1:]:
                same = (_strand.get(f"PP_{n:04d}")
                        == _strand.get(f"PP_{out[-1][-1]:04d}") is not None)
                if n - out[-1][-1] <= gap and same:
                    out[-1].append(n)
                else:
                    out.append([n])
            return out
        brows = []
        for lab, fh in [("H1  turA deleted, pCAR1 both arms", "H1"),
                        ("H2  turA deleted, no plasmid", "H2"),
                        ("H3  pCAR1 alone, turA intact", "H3")]:
            d3 = pd.read_csv(f"results/controls/de/de_{fh}_s0.tsv", sep="\t")
            d3["old"] = d3["old_locus_tag"].astype(str)
            d3 = d3.dropna(subset=["log2FoldChange", "baseMean"]).drop_duplicates("old")
            lk = dict(zip(d3["old"], d3["log2FoldChange"]))
            bk = dict(zip(d3["old"], d3["baseMean"]))
            og = d3[~d3["old"].isin(gain_tags)]
            row = {"contrast": lab}
            # Both plausible block thresholds, because the choice moves H2 across 0.05 and
            # picking the one that suits the argument would be exactly the error above.
            for gp, tag in ((1, "adjacent"), (2, "gap<=2")):
                mem = _blocks(gain_tags, gp)
                bl = [np.median([lk[f"PP_{n:04d}"] for n in m if f"PP_{n:04d}" in lk])
                      for m in mem if any(f"PP_{n:04d}" in lk for n in m)]
                bb = [np.median([bk[f"PP_{n:04d}"] for n in m if f"PP_{n:04d}" in lk])
                      for m in mem if any(f"PP_{n:04d}" in lk for n in m)]
                bs = [sum(1 for n in m if f"PP_{n:04d}" in lk)
                      for m in mem if any(f"PP_{n:04d}" in lk for n in m)]
                _, _, pm = matched_null_blocks(
                    np.array(bl), np.log10(np.array(bb) + 1), np.array(bs),
                    og["log2FoldChange"].values,
                    np.log10(og["baseMean"].values + 1), greater=True)
                row[f"blocks ({tag})"] = len(bl)
                row[f"p blocks only ({tag})"] = round(
                    float(_mwu(bl, og["log2FoldChange"].values, alternative="greater")[1]), 4)
                row[f"p blocks + matched ({tag})"] = round(float(pm), 4)
            brows.append(row)

        def _bp(fh, which, idx):
            """One p-value out of the table above, so the prose cannot drift from it."""
            tag = ("adjacent", "gap<=2")[idx]
            col = f"p blocks only ({tag})" if which == "only" else f"p blocks + matched ({tag})"
            return float(next(r[col] for r in brows if r["contrast"].startswith(fh)))
        md += ["**2. Not evidence, once the selection bias is removed.** A6's 46 gained genes "
               f"do move up when mvaT is deleted - median log2FC {_h2obs:+.3f} against "
               f"{_h2oth:+.3f} for every other gene, Mann-Whitney p = {_h2p:.3f}. That "
               "comparison is the wrong one. "
               "The set was selected for being OFF in six lineages, which is a selection on "
               "low expression, and it is being compared with genes expressed far higher "
               f"(median baseMean {_h2gm:.0f} against "
               f"{_h2om:.0f}). Replacing each gained gene with a non-gained "
               "gene of similar coverage, 10,000 times, prices that bias:", "",
               pd.DataFrame(mrows).to_markdown(index=False), "",
               f"The {len(gain_tags)} genes are also not {len(gain_tags)} independent "
               f"observations: they form {len(_blocks(gain_tags, 1))} runs of adjacent genes "
               f"({len(_blocks(gain_tags, 2))} allowing a one-gene gap), and operon members "
               "share a transcript. Collapsing each run to one value, with and without the "
               "expression matching, and at both thresholds so the choice cannot be made to "
               "suit the argument:", "", pd.DataFrame(brows).to_markdown(index=False), "",
               f"**The run-collapse alone does not kill H2** - it holds at p = "
               f"{_bp('H2','only',0):.3f} and {_bp('H2','only',1):.3f} at the two thresholds "
               "- so the non-independence is not what sinks it. Nor, it turns out, does the "
               "expression matching sink it cleanly. Under both controls H1 "
               f"({_bp('H1','matched',0):.4f} and {_bp('H1','matched',1):.4f}) and H3 "
               f"({_bp('H3','matched',0):.4f} and {_bp('H3','matched',1):.4f}) survive at "
               f"either threshold, but **H2 straddles 0.05**: {_bp('H2','matched',0):.3f} "
               f"grouping only adjacent genes, {_bp('H2','matched',1):.4f} allowing a "
               "one-gene gap. Nothing in the biology picks between those two groupings, so "
               "the honest reading is that this test does not resolve H2 either way.", "",
               "I have now been wrong about this row twice in opposite directions, so it is "
               "worth saying what moved it. First I called it decisive evidence against; then "
               "I said the expression matching retired it, quoting 0.16 to 0.21. Those "
               "figures came from a null whose draws were single genes while the target was "
               "a median over blocks - a median over k genes varies less than one gene, so "
               "the null was too wide and the test too conservative. Rebuilding each null "
               "block from as many expression-matched genes as the real one holds gives the "
               "numbers above. The direction of that correction was predictable; its size "
               "was not, and it is what moves the looser threshold under 0.05.", "",
               "**The mvaT deletion effect is not established here either way.** The "
               "plasmid effect is, "
               "comfortably - and the plasmid is not mvaT. T10 reached the same place from the "
               "other direction and its wording stands: fitted as the 2x2 it is, the plasmid "
               "dominates.", ""]
        # 3. mvaT's own level, and the AT-richness of the gained set
        lv = per.loc[MVAT]
        fc_all = np.log2((per[A6_NAME] + 0.01) / (per[others].median(axis=1) + 0.01))
        fc_all = fc_all.replace([np.inf, -np.inf], np.nan).dropna()
        fm = float(fc_all.loc[MVAT])
        _l1 = pd.read_csv("results/controls/de/de_L1_sense.tsv", sep="\t")
        _l5 = pd.read_csv("results/controls/de/de_L5_sense.tsv", sep="\t")
        _r1 = _l1[_l1["old_locus_tag"].astype(str) == MVAT].iloc[0]
        _r5 = _l5[_l5["old_locus_tag"].astype(str) == MVAT].iloc[0]
        _L1M, _L1P, _L1B = (float(_r1["log2FoldChange"]), float(_r1["padj"]),
                            float(_r1["baseMean"]))
        _L5M, _L5P = float(_r5["log2FoldChange"]), float(_r5["padj"])
        md += ["**3. For, very weakly.** mvaT's own transcript is "
               f"{lv[A6_NAME]:.0f} in A6 against {lv[others].min():.0f} to "
               f"{lv[others].max():.0f} in the six other lineages - about "
               f"{lv[A6_NAME] / lv[others].median():.1f} times up. The contrast that was "
               "actually fitted says the same with a p-value: in L1 mvaT is "
               f"{_L1M:+.3f} log2 at padj {_L1P:.0e} on baseMean {_L1B:,.0f}, while the "
               f"sister placebo L5 gives {_L5M:+.3f} at padj {_L5P:.2f}. H-NS-family proteins "
               "repress their own promoters, so a non-functional allele being over-"
               "transcribed is the expected shape. But A6 is a lineage in which a great deal "
               f"moves: {fm:+.2f} log2 puts mvaT at the "
               f"{_ordinal(int(round(100 * (fc_all < fm).mean())))} percentile, with "
               f"{int((fc_all.abs() > abs(fm)).sum()):,} genes "
               f"({100 * (fc_all.abs() > abs(fm)).mean():.0f} %) shifting further. That is an "
               "ordinary shift in this lineage, not a flag. And a transcript level cannot "
               "tell a broken protein from a regulated one.", ""]
    # the AT-richness test, which is what an H-NS-family target set should look like
    try:
        import pysam as _ps
        fa = _ps.FastaFile("data/reference/genome.fna")
        def _gc(t):
            if t not in ann.index:
                return np.nan
            r = ann.loc[t]
            x = fa.fetch("NC_002947.4", int(r["start"]) - 1, int(r["end"])).upper()
            return (x.count("G") + x.count("C")) / max(len(x), 1)
        allgc = pd.Series({t: _gc(t) for t in ann.index}).dropna()
        gg = allgc.reindex([t for t in gain_tags if t in allgc.index]).dropna()
        u = _st.mannwhitneyu(gg, allgc, alternative="less")
        # the same selection bias applies here, so match on expression again
        dd = pd.read_csv("results/controls/de/de_H2_s0.tsv", sep="\t")
        dd["old"] = dd["old_locus_tag"].astype(str)
        dd = dd.dropna(subset=["baseMean"]).drop_duplicates("old")
        dd = dd[dd["old"].isin(allgc.index)]
        dd["gc"] = dd["old"].map(allgc)
        dd["lb"] = np.log10(dd["baseMean"] + 1)
        gq = dd[dd["old"].isin(gain_tags)]
        oq = dd[~dd["old"].isin(gain_tags)]
        gobs, gnul, gp = matched_null(gq["gc"].values, gq["lb"].values,
                                      oq["gc"].values, oq["lb"].values,
                                      seed=11, greater=False)
        rho = float(dd["lb"].corr(dd["gc"], method="spearman"))
        md += ["**4. For, and this one holds up.** H-NS-family silencers bind AT-rich DNA, so "
               "their targets should be AT-rich. A6's gained genes are: median GC "
               f"{100 * gg.median():.1f} % against {100 * allgc.median():.1f} % for all "
               f"{len(allgc):,} genes (Mann-Whitney p = {u.pvalue:.1e}), and "
               f"{100 * (gg < 0.55).mean():.0f} % of them sit below 55 % GC against "
               f"{100 * (allgc < 0.55).mean():.1f} % genome-wide. Low-expressed genes could be "
               "AT-rich by themselves, which would produce this for free - they are not: "
               f"expression and GC correlate at Spearman {rho:+.3f} in this genome. Matching "
               "on coverage from an independent dataset and redrawing 10,000 times, the "
               f"matched null sits at {100 * gnul:.1f} % against the observed "
               f"{100 * gobs:.1f} %, **p = {gp:.4f}**. For scale, K3 and K2 themselves sit "
               "near 60.4 % and K1 - the functional, presumably ancestral system - sits at the "
               "genome average. The effect is real and small, and it is the one piece of "
               "positive evidence here that survives its own control. Note what it does and "
               "does not say: A6's new genes are the kind of DNA an H-NS-family protein "
               "silences. It does not name mvaT, and KT2440 has other H-NS-family proteins - "
               "turB among them, in this repository's own HNS study.", ""]
    except Exception as exc:                                   # pragma: no cover
        md += [f"_(AT-richness test not run: {exc})_", ""]
    return md, v


def _ordinal(n: int) -> str:
    return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"


def top_table(w: pd.DataFrame) -> str:
    return w.to_markdown(index=False)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ann = gff_genes()

    # ---------- DISCOVERY: the seven ALE lineages
    lv, raw = study_levels(DISCOVERY_STUDY, "2")
    g = groups_of(DISCOVERY_STUDY).reindex(lv.columns)
    per = lv.T.groupby(g.values).mean().T
    per_raw = raw.T.groupby(g.values).sum().T
    order = [c for c in ["galETKM_A5", "galETKM_A6", "galETKM_A8",
                         "xylD_A1", "xylD_A2", "xylD_A3", "xylD_A4"] if c in per.columns]
    per, per_raw = per[order], per_raw[order]
    A6 = "galETKM_A6"
    others = [c for c in order if c != A6]

    sets = {"algU operon (PP_1427-1430)": ALGU_OP, "alginate (PP_1277-1288)": ALGINATE,
            "K3 unit B": K3_UNIT_B, "K3 unit A": K3_UNIT_A, "K2 unit B": K2_UNIT_B, "K1": K1,
            "tssB3 (PP_2624)": [K3_B], "tssB2 (PP_4074)": [K2_B]}
    rows = []
    for nm, s in sets.items():
        ix = [x for x in s if x in per.index]
        r = per.loc[ix].mean().round(3).to_dict()
        r["set"] = nm
        r["A6 / median(others)"] = round(per.loc[ix].mean()[A6]
                                         / max(per.loc[ix].mean()[others].median(), 1e-4), 1)
        rows.append(r)
    ale = pd.DataFrame(rows).set_index("set")[order + ["A6 / median(others)"]]
    ale.to_csv(OUT / "ale_lineages.tsv", sep="\t")

    # the unbiased version of the discovery: what is on in A6 and in none of the others?
    med_o = per[others].median(axis=1)
    max_o = per[others].max(axis=1)
    gain = per[(max_o <= 0.10) & (per[A6] >= 0.30)].copy()
    gain["A6"] = per[A6]
    gain["max_others"] = max_o.reindex(gain.index)
    gain["raw_A6"] = per_raw[A6].reindex(gain.index).astype(int)
    gain["product"] = [ann["product"].get(t, "")[:58] for t in gain.index]
    gain = gain[["A6", "max_others", "raw_A6", "product"]].sort_values("A6", ascending=False)
    gain.to_csv(OUT / "a6_gain.tsv", sep="\t")

    # Summarised rather than hand-written: the prose used to say the list held one block of
    # five alginate genes and that the operon had nine, when the list holds nine and the
    # operon twelve.
    _oth = [c for c in per.columns if c != A6]
    _fold = {t: float(per.loc[t, A6]) / max(float(per.loc[t, _oth].median()), 1e-9)
             for t in ALGINATE + ["PP_1289"] if t in per.index}
    _inl = sorted(int(t[3:]) for t in gain.index if t in ALGINATE)
    _runs, _cur = [], [_inl[0]] if _inl else []
    for n in _inl[1:]:
        if n == _cur[-1] + 1:
            _cur.append(n)
        else:
            _runs.append(_cur)
            _cur = [n]
    if _cur:
        _runs.append(_cur)
    _best = max(_runs, key=len) if _runs else []
    _av = [_fold[t] for t in ALGINATE if t in _fold]
    _alg = {"in_list": len(_inl),
            "run": (f"PP_{_best[0]:04d}-PP_{_best[-1]:04d}" if len(_best) > 1
                    else (f"PP_{_best[0]:04d}" if _best else "none")),
            "lo": min(_av) if _av else float("nan"),
            "hi": max(_av) if _av else float("nan"),
            "nxt": _fold.get("PP_1289", float("nan"))}
    # And the reverse, which is how a deleted repressor would look. The first version of this
    # rule asked for a 20-fold separation AND <= 5 raw reads in A6 - a cap with no counterpart
    # in the gain rule, corresponding to a level around 0.006, sixteen times below the 0.10 the
    # gain rule itself calls "silent". It returned 0 for all seven lineages when each was made
    # focal, so its "0" measured the rule, not the biology. Both are kept: the strict one for
    # continuity, and the exact mirror of the gain rule, which is the one to read.
    lost_strict = per[(per[others].min(axis=1) >= 0.20) & (per[A6] < 0.05 * med_o)
                      & (per_raw[A6] <= 5)]
    lost = per[(per[others].min(axis=1) >= 0.30) & (per[A6] <= 0.10)]
    if len(lost):
        lo = lost[[A6] + others].copy()
        lo["product"] = [ann["product"].get(t, "")[:58] for t in lo.index]
        lo.round(3).to_csv(OUT / "a6_lost.tsv", sep="\t")

    # Is the gain rule actually specific to A6? Run it with each lineage focal in turn. The
    # first version of this file said "only A6 moves" without checking, and that is not quite
    # right: xylD_A4 has a lineage-specific set too.
    focal = []
    for f in order:
        oo = [c for c in order if c != f]
        focal.append({"lineage": f,
                      "gained": int(((per[oo].max(axis=1) <= 0.10) & (per[f] >= 0.30)).sum()),
                      "lost": int(((per[oo].min(axis=1) >= 0.30) & (per[f] <= 0.10)).sum()),
                      "highest gained level": round(float(
                          per[(per[oo].max(axis=1) <= 0.10) & (per[f] >= 0.30)][f].max()), 2)
                      if ((per[oo].max(axis=1) <= 0.10) & (per[f] >= 0.30)).any() else 0.0})
    focal = pd.DataFrame(focal)
    focal.to_csv(OUT / "lineage_specificity.tsv", sep="\t", index=False)

    # ---------- hcp2/hcp3, which CLAUDE.md requires to be reported with a MAPQ >= 10 count
    # They are 99.4 % identical over 516 bp, so reads multi-map between them; the all-reads
    # number alone is not interpretable for either gene. This block was missing until the
    # T12 audit, which also found that the 46-gene gain list is 45 at MAPQ >= 10, with hcp2
    # and hcp3 ENTERING it - so the mandate changes a result here, it is not a formality.
    lv10, raw10 = study_levels(DISCOVERY_STUDY, "2", q10=True)
    per10 = lv10.T.groupby(groups_of(DISCOVERY_STUDY).reindex(lv10.columns).values).mean().T
    raw10g = raw10.T.groupby(groups_of(DISCOVERY_STUDY).reindex(raw10.columns).values).sum().T
    hcp = pd.DataFrame({
        "level_all": per.reindex(HCP)[A6].round(3),
        "level_Q10": per10.reindex(HCP)[A6].round(3),
        "reads_all_A6": per_raw.reindex(HCP)[A6].fillna(0).astype(int),
        "reads_Q10_A6": raw10g.reindex(HCP)[A6].fillna(0).astype(int),
        "level_all_others": per.reindex(HCP)[others].median(axis=1).round(3),
        "level_Q10_others": per10.reindex(HCP)[others].median(axis=1).round(3)})
    hcp.index.name = "old_locus_tag"
    hcp.to_csv(OUT / "hcp2_hcp3_mapq.tsv", sep="\t")
    gain10 = per10[(per10[others].max(axis=1) <= 0.10) & (per10[A6] >= 0.30)]

    # ---------- HELD OUT: every stranded library that is NOT the discovery study
    wide, gene_mean = all_levels()
    held = wide[[c for c in wide.columns if not c.startswith(f"{DISCOVERY_STUDY}:")]]
    held_mean = held.mean(axis=1)
    ho = [tracks(held, held_mean, t, r, lab)
          for t, r, lab in [(K3_B, ALGU_OP, "tssB3 vs algU operon"),
                            (K2_B, ALGU_OP, "tssB2 vs algU operon"),
                            (K3_B, ALGINATE, "tssB3 vs alginate operon"),
                            (K2_B, ALGINATE, "tssB2 vs alginate operon")]]
    ho = pd.DataFrame(ho)
    ho["design"] = "levels across libraries"
    cs, _M, _B = contrast_space_test()
    cs["design"] = "fold changes across contrasts"
    ho = pd.concat([ho, cs], ignore_index=True)
    ho.to_csv(OUT / "held_out.tsv", sep="\t", index=False)

    # The paragraph on these tests used to quote a superseded run and contradict this very
    # table. Derive its four figures from `ho` and `_M` so that cannot happen again.
    _hoP = ho["null_p95"].dropna()
    _csr = ho[(ho["design"] == "fold changes across contrasts")
              & (ho["set"].astype(str).str.contains("tssB3 vs algU"))]
    _hoR = float(_csr["rho"].iloc[0])
    _hoN = int(_csr["n_contrasts"].iloc[0])
    _z = np.arctanh(_hoR)
    _se = 1.0 / np.sqrt(max(_hoN - 3, 1))
    _hoCI = (float(np.tanh(_z - 1.96 * _se)), float(np.tanh(_z + 1.96 * _se)))
    _hoU = int(sum(1 for c in _M.columns
                   if _M.loc[K3_B, c] == _M.loc[K3_B, c] and str(c).endswith("_allQ10")))

    # ---------- the genome-wide co-expression scan
    # (these percentiles were frozen prose from a run that still held controls:H4_allQ10)
    ann_by_old = {t: r for t, r in ann[~ann.index.duplicated()].to_dict("index").items()}
    per_gene, mrp_subset, mrp_windows = coexpression_scan(_M, _B, ann_by_old)
    pg = pd.DataFrame({"rho_with_tssB3": per_gene.round(3)})
    pg["product"] = [ann_by_old.get(t, {}).get("product", "")[:60] for t in pg.index]
    pg.index.name = "old_locus_tag"
    pg.to_csv(OUT / "coexpression_rank.tsv", sep="\t")

    def _pct(tag):
        """(rho, genome-wide percentile) for one gene, from this run's own ranking."""
        v = per_gene.dropna()
        if tag not in v.index:
            return (float("nan"), float("nan"))
        r = float(v.loc[tag])
        return (r, int(round(100 * (v < r).mean())))

    mrp_subset.to_csv(OUT / "antiporter_subsets.tsv", sep="\t", index=False)
    print(f"[T12] co-expression scan: {len(per_gene)} genes ranked; "
          f"antiporter operon rho {mrp_subset.loc[0, 'rho']}, "
          f"{mrp_windows.attrs['beating']} of {mrp_windows.attrs['n_windows']} genomic windows beat it")

    # ---------- does A6 use the route the antiporter marks? (it does not)
    a6_mrp = pd.DataFrame({
        "A6": per[A6].reindex(MRP_OPERON).round(3),
        "median_others": per[others].median(axis=1)
                          .reindex(MRP_OPERON).round(3),
        "reads_A6": per_raw[A6].reindex(MRP_OPERON).fillna(0).astype(int)})
    a6_mrp["ratio"] = (a6_mrp["A6"] / a6_mrp["median_others"].clip(lower=1e-9)).round(2)
    a6_mrp["product"] = [ann_by_old.get(t, {}).get("product", "")[:40] for t in MRP_OPERON]
    a6_mrp.index.name = "old_locus_tag"
    a6_mrp.to_csv(OUT / "a6_antiporter.tsv", sep="\t")

    # ---------- the mutation scan, if pipeline/ale_variants.py has been run
    try:
        var_md, _vt = variant_section(per, others, list(gain.index), ann)
    except Exception as exc:                                   # pragma: no cover
        print(f"[T12] variant section skipped: {exc}")
        var_md = [f"_The mutation scan section could not be built: {exc}. "
                  "Treat its absence as a failure, not as a negative result._", ""]

    # ---------- the double dissociation, which is what actually settles the question
    # Two independent experiments break the link in opposite directions, and between them they
    # say AlgU is neither necessary nor sufficient for the K2/K3 switch.
    DIS = [("results/stress_panel/de/de_S01.tsv", "7 min salt (GSE85475)",
            "T6SS on, AlgU flat -> AlgU is NOT NECESSARY"),
           ("results/stress_panel/de/de_S02.tsv", "60 min salt (GSE85475)",
            "both on - the state A6 is in"),
           ("results/GSE149827/de/de_P016_s2.tsv", "independently evolved lineage (GSE149827)",
            "AlgU and alginate on, K3 flat -> AlgU is NOT SUFFICIENT")]
    drows = []
    for f, lab, reading in DIS:
        if not Path(f).exists():
            continue
        d = pd.read_csv(f, sep="\t")
        d["old"] = d["old_locus_tag"].astype(str)
        g = lambda t, c: (float(d[d["old"] == t][c].iloc[0])            # noqa: E731
                          if len(d[d["old"] == t])
                          and np.isfinite(d[d["old"] == t][c].iloc[0]) else np.nan)
        drows.append({"experiment": lab,
                      "rpoE log2FC": round(g("PP_1427", "log2FoldChange"), 2),
                      "rpoE padj": f'{g("PP_1427", "padj"):.1g}',
                      "algD log2FC": round(g("PP_1288", "log2FoldChange"), 2),
                      "algD padj": f'{g("PP_1288", "padj"):.1g}',
                      "tssB3 log2FC": round(g("PP_2624", "log2FoldChange"), 2),
                      "tssB3 padj": f'{g("PP_2624", "padj"):.1g}',
                      "tssB2 log2FC": round(g("PP_4074", "log2FoldChange"), 2),
                      "reading": reading})
    dis = pd.DataFrame(drows)
    if len(dis):
        dis.to_csv(OUT / "dissociation.tsv", sep="\t", index=False)

    # ---------- the stress panel, where the dissociation lives
    arms = {"S01": "NaCl 7 min", "S02": "NaCl 60 min", "S11": "0.35 M NaCl 30 min",
            "S18": "toluene / mixed carbon", "S03": "imipenem 7 min",
            "S04": "imipenem 60 min", "S05": "H2O2 7 min", "S06": "H2O2 60 min",
            "S12": "H2O2 5 mM", "S13": "Cu", "S14": "Zn", "S15": "iron starvation",
            "S16": "N-source shift", "S17": "no trace elements", "S19": "CAMHB",
            "S20": "ceftazidime"}
    srows = []
    for pid, lab in arms.items():
        f = Path(f"results/stress_panel/de/de_{pid}.tsv")
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t")
        d["old"] = d["old_locus_tag"].astype(str)
        pick = lambda s: d[d["old"].isin(s)]["log2FoldChange"].dropna()      # noqa: E731
        one = lambda t: (float(d[d["old"] == t]["log2FoldChange"].iloc[0])   # noqa: E731
                         if len(d[d["old"] == t])
                         and np.isfinite(d[d["old"] == t]["log2FoldChange"].iloc[0])
                         else np.nan)
        srows.append({"arm": pid, "condition": lab,
                      "algU operon": round(pick(ALGU_OP).median(), 2),
                      "rpoE PP_1427": round(one("PP_1427"), 2),
                      "mucD PP_1430": round(one("PP_1430"), 2),
                      "alginate": round(pick(ALGINATE).median(), 2),
                      "tssB3": round(one(K3_B), 2), "tssB2": round(one(K2_B), 2),
                      "K1 median": round(pick(K1).median(), 2)})
    sp = pd.DataFrame(srows)
    sp.to_csv(OUT / "stress_arms.tsv", sep="\t", index=False)

    # ---------- figure
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.0))
    x = np.arange(len(order))
    for nm, c in [("algU operon (PP_1427-1430)", "#257de0"), ("alginate (PP_1277-1288)", "#2aa06a"),
                  ("tssB3 (PP_2624)", "#f47230"), ("tssB2 (PP_4074)", "#b5479a")]:
        ax[0].plot(x, ale.loc[nm, order].astype(float).values, "o-", color=c, label=nm, lw=1.8)
    ax[0].set_yscale("log"); ax[0].set_xticks(x)
    ax[0].set_xticklabels([o.replace("galETKM_", "gal ").replace("xylD_", "xyl ") for o in order],
                          rotation=45, ha="right", fontsize=8)
    ax[0].set_ylabel("level (sense)")
    ax[0].set_title("discovery: the seven ALE lineages\nonly A6 moves, and everything moves together")
    ax[0].legend(fontsize=7)

    s = sp.dropna(subset=["tssB3"])
    ax[1].scatter(s["algU operon"], s["tssB3"], s=46, c="#257de0", edgecolor="white")
    for _, r in s.iterrows():
        ax[1].annotate(r["arm"], (r["algU operon"], r["tssB3"]), fontsize=7,
                       xytext=(4, 3), textcoords="offset points")
    ax[1].axhline(0, c="#888", lw=.8); ax[1].axvline(0, c="#888", lw=.8)
    ax[1].set_xlabel("algU operon median log2FC"); ax[1].set_ylabel("tssB3 log2FC")
    # This title read "AlgU is sufficient, not necessary" until the T12 audit - the inverse of
    # the file's own conclusion, and a claim this panel cannot make either way: only one of its
    # arms has the algU operon above +1, and tssB3 is up in that one, so there is no arm here
    # with AlgU on and T6SS off.
    ax[1].set_title("the stress panel: AlgU is not necessary\n"
                    "S01 fires tssB3 with no AlgU at all")

    hb = held.loc[[g for g in ALGU_OP if g in held.index]].mean(axis=0)
    ax[2].scatter(hb, held.loc[K3_B], s=30, c="#f47230", alpha=.85,
                  edgecolor="white", label="tssB3")
    ax[2].scatter(hb, held.loc[K2_B], s=30, c="#b5479a", alpha=.85,
                  edgecolor="white", label="tssB2")
    ax[2].set_xscale("log"); ax[2].set_yscale("log")
    ax[2].set_xlabel("algU operon level (mean of PP_1427-1430)")
    ax[2].set_ylabel("level")
    r3 = ho[ho["set"] == "tssB3 vs algU operon"]
    ax[2].set_title(f"held out: the {held.shape[1]} libraries the idea did not come from\n"
                    f"tssB3 rho = {r3['rho'].iloc[0] if len(r3) else float('nan')}, "
                    f"null p95 = {r3['null_p95'].iloc[0] if len(r3) else float('nan')}")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "algu.png", dpi=170)
    plt.close(fig)

    # ---------- REGULON.md
    md = ["# T12 - why does the A6 lineage switch K2 and K3 on?", "",
          "**A6 has an activated AlgU, the sigma-22 / RpoE-family envelope stress sigma factor, "
          "and its alginate regulon is on with it.** That is the finding. It is not an "
          "explanation of the K2/K3 switch, and the rest of this file is mostly the record of "
          "it failing to become one.", "",
          "A 7-minute salt shock fires K3 with no AlgU response at all, so AlgU is **not "
          "necessary**. An independently evolved lineage switches AlgU and alginate on while "
          "K3 stays within a 2.8-fold bound, so AlgU is **not sufficient** at anything like "
          "A6's effect size. Eight held-out tests fail to couple K2/K3 to AlgU, though they "
          "are underpowered and so cannot establish the absence either.", "",
          "Until the T12 audit this headline said the opposite - \"AlgU is sufficient for this "
          "state and not necessary for the early one\" - directly contradicting the file's own "
          "conclusion further down, and the figure carried the same inverted title. Both are "
          "corrected; the error is recorded rather than quietly removed.", "",
          "**The DNA was then read, and it moved the answer rather than settling it.** "
          "`pipeline/ale_variants.py` recovers each galETKM lineage's fixed differences from "
          "the RNA-seq reads. A6 carries ten against five and four in its sisters, and one is "
          "a missense in **mvaT** - a MvaT/MvaU-family xenogeneic silencer, the class of "
          "protein that keeps horizontally acquired AT-rich DNA switched off, which is what "
          "K2 and K3 are. This repository already contains a knockout of that gene, and "
          "**in the one contrast that can measure the locus and passes its controls, "
          "deleting it raises K3 unit B**: +0.79 median, tssB3 +1.07 at padj 0.004, in the "
          "arm whose libraries clear this project's own antisense ceiling. I first drew the "
          "opposite conclusion from the one arm that is too underpowered to see it and in "
          "which antisense alone accounts for the whole signal. The qualifiers are "
          "load-bearing: of the five contrasts this 2x2 affords, only that one and the "
          "plasmid's own effect beat BOTH the background significance rate and K1, the "
          "functional cluster A6 leaves alone; the turA main effect beats neither; and the "
          "interaction that would say whether any of this needs the plasmid - which A6 does "
          "not carry - is not significant. The section below has it, mistakes left in "
          "view.", "",
          "So the allele is a real lead at a magnitude a few times short of A6's - about "
          "two-fold on K3 unit B against A6's 5.4-fold, comparing all reads with all reads - "
          "and it is not the only thing moving K3 in that "
          "experiment. Two hard limits stay: KT2440 has five of these silencers and deleting "
          "one makes three others surge, so no single knockout measures what losing the "
          "family does; and the SCAN could not look at the K2/K3 promoters at all - zero of "
          "the 326 bp unit-B gap - because it needs coverage in all six libraries and the "
          "locus is silent in the sisters. The data are less blind than the scan: A6's own "
          "libraries read that gap and tssB3 end to end and find them reference, so the "
          "simple cis lesion is excluded there rather than merely unexamined.", "",
          "**This was not pre-registered.** The hypothesis was read off the discovery data "
          "below. Discovery and test are separated as far as the data allow, but nothing here "
          "has the standing of T13's or T14's pre-registered rules.", "",
          "## Discovery: the seven ALE lineages", "",
          ale.round(3).to_markdown(), "",
          f"Only A6 moves. Every other lineage - two sister galETKM lineages from the same "
          f"ancestor and the same selection, and four xylD lineages - sits flat.", "",
          "### What is on in A6 and in none of the other six", "",
          # computed, because the hand-written version of this sentence named five genes
          # when the list already held nine, and "all nine" when the operon holds twelve

          "Unbiased: every gene whose level is at most 0.10 in all six other lineages and at "
          "least 0.30 in A6.", "",
          gain.to_markdown(), "",
          f"Besides the T6SS genes themselves, the list is dominated by one coherent block: "
          f"{_alg['in_list']} of the {len(ALGINATE)} genes of the alginate biosynthesis "
          f"operon ({ALGINATE[0]}-{ALGINATE[-1]}), the longest unbroken run being "
          f"{_alg['run']}. Taking the whole operon, every one of its {len(ALGINATE)} genes is "
          f"up, {_alg['lo']:.1f}x to {_alg['hi']:.0f}x. The gene above them, PP_1289, does "
          f"not move ({_alg['nxt']:.1f}x).",
          "",
          "### What A6 switched off", "",
          "A deleted or disrupted repressor would read as expression present in all six other "
          "lineages and absent in A6. This file first reported **0** such genes and concluded "
          "that A6 abolishes no transcript. That was an artefact of an asymmetric rule, and "
          "the conclusion is withdrawn.", "",
          f"The strict rule used then - a 20-fold drop *and* at most 5 raw reads - returns "
          f"{len(lost_strict)} genes, and returns 0 for every one of the seven lineages when "
          "each is made focal in turn, so it carries no information about A6. The exact mirror "
          "of the gain rule (at least 0.30 in all six others, at most 0.10 in the focal "
          f"lineage) returns **{len(lost)}**, and only for A6:", "",
          (lost[[A6] + others].round(3).to_markdown() if len(lost) else "_none_"), "",
          "results/controls/NOTES.md already recorded genes 40-50x down in A6 against both "
          "sisters, so the '0' contradicted the repository's own earlier finding.", "",
          "### Is the rule specific to A6?", "",
          "It was asserted that only A6 moves, without running the rule the other way round. "
          "Doing that is less tidy and more informative:", "",
          focal.to_markdown(index=False), "",
          "A6 is not unique in having a lineage-specific set, only in its size and content. "
          "xylD_A4 returns 12 genes, but all of them sit between 0.30 and 0.62 - just over the "
          "threshold - and they are mostly hypothetical proteins plus a run through a prophage "
          "region (PP_3871-PP_3916). A6's 46 reach "
          f"{focal.set_index('lineage').loc[A6, 'highest gained level']} and include complete annotated "
          "operons. So '46 against 0' is really '46 against 12 marginal ones and five zeros', "
          "which is still a clear difference but a calibrated one.", "",
          "### hcp2 and hcp3 at MAPQ >= 10", "",
          "CLAUDE.md requires these two to be reported with a MAPQ >= 10 count beside the "
          "all-reads count, because they are 99.4 % identical over 516 bp and reads multi-map "
          "between them. That was missing from the first version of this file, and it is not "
          "a formality: the gain rule returns 46 genes on all reads and "
          f"{len(gain10)} at MAPQ >= 10, with hcp2 and hcp3 entering the list once the "
          "multi-mappers are dropped.", "",
          hcp.to_markdown(), "",
          "## The AlgU operon itself", "",
          "AlgU transcribes its own operon, so algU-mucABCD reads out AlgU activity. In A6 all "
          "four genes are up and in no other lineage is any of them:", "",
          per.loc[[g for g in ALGU_OP if g in per.index]].round(3).to_markdown(), "",
          "## Held out: everything the hypothesis did not come from", "",
          "Two designs, because they fail differently. The first correlates LEVELS across the "
          f"{held.shape[1]} stranded libraries outside the discovery study; the second "
          "correlates FOLD CHANGES across independent contrasts, which is the better-posed "
          "question because a level is dominated by which study it came from. Both compare "
          "against a null of same-sized, expression-matched gene sets - the comparison T14 "
          "found the pre-registered rule C had got wrong.", "",
          ho.to_markdown(index=False), "",
          "**Every one of the eight tests fails to reject its null.** No reporter set tracks "
          "K2 or K3 better than expression-matched random sets of the same size.", "",
          "That is a failure to demonstrate coupling, which is not the same as demonstrating "
          "its absence, and the earlier wording here ('K2/K3 are not generally coupled to "
          "AlgU activity') overstated it. These tests are underpowered: rejection needs rho "
          f"above the null's 95th percentile, so the minimum detectable correlation is "
          f"{_hoP.min():.2f} to {_hoP.max():.2f} across the eight, and the 95 % confidence "
          f"interval on the headline {_hoR:.3f} runs "
          f"from about {_hoCI[0]:+.2f} to {_hoCI[1]:+.2f}. A real moderate coupling of rho "
          "0.3 would be missed more "
          "often than not. What the tests do establish is that nothing strong enough to carry "
          "the A6 effect is visible, and that the hypothesis gets no support from them.", "",
          "Two further limits of this design, found by the audit and not yet fixed in the "
          f"data: {_hoU} of the {_hoN} contrasts take tssB3 from unstranded (-s 0) libraries, "
          "which CLAUDE.md warns measures mostly antisense for low-expressed K2/K3 genes; and "
          "`controls:H4_allQ10` was in the list until the audit although it equals H1 + H3 at "
          "r = 0.999991, being the interaction arm of one 2x2 factorial. It has been removed, "
          "which is why these numbers differ slightly from the first committed version.", "",
          "One number here is a correction rather than a result. Globbing every DESeq2 table "
          "instead of naming one per contrast counts the same experiment up to five times "
          "(`P011_sense`, `P011_senseQ10`, `P011_noBad_sense`, `P011_noBad_senseQ10` and the "
          "panel's own `S02` are all the 60-minute salt arm). Done that way the contrast-space "
          "correlation reads rho 0.388 at p 0.023, which looks like support. Deduplicated it "
          "is 0.192, below its null. The inflated version was computed and discarded in this "
          "session; it is recorded here because it is the kind of number that survives into a "
          "result if nobody writes down that it was wrong.", "",
          "## What actually tracks K3 unit B, genome-wide", "",
          "docs/TASKS.md asked for operons whose expression tracks K2/K3, as the route to a "
          "candidate regulator that needs no new data. Ranking all "
          f"{len(per_gene):,} genes by how their fold change follows tssB3 across the "
          f"{int(_M.loc[K3_B].notna().sum())} held-out contrasts gives an answer, though not "
          "the kind the task expected. After the K3 cluster itself, the best-correlated "
          "neighbourhood in the genome is **PP_2225-PP_2230, a complete Mrp-type "
          "monovalent cation/H+ antiporter** (subunits G, F, E, D, C, A). It is one operon: "
          "six genes on the minus strand, with stop and start codons overlapping by 4 bp at "
          "four junctions and 1 bp at the fifth.", "",
          "Every subunit correlates on its own (rho 0.52 to 0.79) and the operon median is "
          f"{mrp_subset.loc[0, 'rho']:+.3f}. It is robust to how the contrasts are chosen: "
          "leave-one-contrast-out and leave-one-study-out both stay in the high 0.7s to low "
          "0.8s.", "",
          "**The reciprocal test is the strongest thing here, and it needs no null.** Turn the "
          "question round and rank the whole genome against the *operon's* median instead of "
          f"against tssB3. Of {mrp_windows.attrs['recip_n']:,} genes, tssB3 comes "
          f"{_ordinal(mrp_windows.attrs['recip_rank'])}, at rho {mrp_windows.attrs['recip_rho']:+.3f} - "
          "ahead of four of the operon's own six subunits. The best gene that is neither a "
          f"subunit nor tssB3 is {mrp_windows.attrs['recip_next']} at "
          f"{mrp_windows.attrs['recip_next_rho']:+.3f}, and the genome-wide 99th percentile of "
          f"|rho| against the operon is {mrp_windows.attrs['recip_p99']:.3f}. The operon is "
          "not a promiscuous correlator: apart from its own subunits, the gene in this genome "
          "whose fold changes best follow it is tssB3.", "",
          mrp_subset.to_markdown(index=False), "", top_table(mrp_windows), "",
          "**What the two nulls are worth, which is less than the first version of this file "
          "claimed.** The expression-matched null is size- and expression-matched but not "
          "coherence-matched: a random six-gene draw does not co-vary, while any real operon "
          "does, so it is a straw man for an operon. The positional null is worse than weak, "
          "it is circular - this operon was *selected* as the top-ranked non-K3 neighbourhood "
          "by the very scan the window test then grades it against, and the one window that "
          "beats it contains tssB3 itself. Neither null supports a p-value. What they do "
          "support is the weaker and still useful statement that the operon is the top "
          "non-T6SS hit of an unbiased genome-wide ranking.", "",
          "A caution on that ranking: about 5,480 genes were scored, so roughly 55 sit above "
          "any 99th percentile by chance. A single high gene means nothing. This one is worth "
          "reporting because its six members agree and because they form one annotated "
          "operon, not because it cleared a null.", "",
          "**It reaches K3 unit B and nothing else.** The same ranking applied to every "
          "T6SS cluster separates them cleanly, and K1 is the internal negative control - if "
          "this were just 'T6SS genes drift together under stress', the functional system "
          "would show it too:", "",
          mrp_windows.attrs["reach"].to_markdown(index=False), "",
          f"Against a genome-wide |rho| 99th percentile of {mrp_windows.attrs['recip_p99']:.3f}, "
          "five of K3 unit B's thirteen genes clear it and no gene of K3 unit A, K2 or K1 does. "
          "K1 sits at a median of about 0.07, which is nothing.", "",
          "Inside unit B there is also a gradient. The unit is transcribed from the gap, so "
          "PP_2624 is promoter-proximal and PP_2610 distal, and the correlation falls away "
          f"with distance: Spearman {mrp_windows.attrs['grad_rho']:+.3f}, p = "
          f"{mrp_windows.attrs['grad_p']:.3f} over {mrp_windows.attrs['grad_n']} genes, from "
          "+0.81 at tssB3 to about +0.21 at the far end. That is the shape expected if the "
          "signal enters at that promoter, and it is not the shape of a genome-wide artefact.",
          "",
          "**No regulator falls out of it.** The obvious local candidate is PP_2232, a "
          "helix-turn-helix protein transcribed divergently from the operon's distal end, "
          "which is where a dedicated regulator usually sits. It does not track tssB3: rho "
          f"{_pct('PP_2232')[0]:+.3f}, the {_ordinal(_pct('PP_2232')[1])} percentile of the "
          "genome-wide ranking. Nor does PP_2234, the GlxA-family regulator beyond it, at "
          f"{_pct('PP_2234')[0]:+.3f}. The A6 regulator candidates were "
          "tested the same way and also fail - PP_4464, a LysR regulator that goes from 0.11 "
          f"to 15.97 in A6 alone, reaches only the {_ordinal(_pct('PP_4464')[1])} percentile, "
          f"PP_4424 the {_ordinal(_pct('PP_4424')[1])}, and the "
          "PP_2906/PP_2907 two-component pair the "
          f"{_ordinal(_pct('PP_2906')[1])} and {_ordinal(_pct('PP_2907')[1])}. So this task's hoped-for "
          "output, a named candidate regulator, is not delivered by any route tried here.",
          "",
          "**And the amplitude is small.** The earlier wording here, that the promoter 'rises "
          "and falls with' cation/proton homeostasis, overstated what is in the data. Across "
          "these contrasts the antiporter's median log2FC runs only -0.87 to +0.81 and stays "
          "within +/-0.5 in 16 of 19, while tssB3 swings -1.83 to +5.99. Even in the 60-minute "
          "salt arm it moves +0.339 log2 (1.26x), with two of six subunits significant and "
          "PP_2225 going the other way. The operon is one of the *stabler* gene sets in the "
          "genome. So the honest statement is about rank, not amplitude: among all genes, the "
          "small movements of this operon follow the large movements of tssB3 more closely "
          "than any other operon's do. That is a lead worth testing, not a measured response.",
          "", "### Does A6 use that route? The data cannot say", "",
          a6_mrp.to_markdown(), "",
          "This table was published with the reading that A6, which has the promoter fully "
          "on, leaves the antiporter untouched - and so that there must be two different "
          "routes to the promoter. **That reading is withdrawn.** It compared 0.81-1.01x "
          "against 'tssB3 113x up', which is a category error once the paragraph above is "
          "taken seriously: the antiporter never moves much anywhere, so its not moving in A6 "
          "carries no information.", "",
          "Tested properly it is a non-result. Taking each lineage's antiporter level relative "
          "to its own genome-wide median, the six others give -1.200 +/- 0.215 (log2) and A6 "
          "gives -1.380: t = -0.77, p = 0.47. A6 sits inside the lineage scatter, and A8 at "
          "-1.573 is further from the mean than A6 is. The design also lacks the resolution to "
          "exclude salt-arm-level engagement, which would be a change of about +0.34 log2. "
          "A6's NAGGN induction is a fifth to a third of the salt arm's in log2, and scaled by "
          "that the predicted antiporter change is around 1.05-1.09x - below this panel's "
          "lineage scatter either way.", "",
          "So 'two routes' is withdrawn as well. One isolate, sequenced twice, cannot carry "
          "it, and the second route was AlgU, which fails all eight of its own held-out "
          "tests.", "",
          *var_md,
          "## Two arms that break the link in opposite directions", "",
          "The first version of this section called these a *double dissociation*. That label "
          "is withdrawn: a dissociation is a manipulation, and AlgU is never manipulated here. "
          "There is no algU or mucA mutant anywhere in this repository - both arms are "
          "observational contrasts in which AlgU happened to move or not. The two rows also "
          "share their control libraries. What follows is evidence, not a demonstration.", "",
          (dis.to_markdown(index=False) if len(dis) else "_not computed_"), "",
          "**Not necessary** is the stronger arm. A 7-minute salt shock drives tssB3 +4.86 "
          "(padj 6e-16) while rpoE sits at -0.27 with a tight interval (baseMean 1110, 95 % "
          "CI about -0.56 to +0.02) - a real exclusion. The algD half of that arm is not: its "
          "interval spans roughly -1.0 to +1.2 and 6 of the alginate genes are not testable "
          "there, so the arm rests on rpoE alone.", "",
          "**Not sufficient** is weaker than it was written. An independently evolved KT2440 "
          "lineage switches rpoE +2.96 (padj 8e-63) and algD +6.29 (padj 5e-77) with tssB3 at "
          "+0.24, padj 0.81. But baseMean there is 7.95 with lfcSE 0.649 and no shrinkage, so "
          "the 95 % interval is about -1.04 to +1.51: the arm cannot exclude a 2.8-fold "
          "induction of tssB3, and 'K3 flat' should read 'excludes anything above ~2.8x'. "
          "What it does exclude is an A6-sized effect: tssB3 is +6.69 in log2 against A6's "
          "sisters, about 100-fold, roughly 37 times the bound this arm sets. K2 is weaker "
          "still: tssB2 is +1.51 (padj 9e-4) and tssC2 +1.03 "
          "(padj 4e-4), and tssB2 minus tssB3 is 1.28 +/- 0.77, z = 1.66, p = 0.10, so K2 and "
          "K3 are not statistically distinguishable in that contrast.", "",
          "The three states are also not matched, which the table hides by not showing A6. In "
          "log2, rpoE moves +1.16 in A6 against its sisters, +2.96 in the evolved strain and "
          "+3.95 at 60-minute salt; mucD moves +2.41, +0.76 and +2.67. Calling them 'the same "
          "mucoid-like state' papers over threefold differences in opposite directions, in "
          "different genetic backgrounds.", "",
          "So the AlgU finding describes the state A6 is in. It does not explain the switch.",
          "", "## The stress panel", "",
          sp.to_markdown(index=False), "",
          "## What this does not show", "",
          "- **The mutation is not named.** The ENA sweep of 2026-12-21 found no DNA-seq for "
          "these isolates: PRJNA655507 holds 14 runs, all RNA-Seq, and its BioSamples carry "
          "no runs elsewhere. In *Pseudomonas* this state is usually a *mucA* lesion, but "
          "that is a guess from the phenotype, not a result. This file previously said the "
          "mutation 'cannot be' named; that was too strong, and it contradicted "
          "`pipeline/ale_variants.py` in the same commit. A point mutation inside a "
          "well-expressed shared gene IS visible in these reads, and the three galETKM "
          "lineages were piled up to look for one - the script aligns nothing, it reads the "
          "BAMs run_sample.sh had already produced. What the SCAN cannot see is anything "
          "lacking coverage in all six libraries, which includes the K2 and K3 promoters. "
          "But A6's own libraries DO read its K3 unit-B promoter and tssB3, and find them "
          "reference, so the simplest cis explanation is excluded rather than merely "
          "unexamined - see the coverage table in the scan section and "
          "`results/algu/ale_scan_footprint.json`.",
          "- **A6's two libraries are two sequencing runs of one isolate**, so nothing here "
          "carries lineage-level biological replication on the A6 side.",
          "- **Correlation across libraries is not a regulon.** Nothing here shows AlgU binds "
          "these promoters, or acts directly rather than through something it controls.",
          "- **The 7-minute dissociation is one arm of one study.** It says AlgU is not needed "
          "for the early response; it does not say what is.", ""]
    (OUT / "REGULON.md").write_text("\n".join(md))

    print(f"[T12] A6 / median(others): tssB3 {ale.loc['tssB3 (PP_2624)', 'A6 / median(others)']}x, "
          f"tssB2 {ale.loc['tssB2 (PP_4074)', 'A6 / median(others)']}x, "
          f"algU operon {ale.loc['algU operon (PP_1427-1430)', 'A6 / median(others)']}x, "
          f"alginate {ale.loc['alginate (PP_1277-1288)', 'A6 / median(others)']}x")
    print(f"[T12] genes lost in A6: {len(lost)} (strict rule: {len(lost_strict)}); "
          f"genes gained: {len(gain)}")
    print("[T12] held-out test:")
    for _, r in ho.iterrows():
        print(f"   {r['set']:28s} rho {r.get('rho')}  null p95 {r.get('null_p95')}  "
              f"percentile {r.get('percentile')}  above null: {r.get('above_null_p95')}")
    print(f"[T12] -> {OUT}/REGULON.md")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Cache everything the T6SS analyses need from a BAM, so the BAM can be deleted.

The VM is temporary and small: 30 GB of writable disk against 43 GB of BAMs and another
20 GB of stress-panel alignments to come. Re-downloading and re-aligning a study costs hours;
the coverage statistics every script in this project computes from a BAM cover three windows
of about 110 kb in total. So each sample is reduced once to those windows and the BAM becomes
disposable.

Per sample it stores, for each of three windows (K3 with PP_2628, K2 with PP_4070, K1):
  * per-base fragment depth as int32, split plus / minus / all, MAPQ >= 10, proper pairs only
    for a paired library - the same definition pipeline/gap_promoter.py uses;
  * every fragment's start, end and library strand, which is what the fragment-end statistics
    in pipeline/coverage_shape.py and pipeline/t7_signals.py need;
and two per-sample scalars that cannot be recovered from a count table: the mean fragment span
and the number of fragments seen.

What the cache CANNOT give back, and what therefore still needs the BAM: any genome-wide
recount (a different -t/-g/-Q/-s, or a new annotation), alignment QC, and any locus outside
the three windows. Gene-level counts are not cached because results/<study>/counts/*.txt is
already committed and is the source for every per-sample normalisation.

Writes data/cache/<study>/<sample>.npz (git-ignored). Reading it back:

    import numpy as np
    z = np.load("data/cache/GSE85475/SRX2012752.npz")
    z["K3_depth_minus"], z["K3_frag_start"], z["mean_fragment_bp"]

Usage: cache_locus.py [STUDY ...]       (default: every study under data/bam with a call)
       cache_locus.py --check           report coverage of the cache, write nothing
"""
import sys
from pathlib import Path

import numpy as np
import pysam

CHROM = "NC_002947.4"
MIN_MAPQ = 10
CACHE = Path("data/cache")

# name -> (lo, hi) 1-based inclusive, each locus plus about 3 kb of margin on either side
WINDOWS = {
    "K3": (2_981_000, 3_012_000),    # PP_2610-PP_2627 and the convergent PP_2628
    "K2": (4_592_000, 4_621_500),    # PP_4070-PP_4085
    "K1": (3_473_000, 3_521_500),    # PP_3088-PP_3110, the functional cluster
}


def study_call(st: str) -> str | None:
    f = Path("results") / st / "strandedness_call.txt"
    return f.read_text().strip() if f.exists() else None


def is_paired(st: str) -> bool:
    f = Path("results") / st / "counts/layout.txt"
    if not f.exists():
        raise SystemExit(f"{st}: results/{st}/counts/layout.txt is missing; "
                         "cannot tell paired from single-end. Re-run pipeline/count.sh.")
    return f.read_text().strip() == "PAIRED"


def strand_of(rd, call: str, paired: bool) -> int:
    """+1 / -1 for the transcript's own strand, 0 when the library carries no strand."""
    if call not in ("1", "2"):
        return 0
    if paired:
        # the mate that lies on the transcript's strand: read 2 for RF, read 1 for FR
        on_transcript = rd.is_read2 if call == "2" else rd.is_read1
        if not on_transcript:
            return 0
        return -1 if rd.is_reverse else 1
    # a single-end read of an RF library is read 1, so its own strand is the transcript's
    # opposite; of an FR library it is the transcript's own
    if call == "2":
        return 1 if rd.is_reverse else -1
    return -1 if rd.is_reverse else 1


def mean_fragment_span(bam: Path, paired: bool, n: int = 2000) -> float:
    spans = []
    with pysam.AlignmentFile(str(bam)) as fh:
        if paired:
            mates: dict[str, list] = {}
            for rd in fh.fetch(CHROM):
                if rd.is_secondary or rd.is_supplementary or rd.is_unmapped \
                        or not rd.is_proper_pair:
                    continue
                p = mates.setdefault(rd.query_name, [])
                p.append(rd)
                if len(p) == 2 and min(r.mapping_quality for r in p) >= MIN_MAPQ:
                    spans.append(max(r.reference_end for r in p)
                                 - min(r.reference_start for r in p))
                    if len(spans) >= n:
                        break
        else:
            for rd in fh.fetch(CHROM):
                if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
                    continue
                if rd.mapping_quality < MIN_MAPQ:
                    continue
                spans.append(rd.reference_end - rd.reference_start)
                if len(spans) >= n:
                    break
    return float(np.mean(spans)) if spans else float("nan")


def cache_one(bam: Path, call: str, paired: bool) -> dict:
    out: dict[str, np.ndarray | float] = {}
    for name, (lo, hi) in WINDOWS.items():
        n = hi - lo + 1
        dep = {1: np.zeros(n, np.int32), -1: np.zeros(n, np.int32), 0: np.zeros(n, np.int32)}
        starts, ends, strands = [], [], []

        def add(L: int, R: int, s: int) -> None:
            starts.append(L)
            ends.append(R)
            strands.append(s)
            a, b = max(L, lo), min(R, hi)
            if a > b:
                return
            dep[0][a - lo:b - lo + 1] += 1
            if s:
                dep[s][a - lo:b - lo + 1] += 1

        with pysam.AlignmentFile(str(bam)) as fh:
            if paired:
                mates: dict[str, list] = {}
                for rd in fh.fetch(CHROM, max(lo - 1001, 0), hi + 1000):
                    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped \
                            or not rd.is_proper_pair:
                        continue
                    mates.setdefault(rd.query_name, []).append(rd)
                for pair in mates.values():
                    if len(pair) != 2 or min(r.mapping_quality for r in pair) < MIN_MAPQ:
                        continue
                    s = next((strand_of(r, call, True) for r in pair
                              if strand_of(r, call, True)), 0)
                    add(min(r.reference_start for r in pair) + 1,
                        max(r.reference_end for r in pair), s)
            else:
                for rd in fh.fetch(CHROM, max(lo - 1001, 0), hi + 1000):
                    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
                        continue
                    if rd.mapping_quality < MIN_MAPQ:
                        continue
                    add(rd.reference_start + 1, rd.reference_end,
                        strand_of(rd, call, False))

        out[f"{name}_lo"] = np.int64(lo)
        out[f"{name}_hi"] = np.int64(hi)
        out[f"{name}_depth_plus"] = dep[1]
        out[f"{name}_depth_minus"] = dep[-1]
        out[f"{name}_depth_all"] = dep[0]
        out[f"{name}_frag_start"] = np.asarray(starts, np.int32)
        out[f"{name}_frag_end"] = np.asarray(ends, np.int32)
        out[f"{name}_frag_strand"] = np.asarray(strands, np.int8)
    return out


# ---------------------------------------------------------------- reading the cache back

def load(study: str, sample: str, build: bool = True):
    """The cached arrays for one sample, building them from the BAM if they are not there yet.

    Raises if neither the cache nor the BAM exists, so a deleted BAM can never turn into a
    silently missing row."""
    dest = CACHE / study / f"{sample}.npz"
    if not dest.exists():
        bam = Path("data/bam") / study / f"{sample}.bam"
        if not build or not bam.exists():
            raise FileNotFoundError(
                f"{study}/{sample}: no cache at {dest} and no BAM at {bam}. "
                f"Re-run pipeline/run_sample.sh for it, or drop the sample.")
        call = study_call(study)
        if call is None:
            raise FileNotFoundError(f"{study}: no strandedness call; cannot cache {sample}")
        paired = is_paired(study)
        d = cache_one(bam, call, paired)
        d["mean_fragment_bp"] = np.float64(mean_fragment_span(bam, paired))
        d["call"] = np.int64(int(call))
        d["paired"] = np.int64(int(paired))
        dest.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(dest, **d)
    return np.load(dest)


def window_of(lo: int, hi: int) -> str:
    """The cached window that wholly contains [lo, hi]."""
    for name, (wlo, whi) in WINDOWS.items():
        if wlo <= lo and hi <= whi:
            return name
    raise ValueError(f"[{lo:,}, {hi:,}] is not inside any cached window: {WINDOWS}")


def depth(z, lo: int, hi: int, strand: str = "all") -> np.ndarray:
    """Per-base fragment depth over [lo, hi] (1-based inclusive) for 'plus'/'minus'/'all'."""
    w = window_of(lo, hi)
    off = int(z[f"{w}_lo"])
    return z[f"{w}_depth_{strand}"][lo - off:hi - off + 1].astype(float)


def fragments(z, lo: int, hi: int):
    """Yield (strand, L, R) for every cached fragment overlapping [lo, hi].

    strand is '+', '-' or '.' and is the TRANSCRIPT's strand, already resolved from the
    library's layout and called strandedness, exactly as pipeline/gap_promoter.py resolves it.
    L and R are 1-based inclusive."""
    w = window_of(lo, hi)
    st = z[f"{w}_frag_start"]
    en = z[f"{w}_frag_end"]
    sd = z[f"{w}_frag_strand"]
    keep = (en >= lo) & (st <= hi)
    sym = {1: "+", -1: "-", 0: "."}
    for a, b, c in zip(st[keep], en[keep], sd[keep]):
        yield sym[int(c)], int(a), int(b)


def main(argv: list[str]) -> int:
    check = "--check" in argv
    wanted = [a for a in argv if not a.startswith("--")]
    studies = sorted(p.name for p in Path("data/bam").glob("*") if p.is_dir())
    if wanted:
        studies = [s for s in studies if s in wanted]

    missing_bam, cached, built = [], [], []
    for st in studies:
        call = study_call(st)
        if call is None:
            print(f"[cache] {st}: no strandedness call, skipped")
            continue
        paired = is_paired(st)
        ids = sorted(p.stem for p in (Path("data/bam") / st).glob("*.bam"))
        (CACHE / st).mkdir(parents=True, exist_ok=True)
        for sid in ids:
            dest = CACHE / st / f"{sid}.npz"
            if dest.exists():
                cached.append(f"{st}/{sid}")
                continue
            if check:
                missing_bam.append(f"{st}/{sid}")
                continue
            bam = Path("data/bam") / st / f"{sid}.bam"
            d = cache_one(bam, call, paired)
            d["mean_fragment_bp"] = np.float64(mean_fragment_span(bam, paired))
            d["call"] = np.int64(int(call))
            d["paired"] = np.int64(int(paired))
            np.savez_compressed(dest, **d)
            built.append(f"{st}/{sid}")
            print(f"[cache] {st}/{sid}: {dest.stat().st_size / 1e6:.2f} MB")
    print(f"\n[cache] {len(built)} written, {len(cached)} already present"
          + (f", {len(missing_bam)} missing" if missing_bam else ""))
    if missing_bam:
        print("        missing: " + ", ".join(missing_bam[:20])
              + (" ..." if len(missing_bam) > 20 else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

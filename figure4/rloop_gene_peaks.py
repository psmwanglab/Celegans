#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
rloop_gene_peaks.py — R-loop genes defined from called PEAKS, with matched control genes
                     (the approach of Sanz et al. 2016 Mol Cell 63:167, adapted to DRIP-seq
                      with an RNase H-treated control)

How it differs from rloop_gene_rank.py
--------------------------------------
rloop_gene_rank.py scores the AVERAGE signal over TSS +/- 2 kb, so any strong spot anywhere
in that 4 kb counts, and its position is unknown. Here R-loops are first called as PEAKS
(regions with their own start, end and summit), then a gene counts as an R-loop gene only
if a peak overlaps its promoter or terminal region. Each R-loop gene set also gets a set
of MATCHED CONTROL genes (no R-loop peak; same GRO-seq group and similar length), so any
difference between them is not just a difference in transcription or gene length.

Steps
-----
[1] genes     optimised genes (optimise_genes.py .tsv). --ends picks which gene ends every
              later step uses: 'opt' (default) = GRO-seq-optimised TSS/TES (TSS, TES columns),
              'annot' = annotated ends (TSS_annot, TES_annot). GRO-seq groups made exactly as in
              plot_all_genes_expression.py: silent = < 10 reads, Q1-Q4 = quartiles of
              reads per annotated kb among the rest.
[2] signal    read midpoints in 10 bp bins (MAPQ >= 10, no duplicates), masked bins removed,
              each library divided by its own genome background (median 1 kb tile), so a
              typical background region = 1:   U' (untreated), T' (RNase H-treated).
[3] peaks     --caller macs3 (default) or --caller threshold.
              THRESHOLD caller (for broad, low DRIP signal that MACS3 cannot seed):
              100 bp bins, smoothed over 500 bp; a bin is enriched if U' - T' >= 1 AND
              U' >= 2 x T'; enriched bins with gaps <= 100 bp are merged; peaks < 300 bp are
              dropped. score = mean U' - T' over the peak (background units), summit = highest
              smoothed bin. False-positive check: the same caller with the libraries swapped
              (treated > untreated); empirical FDR = swapped peaks / real peaks.
              MACS3 caller: called in rloop_gene_peaks.sh: untreated DRIP = treatment,
              RNase H-treated DRIP = control, so a peak is signal that RNase H removes.
              MACS3 tests each region against the local control level (Poisson) and gives
              a fold enrichment and a q-value (multiple-testing corrected; cutoff set in
              the .sh). This script reads the narrowPeak or broadPeak file, drops peaks
              that are > 50% inside the RNase H artefact mask, and keeps:
                score  = MACS3 fold enrichment (untreated over RNase H control)
                summit = MACS3 summit (narrowPeak); for broadPeak, which has no summit,
                         the 100 bp bin with the highest U' - T' inside the peak.
[4] genes     promoter region = TSS -1 kb .. +2 kb, terminal region = TES -2 kb .. +2 kb
              (strand-aware, set by --promoter / --terminal). A gene's region is R-loop
              positive if any peak overlaps it; its best peak (highest fold enrichment) is kept, with
              the summit position relative to the TSS / TES.
              class: tss_only / tes_only / tss_tes_both / neither
              rank : genes with a peak ranked by that peak's score (1 = strongest),
                     separately at the TSS and the TES.
[5] controls  for each R-loop class, the same number of 'neither' genes drawn from the same
              GRO-seq DECILE (silent genes form their own stratum; deciles are finer than
              the Q1-Q4 groups, so controls are transcribed at a similar level) AND the same
              gene-length decile (fixed random seed). Printed medians show whether the
              matching worked; a warning is printed if > 10% could not be matched.
[6] outputs   + a histogram of peak summit positions around the TSS / TES: if R-loops sit
              at a preferred position, the histogram has a clear peak; if it is flat, the
              peaks fall anywhere in the region.
[7] profiles  gene profiles centred on the TSS and the TES (+/- 3 kb, 50 bp bins, strand-
              aware): each R-loop class (solid) next to its matched controls (dashed), for
              the untreated and the RNase H-treated sample on the same y-axis.
              y = log2(mean signal / genome background), so 0 = background; the shaded
              band is the 95% confidence interval across genes. Real R-loop genes should
              sit above their controls in the untreated row and close to them after
              RNase H.

Outputs (prefix --out)
----------------------
  <out>_peaks.bed               chrom start end name fold_enrichment . summit -log10(q)
                                (MACS3 peaks after the mask filter)
  <out>_genes_all.tsv           every gene: group, peak scores, summit offsets, ranks, class
  <out>_rank_tss.tsv / _rank_tes.tsv   R-loop-positive genes, strongest first
  <out>_<class>.bed             tss_only, tes_only, tss_tes_both genes (BED6, TSS..TES)
  <out>_<class>_controls.bed    their matched control genes
  <out>_summits.png / .svg      summit-position histograms (Arial)
  <out>_profile.png / .svg      TSS / TES gene profiles: R-loop classes vs matched controls
  <out>_profile.tsv             the numbers behind the profile (mean, CI, genes per bin)
"""

import argparse

import numpy as np
import pandas as pd
import pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]   # Arial if installed
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
BIN = 10              # bp per signal bin
PEAK_BIN = 100        # bp per bin (threshold caller; broadPeak summits)
SMOOTH = 5            # threshold caller: bins averaged (centred) = 500 bp
HIGH_DIFF = 1.0       # threshold caller: enriched if U' - T' >= 1 background unit ...
HIGH_RATIO = 2.0      # ... and U' >= 2 x T'
MAX_GAP = 1           # threshold caller: merge enriched bins separated by <= 1 bin (100 bp)
MIN_PEAK_BP = 300     # threshold caller: drop shorter peaks
MASK_MAX_FRAC = 0.5   # drop MACS3 peaks more than 50% inside the RNase H artefact mask
MIN_UNMASKED = 0.5    # a 100 bp bin needs >= 50% unmasked 10 bp bins
MIN_READS = 10        # GRO-seq: fewer reads = silent (same as plot_all_genes_expression.py)
GROUPS = ["silent", "Q1", "Q2", "Q3", "Q4"]
SEED = 1              # control sampling is reproducible
PROF_FLANK = 3000     # profile window: anchor +/- 3 kb
PROF_BIN = 50         # profile bin size (bp)
MIN_GENES = 20        # draw a profile line only with >= 20 genes
CLASS_COLORS = {"tss_only": "#1b9e77", "tes_only": "#2c7fb8", "tss_tes_both": "#7570b3"}


# ---------------------------------------------------------------------------
# [2] Signal
# ---------------------------------------------------------------------------
def load_mask(path):
    m = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    return {c: list(zip(d.start, d.end)) for c, d in m.groupby("chrom")}


def signal(bam_path, mask, name):
    """Per chromosome: 10 bp bins scaled so the genome background = 1; masked bins = NaN."""
    sig, total = {}, 0
    with pysam.AlignmentFile(bam_path) as bam:
        for c in CHROMS:
            nb = bam.get_reference_length(c) // BIN + 1
            mids = [(r.reference_start + r.reference_end) // 2 // BIN for r in bam.fetch(c)
                    if not (r.is_unmapped or r.is_secondary or r.is_duplicate or r.is_qcfail)
                    and r.mapping_quality >= 10]
            cnt = np.bincount(mids, minlength=nb).astype(float)
            for s, e in mask.get(c, []):
                cnt[s // BIN: e // BIN + 1] = np.nan
            total += np.nansum(cnt)
            sig[c] = cnt
    # genome background = median of 1 kb tiles (>= 50% unmasked), in reads per 10 bp bin
    tiles = []
    for v in sig.values():
        t = v[: len(v) // 100 * 100].reshape(-1, 100)
        ok = np.isfinite(t).mean(1) >= MIN_UNMASKED
        tiles.append(np.nanmean(t[ok], axis=1))
    bg = float(np.median(np.concatenate(tiles)))
    # --- Validation: enough reads and a non-zero background
    assert total > 100_000 and bg > 0, f"{name}: too few reads ({int(total):,d}) or zero background"
    print(f"    {name}: {int(total):,d} reads used | background {bg * 100:.2f} reads per kb")
    return {c: v / bg for c, v in sig.items()}


def peak_bins(v):
    """10 bp bins -> 100 bp bins (mean of unmasked), NaN if < 50% unmasked."""
    n = len(v) // 10
    t = v[: n * 10].reshape(n, 10)
    ok = np.isfinite(t).mean(1) >= MIN_UNMASKED
    out = np.full(n, np.nan)
    out[ok] = np.nanmean(t[ok], axis=1)
    return out


def smooth(x):
    """Centred mean over SMOOTH bins, ignoring NaN; NaN stays NaN."""
    s = pd.Series(x).rolling(SMOOTH, center=True, min_periods=1).mean().to_numpy().copy()
    s[~np.isfinite(x)] = np.nan
    return s


def call_peaks(A, B, label):
    """Threshold caller: peaks where A is enriched over B (dict chrom -> 100 bp background-scaled bins)."""
    rows = []
    for c in CHROMS:
        a, b = smooth(A[c]), smooth(B[c])
        hit = (a - b >= HIGH_DIFF) & (a >= HIGH_RATIO * b)           # NaN compares False
        idx = np.flatnonzero(hit)
        if len(idx) == 0:
            continue
        # group enriched bins into runs, allowing gaps of <= MAX_GAP bins
        breaks = np.flatnonzero(np.diff(idx) > MAX_GAP + 1)
        for run in np.split(idx, breaks + 1):
            s, e = run[0], run[-1] + 1                                 # bins [s, e)
            if (e - s) * PEAK_BIN < MIN_PEAK_BP:
                continue
            diff = A[c][s:e] - B[c][s:e]                               # unsmoothed, for the score
            summit = s + int(np.nanargmax(a[s:e] - b[s:e]))
            rows.append((c, s * PEAK_BIN, e * PEAK_BIN, float(np.nanmean(diff)),
                         summit * PEAK_BIN + PEAK_BIN // 2))
    p = pd.DataFrame(rows, columns=["chrom", "start", "end", "score", "summit"])
    p["name"] = [f"{label}_{i + 1}" for i in range(len(p))]
    return p


# ---------------------------------------------------------------------------
# [3] Peaks (MACS3)
# ---------------------------------------------------------------------------
def read_macs(path, U10, T10):
    """
    MACS3 narrowPeak (10 columns) or broadPeak (9 columns) -> DataFrame
    chrom, start, end, name, score (fold enrichment), log10q, summit.
    Peaks > MASK_MAX_FRAC inside the mask (NaN bins in the 10 bp signal) are dropped.
    """
    p = pd.read_csv(path, sep="\t", header=None, comment="#")
    assert p.shape[1] in (9, 10), f"{path}: {p.shape[1]} columns — expected narrowPeak (10) or broadPeak (9)"
    kind = "narrowPeak" if p.shape[1] == 10 else "broadPeak"
    p = p.rename(columns={0: "chrom", 1: "start", 2: "end", 3: "name", 6: "score", 8: "log10q"})
    n_all = len(p)
    p = p[p.chrom.isin(CHROMS)].reset_index(drop=True)
    # --- Validation: coordinates and values make sense
    assert len(p) > 0, f"{path}: no peaks on chrI-V + X (chromosome names?)"
    assert (p.end > p.start).all(), "peak with end <= start"
    assert (p.score > 0).all(), "fold enrichment should be > 0"
    # fraction of each peak inside the mask (masked 10 bp bins are NaN in U10)
    masked = np.array([np.isnan(U10[c][s // BIN: max(e // BIN, s // BIN + 1)]).mean()
                       for c, s, e in zip(p.chrom, p.start, p.end)])
    keep = masked <= MASK_MAX_FRAC
    # summit: MACS3's own (narrowPeak col 10 = offset from start); broadPeak: best U'-T' bin
    if kind == "narrowPeak":
        p["summit"] = p.start + p[9]
    else:
        summ = []
        for c, s, e in zip(p.chrom, p.start, p.end):
            d = U10[c][s // BIN: e // BIN + 1] - T10[c][s // BIN: e // BIN + 1]
            n = max(len(d) // 10, 1)
            d100 = np.array([np.nanmean(x) if np.isfinite(x).any() else -np.inf
                             for x in np.array_split(d, n)])
            summ.append(s + int(np.argmax(d100)) * PEAK_BIN + PEAK_BIN // 2)
        p["summit"] = summ
    print(f"    {kind}: {n_all:,d} peaks -> {len(p):,d} on chrI-V + X -> "
          f"{int(keep.sum()):,d} after dropping {int((~keep).sum()):,d} > {MASK_MAX_FRAC:.0%} masked")
    return p[keep][["chrom", "start", "end", "name", "score", "log10q", "summit"]].reset_index(drop=True)


# ---------------------------------------------------------------------------
# [4] Peaks -> gene regions
# ---------------------------------------------------------------------------
def best_peak(genes, peaks, anchor, up, down):
    """
    For each gene, the highest-scoring peak overlapping anchor + [up, down] (strand-aware:
    'up' is 5' of the anchor). Returns score (NaN if none) and the summit offset from the
    anchor in transcript direction (+ = downstream).
    """
    score = np.full(len(genes), np.nan)
    offset = np.full(len(genes), np.nan)
    by_chrom = {c: d.sort_values("start").reset_index(drop=True) for c, d in peaks.groupby("chrom")}
    for i, g in enumerate(genes.itertuples(index=False)):
        p = by_chrom.get(g.chrom)
        if p is None:
            continue
        x = getattr(g, anchor)
        lo, hi = (x + up, x + down) if g.strand == "+" else (x - down, x - up)
        # peaks overlapping [lo, hi): start < hi and end > lo
        cand = p[(p.start < hi) & (p.end > lo)]
        if len(cand):
            best = cand.loc[cand.score.idxmax()]
            score[i] = best.score
            offset[i] = (best.summit - x) if g.strand == "+" else (x - best.summit)
    return score, offset


# ---------------------------------------------------------------------------
# [5] Matched controls
# ---------------------------------------------------------------------------
def matched_controls(g, cls, rng):
    """Same number of 'neither' genes as in class cls, matched on GRO-seq decile + length decile."""
    want = g[g.tss_tes_class == cls]
    pool = g[g.tss_tes_class == "neither"]
    picked, short = [], 0
    for (eb, lb), n in want.groupby(["expr_bin", "len_bin"], observed=True).size().items():
        avail = pool[(pool.expr_bin == eb) & (pool.len_bin == lb)]
        k = min(n, len(avail))
        short += n - k
        if k:
            picked.append(avail.sample(k, random_state=rng))
    ctrl = pd.concat(picked) if picked else pool.iloc[:0]
    return ctrl, short


# ---------------------------------------------------------------------------
# [7] Gene profiles
# ---------------------------------------------------------------------------
def profile_matrix(sig, genes, anchor):
    """
    Genes x bins matrix of background-scaled signal around the anchor (TSS or TES):
    anchor +/- PROF_FLANK in PROF_BIN bins, built from the 10 bp signal bins (NaN-aware
    means; masked or off-chromosome bins stay NaN). Minus-strand rows are flipped so every
    row reads 5' -> 3' (left = upstream).
    """
    nb10 = 2 * PROF_FLANK // BIN                     # 10 bp bins in the window
    per = PROF_BIN // BIN                            # 10 bp bins per profile bin
    M = np.full((len(genes), nb10 // per), np.nan)
    for i, g in enumerate(genes.itertuples(index=False)):
        v = sig[g.chrom]
        x0 = (getattr(g, anchor) - PROF_FLANK) // BIN
        w = np.full(nb10, np.nan)
        lo, hi = max(x0, 0), min(x0 + nb10, len(v))
        if hi > lo:
            w[lo - x0: hi - x0] = v[lo:hi]
        w = w.reshape(-1, per)
        ok = np.isfinite(w).any(1)
        row = np.full(len(w), np.nan)
        row[ok] = np.nanmean(w[ok], axis=1)
        M[i] = row[::-1] if g.strand == "-" else row
    return M


def summarise(M):
    """Per bin: mean, 95% CI (mean +/- 1.96 SEM) and genes with data, NaN-aware."""
    n = np.isfinite(M).sum(0)
    mean = np.nanmean(M, 0)
    sem = np.nanstd(M, 0) / np.sqrt(np.maximum(n, 1))
    return mean, mean - 1.96 * sem, mean + 1.96 * sem, n


def bed6(s, path):
    pd.DataFrame({"chrom": s.chrom, "start": np.minimum(s.TSS, s.TES), "end": np.maximum(s.TSS, s.TES),
                  "gene": s.gene, "score": 0, "strand": s.strand}).sort_values(
        ["chrom", "start"]).to_csv(path, sep="\t", index=False, header=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="R-loop genes from called peaks, with matched controls")
    ap.add_argument("--untreated", required=True)
    ap.add_argument("--treated", required=True)
    ap.add_argument("--mask", required=True, help="RNase H artefact BED")
    ap.add_argument("--genes", required=True, help="optimise_genes.py <out>.tsv")
    ap.add_argument("--caller", choices=["macs3", "threshold"], default="macs3",
                    help="macs3 = read --peaks (default); threshold = call peaks here")
    ap.add_argument("--peaks", help="MACS3 _peaks.narrowPeak or _peaks.broadPeak (--caller macs3)")
    ap.add_argument("--ends", choices=["opt", "annot"], default="opt",
                    help="gene ends: opt = GRO-seq-optimised (default), annot = annotated")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--promoter", default="-1000,2000",
                    help="promoter region around the TSS, 'up,down' in bp (default -1000,2000)")
    ap.add_argument("--terminal", default="-2000,2000",
                    help="terminal region around the TES, 'up,down' in bp (default -2000,2000)")
    a = ap.parse_args()
    P_UP, P_DN = (int(x) for x in a.promoter.split(","))
    T_UP, T_DN = (int(x) for x in a.terminal.split(","))
    assert P_UP < P_DN and T_UP < T_DN, "--promoter / --terminal must be 'up,down' with up < down"

    # [1] genes and GRO-seq groups
    g = pd.read_csv(a.genes, sep="\t")
    need = {"chrom", "gene", "strand", "TSS", "TES", "TSS_annot", "TES_annot", "gro_reads"}
    assert need <= set(g.columns), f"missing columns {need - set(g.columns)} — run optimise_genes.py"
    g = g[g.chrom.isin(CHROMS)].reset_index(drop=True)
    # gene ends used from here on (regions, lengths, profiles, BEDs)
    if a.ends == "annot":
        g["TSS_opt"], g["TES_opt"] = g.TSS, g.TES          # keep the optimised ends for reference
        g["TSS"], g["TES"] = g.TSS_annot, g.TES_annot
    print(f"[1] gene ends: {'annotated (TSS_annot / TES_annot)' if a.ends == 'annot' else 'GRO-seq-optimised (TSS / TES)'}"
          f" | genes whose optimised ends differ from the annotation: "
          f"{int(((g.get('TSS_opt', g.TSS) != g.TSS_annot) | (g.get('TES_opt', g.TES) != g.TES_annot)).sum()):,d}")
    # --- Validation: TES lies 3' of TSS for every gene with the chosen ends
    bad = ((g.strand == "+") & (g.TES <= g.TSS)) | ((g.strand == "-") & (g.TES >= g.TSS))
    assert not bad.any(), f"{int(bad.sum())} genes have TES not 3' of TSS with --ends {a.ends}"
    g["gro_per_kb"] = g.gro_reads / ((g.TES_annot - g.TSS_annot).abs() / 1000)
    expressed = g.gro_reads >= MIN_READS
    g["group"] = "silent"
    g.loc[expressed, "group"] = pd.qcut(g.loc[expressed, "gro_per_kb"], 4, labels=GROUPS[1:]).astype(str)
    # matching strata: GRO-seq decile among expressed genes (silent = its own stratum)
    g["expr_bin"] = "silent"
    g.loc[expressed, "expr_bin"] = "d" + pd.qcut(g.loc[expressed, "gro_per_kb"], 10,
                                                 labels=False, duplicates="drop").astype(str)
    g["length"] = (g.TES - g.TSS).abs()
    g["len_bin"] = pd.qcut(g.length, 10, labels=False, duplicates="drop")
    print(f"[1] genes: {len(g):,d} | " + ", ".join(f"{k} {v:,d}" for k, v in
                                              g.group.value_counts().reindex(GROUPS).items()))

    # [2] signal
    print("[2] signal (background = 1)")
    mask = load_mask(a.mask)
    U10 = signal(a.untreated, mask, "untreated")
    T10 = signal(a.treated, mask, "treated")
    # (U10 / T10 are used for the mask filter and broadPeak summits in [3] and the profiles in [7])

    # [3] peaks
    if a.caller == "macs3":
        assert a.peaks, "--caller macs3 needs --peaks (MACS3 narrowPeak / broadPeak)"
        print(f"[3] MACS3 peaks: {a.peaks}")
        peaks = read_macs(a.peaks, U10, T10)
        score_name = "fold enrichment"
    else:
        print(f"[3] threshold caller: {PEAK_BIN} bp bins, {SMOOTH * PEAK_BIN} bp smoothing, "
              f"U'-T' >= {HIGH_DIFF:g} and U' >= {HIGH_RATIO:g} x T', >= {MIN_PEAK_BP} bp")
        U = {c: peak_bins(U10[c]) for c in CHROMS}
        T = {c: peak_bins(T10[c]) for c in CHROMS}
        peaks = call_peaks(U, T, "rloop")
        swapped = call_peaks(T, U, "swap")
        peaks["log10q"] = np.nan                                   # no q-values from this caller
        del U, T
        # --- Checkpoint: empirical false-discovery estimate
        print(f"    swapped (treated > untreated) peaks: {len(swapped):,d} | empirical FDR ~ "
              f"{len(swapped) / max(len(peaks), 1):.1%}")
        if len(swapped) > 0.2 * len(peaks):
            print("    WARNING: many swapped peaks (> 20%) — calls are noisy")
        score_name = "mean U'-T'"
    # --- Checkpoint: peak count, sizes, strength
    assert len(peaks) > 0, "no peaks (after the mask filter)"
    width = peaks.end - peaks.start
    print(f"    peaks used: {len(peaks):,d} | width median {int(width.median()):,d} bp "
          f"(min {int(width.min())}, max {int(width.max()):,d}) | {width.sum() / 1e6:.2f} Mb covered")
    print(f"    {score_name}: median {peaks.score.median():.2f} (min {peaks.score.min():.2f}, "
          f"max {peaks.score.max():.2f})"
          + (f" | -log10 q: median {peaks.log10q.median():.1f}" if a.caller == "macs3" else ""))
    print("    peaks per chromosome: " + ", ".join(f"{c} {n:,d}" for c, n in
                                                     peaks.chrom.value_counts().reindex(CHROMS).fillna(0).astype(int).items()))
    # col 8 = -log10 q (MACS3) or '.' (threshold caller has no q-values)
    peaks.assign(dot=".")[["chrom", "start", "end", "name", "score", "dot", "summit", "log10q"]].round(
        {"score": 3, "log10q": 2}).to_csv(f"{a.out}_peaks.bed", sep="\t", index=False, header=False,
                                          na_rep=".")

    # [4] peaks -> genes
    print(f"[4] promoter = TSS {P_UP:+,d}..{P_DN:+,d} bp | terminal = TES {T_UP:+,d}..{T_DN:+,d} bp")
    g["tss_peak_score"], g["tss_summit_offset"] = best_peak(g, peaks, "TSS", P_UP, P_DN)
    g["tes_peak_score"], g["tes_summit_offset"] = best_peak(g, peaks, "TES", T_UP, T_DN)
    p, t = g.tss_peak_score.notna(), g.tes_peak_score.notna()
    g["tss_tes_class"] = np.select([p & t, p & ~t, ~p & t], ["tss_tes_both", "tss_only", "tes_only"],
                                   default="neither")
    for end in ("tss", "tes"):
        g[f"{end}_rank"] = g[f"{end}_peak_score"].rank(ascending=False, method="min")
    # TSS and TES regions overlap in short genes: one peak can then count at both ends
    g["regions_overlap"] = g.length < (P_DN - T_UP)
    # --- Checkpoint: classes overall and per GRO-seq group (R-loop genes should rise with transcription)
    print(pd.crosstab(g.group, g.tss_tes_class).reindex(GROUPS).to_string())
    both_short = (g.tss_tes_class == "tss_tes_both") & g.regions_overlap
    print(f"    tss_tes_both genes whose regions overlap (short genes): {int(both_short.sum()):,d}")

    # [5] matched controls
    print("[5] matched controls (same GRO-seq decile and length decile, 'neither' genes)")
    rng = np.random.RandomState(SEED)
    g["control_for"] = ""
    for cls in ("tss_only", "tes_only", "tss_tes_both"):
        want = g[g.tss_tes_class == cls]
        ctrl, short = matched_controls(g, cls, rng)
        g.loc[ctrl.index, "control_for"] = (g.loc[ctrl.index, "control_for"] + "," + cls).str.strip(",")
        # --- Validation: the controls look like the R-loop genes in transcription and length
        print(f"    {cls}: {len(want):,d} genes, {len(ctrl):,d} controls"
              + (f" ({short} could not be matched)" if short else "")
              + f" | median GRO reads/kb {want.gro_per_kb.median():.0f} vs {ctrl.gro_per_kb.median():.0f}"
              + f" | median length {want.length.median():,.0f} vs {ctrl.length.median():,.0f} bp")
        if short > 0.1 * max(len(want), 1):
            print(f"      WARNING: {short} of {len(want)} {cls} genes had no unused match — "
                  "too few R-loop-negative genes at that transcription level")
        bed6(want, f"{a.out}_{cls}.bed")
        bed6(ctrl, f"{a.out}_{cls}_controls.bed")

    # [6] outputs
    g.drop(columns=["len_bin", "expr_bin"]).to_csv(f"{a.out}_genes_all.tsv", sep="\t", index=False)
    for end in ("tss", "tes"):
        g.dropna(subset=[f"{end}_peak_score"]).sort_values(f"{end}_peak_score", ascending=False).drop(
            columns=["len_bin", "expr_bin"]).to_csv(f"{a.out}_rank_{end}.tsv", sep="\t", index=False)

    # summit-position histograms: where inside the region do the peaks sit?
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    panels = [(axes[0], "tss", "TSS", P_UP, P_DN, ["tss_only", "tss_tes_both"]),
              (axes[1], "tes", "TES", T_UP, T_DN, ["tes_only", "tss_tes_both"])]
    for ax, end, name, up, dn, classes in panels:
        off = g.loc[g.tss_tes_class.isin(classes), f"{end}_summit_offset"].dropna()
        ax.hist(off, bins=np.arange(up - 500, dn + 600, 100), color="#2c7fb8")
        ax.axvline(0, color="black", lw=0.8, ls=":")
        ax.axvspan(up, dn, color="grey", alpha=0.08, lw=0)
        ax.set_xlabel(f"Peak summit position relative to {name} (bp, + = downstream; shaded = region)")
        ax.set_ylabel("Genes (100 bp bins)")
        ax.set_title(f"{' + '.join(classes)} genes at the {name} (n = {len(off):,d})")
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_summits.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    # [7] gene profiles: R-loop classes vs their matched controls, TSS and TES
    print(f"[7] gene profiles: anchor +/- {PROF_FLANK // 1000} kb, {PROF_BIN} bp bins")
    x = np.arange(-PROF_FLANK, PROF_FLANK, PROF_BIN) + PROF_BIN / 2      # bin centres (bp)
    log2 = lambda v: np.log2(np.clip(v, 1e-3, None))                     # 0 = background
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey=True)
    rows = []
    for col, (anchor, classes) in enumerate([("TSS", ["tss_only", "tss_tes_both"]),
                                             ("TES", ["tes_only", "tss_tes_both"])]):
        for r, (lib, sig) in enumerate([("untreated", U10), ("RNase H-treated", T10)]):
            ax = axes[r, col]
            for cls in classes:
                for kind, sel, ls in (("R-loop", g.tss_tes_class == cls, "-"),
                                      ("controls", g.control_for.str.contains(cls), "--")):
                    sub = g[sel]
                    if len(sub) < MIN_GENES:
                        print(f"    {anchor} {lib}: {cls} {kind} has {len(sub)} genes (< {MIN_GENES}) — not drawn")
                        continue
                    mean, lo, hi, n = summarise(profile_matrix(sig, sub, anchor))
                    c = CLASS_COLORS[cls]
                    ax.plot(x, log2(mean), color=c, ls=ls, lw=1.6,
                            label=f"{cls} {kind} (n={len(sub):,d})")
                    ax.fill_between(x, log2(lo), log2(hi), color=c, alpha=0.12, lw=0)
                    rows.append(pd.DataFrame({"anchor": anchor, "library": lib, "class": cls,
                                              "set": kind, "bin_centre_bp": x, "mean_fold": mean,
                                              "ci_low": lo, "ci_high": hi, "n_genes": n}))
            ax.axvline(0, color="grey", lw=0.8, ls=":")
            ax.axhline(0, color="grey", lw=0.8)
            ax.set_xticks([-PROF_FLANK, -PROF_FLANK // 2, 0, PROF_FLANK // 2, PROF_FLANK])
            ax.set_xticklabels([f"-{PROF_FLANK / 1000:g} kb", f"-{PROF_FLANK / 2000:g} kb", anchor,
                                f"+{PROF_FLANK / 2000:g} kb", f"+{PROF_FLANK / 1000:g} kb"])
            ax.set_title(f"{lib}, centred on {anchor}")
            ax.spines[["top", "right"]].set_visible(False)
            if col == 0:
                ax.set_ylabel("R-loop signal, log2(fold over genome background)")
            if r == 1:
                ax.set_xlabel(f"Distance from {anchor} (bp, strand-aware, {PROF_BIN} bp bins)")
            if r == 0:
                ax.legend(fontsize=8, frameon=False, loc="upper right")
    # --- Validation: at least one line was drawn
    assert rows, f"no class or control set had >= {MIN_GENES} genes — nothing to plot"
    fig.suptitle("Gene profiles: R-loop genes (solid) vs matched controls (dashed); "
                 "shaded = 95% CI", fontsize=11)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_profile.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    prof = pd.concat(rows, ignore_index=True)
    prof.to_csv(f"{a.out}_profile.tsv", sep="\t", index=False, float_format="%.4g")
    # --- Checkpoint: signal at the anchor (+/- 500 bp), R-loop genes vs controls
    near = prof[(prof.bin_centre_bp.abs() <= 500)]
    print(near.groupby(["anchor", "library", "class", "set"]).mean_fold.mean().round(2).to_string())
    print(f"[7] saved {a.out}_profile.png/.svg/.tsv")
    print(f"All outputs: {a.out}_peaks.bed, _genes_all.tsv, _rank_tss.tsv, _rank_tes.tsv, "
          f"class and control BEDs, _summits.png/.svg, _profile.png/.svg/.tsv")
    print("Done.")

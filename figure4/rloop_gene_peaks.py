#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
rloop_gene_peaks.py — R-loop genes defined from called PEAKS (untreated vs RNase H), with matched control genes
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
[3] peaks     threshold caller, untreated U' against RNase H-treated T':
              100 bp bins, smoothed over --smooth bp (default 500); a bin is enriched if
              U' - T' >= --min-diff (1) AND U' >= --min-ratio (2) x T'; enriched stretches
              separated by <= --gap bp (500) are merged; peaks shorter than --min-len bp
              (500) or with mean U' - T' below --min-score (1.5) are dropped.
              score  = mean U' - T' over the peak (unsmoothed, background units)
              summit = the 100 bp bin with the highest smoothed U' - T'.
              False-positive check: the same caller with the libraries swapped (treated >
              untreated). Real R-loops are RNase H-sensitive, so these 'reverse peaks'
              estimate noise: empirical FDR = swapped peaks / real peaks.
              --scan: try a grid of settings, print peaks / FDR / widths per setting
              (and the fraction of --ref-peaks recovered, if given), save <out>_scan.tsv
              and stop. Use it to choose the settings, then run without --scan.
[4] genes     promoter region = TSS -1 kb .. +2 kb, terminal region = TES -2 kb .. +2 kb
              (strand-aware, set by --promoter / --terminal). A gene's region is R-loop
              positive if any peak overlaps it; its best peak (highest score) is kept, with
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
[8] genomic   where the R-loop peaks lie: every 100 bp of the genome gets one label,
    location  promoter > terminal > gene body > intergenic (first match wins). Narrow
              windows of their own (--pie-promoter / --pie-terminal, default TSS / TES
              +/-500 bp; the wide [4] windows cover most of the compact worm genome) and
              TSS..TES as the gene body. Pie 1 = % of peaks, each counted once at its
              summit; pie 2 = % of the (unmasked) genome per label, i.e. what you would
              expect by chance. Enrichment = pie 1 / pie 2.
              (Same idea as the genomic distribution of DRIP peaks vs the genome in
              Sanz et al. 2016, Mol Cell, Fig. 1.)

Outputs (prefix --out)
----------------------
  <out>_peaks.bed               chrom start end name score(mean U'-T') . summit
  <out>_scan.tsv                (--scan only) settings grid: peaks, FDR, widths
  <out>_genes_all.tsv           every gene: group, peak scores, summit offsets, ranks, class
  <out>_rank_tss.tsv / _rank_tes.tsv   R-loop-positive genes, strongest first
  <out>_<class>.bed             tss_only, tes_only, tss_tes_both genes (BED6, TSS..TES)
  <out>_<class>_controls.bed    their matched control genes
  <out>_summits.png / .svg      summit-position histograms (Arial)
  <out>_profile.png / .svg      TSS / TES gene profiles: R-loop classes vs matched controls
  <out>_profile.tsv             the numbers behind the profile (mean, CI, genes per bin)
  <out>_location_pie.png / .svg  peaks vs genome: promoter / terminal / gene body / intergenic
  <out>_location.tsv            the numbers behind the pies (bp, %, enrichment)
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
PEAK_BIN = 100        # bp per peak-calling bin
# threshold-caller defaults (all settable on the command line; --scan tries a grid)
DEF = dict(smooth=500,     # bp averaged (centred) before testing; odd number of 100 bp bins
           gap=500,        # merge enriched stretches separated by <= this many bp
           min_len=500,    # drop peaks shorter than this (bp)
           min_score=1.5,  # drop peaks whose mean U'-T' (unsmoothed) is below this
           min_diff=1.0,   # a bin is enriched if U'-T' >= min_diff ...
           min_ratio=2.0)  # ... and U' >= min_ratio x T'
MIN_UNMASKED = 0.5    # a 100 bp bin needs >= 50% unmasked 10 bp bins
MIN_READS = 10        # GRO-seq: fewer reads = silent (same as plot_all_genes_expression.py)
GROUPS = ["silent", "Q1", "Q2", "Q3", "Q4"]
SEED = 1              # control sampling is reproducible
PROF_FLANK = 3000     # profile window: anchor +/- 3 kb
PROF_BIN = 50         # profile bin size (bp)
MIN_GENES = 20        # draw a profile line only with >= 20 genes
CLASS_COLORS = {"tss_only": "#1b9e77", "tes_only": "#2c7fb8", "tss_tes_both": "#7570b3"}
# classes whose matched controls are NOT drawn in the profile figure (still in the BEDs / .bb)
NO_CONTROL_LINE = {"tss_only", "tes_only"}
# genomic-location labels, in priority order (a 100 bp bin gets the first label that applies)
LOCATIONS = ["promoter", "terminal", "gene body", "intergenic"]
LOC_COLORS = ["#1b9e77", "#2c7fb8", "#fdae61", "#bdbdbd"]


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


# ---------------------------------------------------------------------------
# [3] Peaks (threshold caller)
# ---------------------------------------------------------------------------
def peak_bins(v):
    """10 bp bins -> 100 bp bins (mean of unmasked), NaN if < 50% unmasked."""
    n = len(v) // 10
    t = v[: n * 10].reshape(n, 10)
    ok = np.isfinite(t).mean(1) >= MIN_UNMASKED
    out = np.full(n, np.nan)
    out[ok] = np.nanmean(t[ok], axis=1)
    return out


def smooth(x, width_bp):
    """Centred mean over width_bp (an odd number of 100 bp bins), ignoring NaN; NaN stays NaN."""
    w = width_bp // PEAK_BIN
    s = pd.Series(x).rolling(w, center=True, min_periods=1).mean().to_numpy().copy()
    s[~np.isfinite(x)] = np.nan
    return s


def call_peaks(A, B, label, P, smoothed=None):
    """
    Threshold caller: peaks where A is enriched over B (dict chrom -> 100 bp background-
    scaled bins), with settings P (dict like DEF). smoothed = optional precomputed
    {chrom: (a_smoothed, b_smoothed)} so a settings scan smooths each width only once.
    """
    rows = []
    gap_bins = P["gap"] // PEAK_BIN
    for c in CHROMS:
        a, b = smoothed[c] if smoothed else (smooth(A[c], P["smooth"]), smooth(B[c], P["smooth"]))
        hit = (a - b >= P["min_diff"]) & (a >= P["min_ratio"] * b)    # NaN compares False
        idx = np.flatnonzero(hit)
        if len(idx) == 0:
            continue
        # group enriched bins into runs, allowing gaps of <= gap_bins bins
        breaks = np.flatnonzero(np.diff(idx) > gap_bins + 1)
        for run in np.split(idx, breaks + 1):
            s, e = run[0], run[-1] + 1                                 # bins [s, e)
            if (e - s) * PEAK_BIN < P["min_len"]:
                continue
            score = float(np.nanmean(A[c][s:e] - B[c][s:e]))           # unsmoothed, for the score
            if not score >= P["min_score"]:                           # also drops NaN scores
                continue
            summit = s + int(np.nanargmax(a[s:e] - b[s:e]))
            rows.append((c, s * PEAK_BIN, e * PEAK_BIN, score, summit * PEAK_BIN + PEAK_BIN // 2))
    p = pd.DataFrame(rows, columns=["chrom", "start", "end", "score", "summit"])
    p["name"] = [f"{label}_{i + 1}" for i in range(len(p))]
    return p


def overlap_fraction(query, ref):
    """Fraction of ref peaks overlapped (>= 1 bp) by any query peak."""
    if len(ref) == 0:
        return np.nan
    hit = 0
    q = {c: d.sort_values("start") for c, d in query.groupby("chrom")}
    for c, d in ref.groupby("chrom"):
        if c not in q:
            continue
        qs, qe = q[c].start.to_numpy(), q[c].end.to_numpy()
        i = np.searchsorted(qs, d.end.to_numpy())                     # query peaks starting before ref end
        prev_end = np.maximum.accumulate(qe) if len(qe) else qe
        hit += int(sum(prev_end[k - 1] > st for k, st in zip(i, d.start.to_numpy()) if k > 0))
    return hit / len(ref)


def scan(U, T, out, ref=None):
    """
    Try a grid of threshold settings; for each, peaks, swapped-sample FDR, widths and
    (if --ref-peaks is given) the fraction of those reference peaks recovered. Writes <out>_scan.tsv.
    """
    grid = dict(smooth=[300, 500, 900], gap=[100, 500, 1000], min_len=[300, 500, 1000],
                min_score=[0.0, 1.5, 2.0])
    rows = []
    for sm in grid["smooth"]:
        sU = {c: (smooth(U[c], sm), smooth(T[c], sm)) for c in CHROMS}   # untreated vs treated
        sT = {c: (sU[c][1], sU[c][0]) for c in CHROMS}                      # swapped
        for gp in grid["gap"]:
            for ml in grid["min_len"]:
                for ms in grid["min_score"]:
                    P = dict(DEF, smooth=sm, gap=gp, min_len=ml, min_score=ms)
                    pk = call_peaks(U, T, "r", P, smoothed=sU)
                    sw = call_peaks(T, U, "s", P, smoothed=sT)
                    w = pk.end - pk.start
                    rows.append(dict(smooth=sm, gap=gp, min_len=ml, min_score=ms, peaks=len(pk),
                                     swapped=len(sw), fdr=len(sw) / max(len(pk), 1),
                                     median_width=int(w.median()) if len(pk) else 0,
                                     Mb_covered=round(w.sum() / 1e6, 2),
                                     ref_recovered=overlap_fraction(pk, ref) if ref is not None else np.nan))
        print(f"    smoothing {sm} bp done")
    t = pd.DataFrame(rows)
    t.to_csv(f"{out}_scan.tsv", sep="\t", index=False, float_format="%.3f")
    cur = (t.smooth == DEF["smooth"]) & (t.gap == DEF["gap"]) & (t.min_len == DEF["min_len"]) & (t.min_score == DEF["min_score"])
    t["default"] = np.where(cur, "<- default", "")
    print(t.sort_values(["fdr", "peaks"], ascending=[True, False]).to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"[scan] saved {out}_scan.tsv  (pick: FDR <= 0.05, most peaks, high ref_recovered; "
          f"then check that setting in the browser)")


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


def location_labels(g, chrom_bins, p_up, p_dn, t_up, t_dn):
    """Per chromosome: one label per 100 bp bin (index into LOCATIONS).

    Bins are painted from the lowest to the highest priority, so later paints win:
    intergenic (everywhere) -> gene body (TSS..TES) -> terminal (TES window) -> promoter
    (TSS window). Windows are strand-aware: for a minus-strand gene 'upstream' is to the right.
    """
    lab = {c: np.full(n, 3, dtype=np.int8) for c, n in chrom_bins.items()}   # 3 = intergenic

    def paint(chrom, lo, hi, code):
        n = len(lab[chrom])
        b0, b1 = max(lo, 0) // PEAK_BIN, min(-(-hi // PEAK_BIN), n)       # bins touching [lo, hi)
        if b1 > b0:
            lab[chrom][b0:b1] = code

    def window(anchor, strand, up, dn):
        # genomic [start, end) of the window 'up..dn' bp around anchor, 5'->3' of the gene
        return (anchor + up, anchor + dn) if strand == "+" else (anchor - dn, anchor - up)

    for r in g.itertuples():                                                 # 2 = gene body
        paint(r.chrom, min(r.TSS, r.TES), max(r.TSS, r.TES), 2)
    for r in g.itertuples():                                                 # 1 = terminal
        paint(r.chrom, *window(r.TES, r.strand, t_up, t_dn), 1)
    for r in g.itertuples():                                                 # 0 = promoter
        paint(r.chrom, *window(r.TSS, r.strand, p_up, p_dn), 0)
    return lab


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
    ap.add_argument("--smooth", type=int, default=DEF["smooth"], help="smoothing width, bp (odd x 100; default 500)")
    ap.add_argument("--gap", type=int, default=DEF["gap"], help="merge gaps up to this many bp (default 500)")
    ap.add_argument("--min-len", type=int, default=DEF["min_len"], help="minimum peak length, bp (default 500)")
    ap.add_argument("--min-score", type=float, default=DEF["min_score"], help="minimum mean U'-T' (default 1.5)")
    ap.add_argument("--min-diff", type=float, default=DEF["min_diff"], help="bin rule: U'-T' >= this (default 1)")
    ap.add_argument("--min-ratio", type=float, default=DEF["min_ratio"], help="bin rule: U' >= this x T' (default 2)")
    ap.add_argument("--scan", action="store_true", help="try a grid of settings, save <out>_scan.tsv and stop")
    ap.add_argument("--ref-peaks", help="optional BED of reference peaks: --scan reports the fraction recovered")
    ap.add_argument("--ends", choices=["opt", "annot"], default="opt",
                    help="gene ends: opt = GRO-seq-optimised (default), annot = annotated")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--promoter", default="-1000,2000",
                    help="promoter region around the TSS, 'up,down' in bp (default -1000,2000)")
    ap.add_argument("--terminal", default="-2000,2000",
                    help="terminal region around the TES, 'up,down' in bp (default -2000,2000)")
    ap.add_argument("--pie-promoter", default="-500,500",
                    help="promoter for the location pie only, 'up,down' bp around the TSS (default -500,500)")
    ap.add_argument("--pie-terminal", default="-500,500",
                    help="terminal for the location pie only, 'up,down' bp around the TES (default -500,500)")
    a = ap.parse_args()
    P_UP, P_DN = (int(x) for x in a.promoter.split(","))
    T_UP, T_DN = (int(x) for x in a.terminal.split(","))
    assert P_UP < P_DN and T_UP < T_DN, "--promoter / --terminal must be 'up,down' with up < down"
    # narrow windows for the location pie [8] only (the wide ones above stay for the gene classes)
    PP_UP, PP_DN = (int(x) for x in a.pie_promoter.split(","))
    PT_UP, PT_DN = (int(x) for x in a.pie_terminal.split(","))
    assert PP_UP < PP_DN and PT_UP < PT_DN, "--pie-promoter / --pie-terminal must be 'up,down' with up < down"
    P = dict(smooth=a.smooth, gap=a.gap, min_len=a.min_len, min_score=a.min_score,
             min_diff=a.min_diff, min_ratio=a.min_ratio)
    # --- Validation: settings fit the 100 bp bins
    assert a.smooth >= 100 and a.smooth % 200 == 100, "--smooth must be an odd multiple of 100 bp (100, 300, 500, ...)"
    assert a.gap >= 0 and a.gap % 100 == 0, "--gap must be a multiple of 100 bp"
    assert a.min_len >= 100 and a.min_ratio >= 1 and a.min_diff > 0, "check --min-len / --min-ratio / --min-diff"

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
    # (U10 / T10 are also used for the profiles in [7])

    # [3] peaks (threshold caller)
    U = {c: peak_bins(U10[c]) for c in CHROMS}
    T = {c: peak_bins(T10[c]) for c in CHROMS}
    if a.scan:
        print("[3] scan of threshold settings")
        ref = None
        if a.ref_peaks:
            ref = pd.read_csv(a.ref_peaks, sep="\t", header=None, usecols=[0, 1, 2], comment="#",
                              names=["chrom", "start", "end"])
            ref = ref[ref.chrom.isin(CHROMS)]
            print(f"    reference peaks: {len(ref):,d} from {a.ref_peaks}")
        scan(U, T, a.out, ref)
        raise SystemExit(0)
    print(f"[3] threshold caller: {PEAK_BIN} bp bins, {a.smooth} bp smoothing | bin rule: "
          f"U'-T' >= {a.min_diff:g} and U' >= {a.min_ratio:g} x T' | merge gaps <= {a.gap} bp | "
          f"peaks >= {a.min_len} bp with mean U'-T' >= {a.min_score:g}")
    peaks = call_peaks(U, T, "rloop", P)
    swapped = call_peaks(T, U, "swap", P)
    del U, T
    # --- Checkpoint: empirical false-discovery estimate, peak count, sizes, strength
    assert len(peaks) > 0, "no peaks — settings too strict?"
    print(f"    swapped (treated > untreated) peaks: {len(swapped):,d} | empirical FDR ~ "
          f"{len(swapped) / len(peaks):.1%}")
    if len(swapped) > 0.2 * len(peaks):
        print("    WARNING: many swapped peaks (> 20%) — calls are noisy; try --scan")
    width = peaks.end - peaks.start
    print(f"    peaks: {len(peaks):,d} | width median {int(width.median()):,d} bp "
          f"(min {int(width.min())}, max {int(width.max()):,d}) | {width.sum() / 1e6:.2f} Mb covered")
    print(f"    mean U'-T': median {peaks.score.median():.2f} (min {peaks.score.min():.2f}, "
          f"max {peaks.score.max():.2f})")
    print("    peaks per chromosome: " + ", ".join(f"{c} {n:,d}" for c, n in
                                                     peaks.chrom.value_counts().reindex(CHROMS).fillna(0).astype(int).items()))
    peaks.assign(dot=".")[["chrom", "start", "end", "name", "score", "dot", "summit"]].round(
        {"score": 3}).to_csv(f"{a.out}_peaks.bed", sep="\t", index=False, header=False)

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
    fig, axes = plt.subplots(2, 2, figsize=(7, 8), sharey=True)   # narrow: 7 in wide (was 12)
    rows = []
    # Only the single-end classes are drawn: tss_only at the TSS, tes_only at the TES.
    # (tss_tes_both genes are left out of the profile so each panel shows one clean group;
    #  they are still in _genes_all.tsv, the class BEDs and the _genes.bb track.)
    for col, (anchor, classes) in enumerate([("TSS", ["tss_only"]),
                                             ("TES", ["tes_only"])]):
        for r, (lib, sig) in enumerate([("untreated", U10), ("RNase H-treated", T10)]):
            ax = axes[r, col]
            for cls in classes:
                sets = [("R-loop", g.tss_tes_class == cls, "-"),
                        ("controls", g.control_for.str.contains(cls), "--")]
                if cls in NO_CONTROL_LINE:                       # controls not drawn for this class
                    sets = sets[:1]
                for kind, sel, ls in sets:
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
                ax.set_xlabel(f"Distance from {anchor}\n(strand-aware, {PROF_BIN} bp bins)")
            if r == 0:
                ax.legend(fontsize=7, frameon=False, loc="best")   # "best" avoids the curve in narrow panels
    # --- Validation: at least one line was drawn
    assert rows, f"no class or control set had >= {MIN_GENES} genes — nothing to plot"
    fig.suptitle("Gene profiles: TSS-only and TES-only R-loop genes\n"
                 "(shaded = 95% CI)", fontsize=11)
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

    # [8] genomic location of the peaks vs the genome
    # Narrow windows (--pie-promoter / --pie-terminal, default +/-500 bp) so promoter and
    # terminal are a small part of the genome and a real preference can show.
    # Peaks: each peak counted ONCE, by the label at its summit (strongest point), so wide
    # peaks are not split across labels -> pie 1 = % of peaks.
    # Genome: base pairs per label (callable bins only) -> pie 2 = % of genome = chance.
    print(f"[8] genomic location (pie windows: promoter = TSS {PP_UP:+,d}..{PP_DN:+,d} bp, "
          f"terminal = TES {PT_UP:+,d}..{PT_DN:+,d} bp; peaks counted by summit)")
    chrom_bins = {c: len(U10[c]) // 10 for c in CHROMS}                      # 100 bp bins
    lab = location_labels(g, chrom_bins, PP_UP, PP_DN, PT_UP, PT_DN)
    peak_n = np.zeros(len(LOCATIONS))
    genome_bp = np.zeros(len(LOCATIONS))
    for c in CHROMS:
        # expected: only bins where a peak could be called (not masked), so pie 2 is fair
        callable_bins = np.isfinite(peak_bins(U10[c])) & np.isfinite(peak_bins(T10[c]))
        genome_bp += np.bincount(lab[c][callable_bins], minlength=len(LOCATIONS)) * PEAK_BIN
        sb = (peaks.loc[peaks.chrom == c, "summit"].to_numpy() // PEAK_BIN).clip(0, chrom_bins[c] - 1)
        peak_n += np.bincount(lab[c][sb], minlength=len(LOCATIONS))
    loc = pd.DataFrame({"location": LOCATIONS, "peaks": peak_n.astype(int),
                        "genome_bp": genome_bp.astype(int)})
    loc["peak_pct"] = 100 * loc.peaks / loc.peaks.sum()
    loc["genome_pct"] = 100 * loc.genome_bp / loc.genome_bp.sum()
    loc["enrichment"] = loc.peak_pct / loc.genome_pct                      # > 1 = more than chance
    # --- Validation: every peak counted exactly once; percentages add to 100
    assert loc.peaks.sum() == len(peaks), f"{loc.peaks.sum()} summits labelled vs {len(peaks)} peaks"
    assert abs(loc.peak_pct.sum() - 100) < 1e-6 and abs(loc.genome_pct.sum() - 100) < 1e-6
    assert (loc.genome_bp > 0).all(), "a location has no genome bp — check gene file / windows"
    print(loc.round(2).to_string(index=False))
    loc.to_csv(f"{a.out}_location.tsv", sep="\t", index=False, float_format="%.3f")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8))
    for ax, col, title in ((axes[0], "peaks", f"R-loop peaks, by summit\n(n = {len(peaks):,d} peaks)"),
                           (axes[1], "genome_bp", f"Genome, expected\n({genome_bp.sum() / 1e6:.1f} Mb unmasked)")):
        ax.pie(loc[col], colors=LOC_COLORS, startangle=90, counterclock=False,
               autopct="%1.1f%%", pctdistance=0.75, wedgeprops=dict(edgecolor="white", lw=1),
               textprops=dict(fontsize=10))
        ax.set_title(title, fontsize=11)
    axes[1].legend([f"{l} ({e:.2f}x)" for l, e in zip(loc.location, loc.enrichment)],
                   title="Location (enrichment over genome)", loc="center left",
                   bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=9, title_fontsize=9)
    fig.suptitle(f"Genomic location of R-loop peaks | promoter = TSS {PP_UP:+,d}..{PP_DN:+,d} bp, "
                 f"terminal = TES {PT_UP:+,d}..{PT_DN:+,d} bp, gene ends: {a.ends}", fontsize=10)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_location_pie.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[8] saved {a.out}_location_pie.png/.svg and _location.tsv")
    print(f"All outputs: {a.out}_peaks.bed, _genes_all.tsv, _rank_tss.tsv, _rank_tes.tsv, "
          f"class and control BEDs, _summits.png/.svg, _profile.png/.svg/.tsv, "
          f"_location_pie.png/.svg, _location.tsv")
    print("Done.")

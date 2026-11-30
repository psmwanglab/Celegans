#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
validation_scatter.py
=================
Scatterplot of C. elegans embryo DRIP-seq signal: untreated vs RNase H-treated.

Why: a true R-loop signal should drop after RNase H digestion, so genomic units
(bins or genes) with real R-loops have untreated > treated. With untreated on
the x-axis (default) they sit BELOW the diagonal (above it with --x treated).
Units on the diagonal carry signal that RNase H does not remove (background,
repeats, mapping artefacts). This is the standard specificity check for DRIP
(e.g. Sanz et al. 2016 Mol Cell; Crossley et al. 2023 Mol Cell, "R-loop-derived
signal must be sensitive to RNase H").

What it does
------------
1. Counts reads in each unit for both BAMs (read midpoint -> unit; MAPQ >= 10;
   no duplicates/secondary/supplementary; chrI-V + X, chrM excluded).
     --unit bins  : genome-wide fixed windows (default 1 kb, --bin)
     --unit genes : gene bodies from the gene BED (21U-RNAs removed by default)
     --unit peaks : peaks from --peaks (validation_scatter.sh calls them with MACS3 on the
                    masked untreated BAM by default), as in the Ascaris
                    01drip-validation scatter (read midpoint in peak ~ bedtools coverage -F 0.5)
     comma lists allowed (bins,genes,peaks); 'both' = bins,genes
2. Normalizes each library to reads per kb per 10M nuclear reads (same scale as
   chrom_profile / gene_profile), so the diagonal = equal signal.
3. Drops units with < --min-reads reads in the two libraries together (noise).
4. Plots, per unit type, one figure with two panels:
     left : untreated (x) vs treated (y), normalised values on LINEAR axes by
            default (--axes log2 for log2(value + 1) axes). Default --style
            density: every unit is a point coloured by its local point density
            (smoothed 2D histogram, densest = 1, densest drawn on top).
            Other styles: hexbin, points. y = x line and the 2-fold lines
     right: distribution of log2(untreated / treated) (pseudocount 1)
   Reports Pearson r and Spearman rho (on log2 values), and % of units that are
   >= 2-fold higher in untreated (RNase H-sensitive) or in treated.
   Optional: --mask BED (e.g. rnaseh_artifacts_10x.bed) -> units overlapping it
   are drawn as red points on top, so you can see where the artefact calls sit.

Outputs (--outdir)
------------------
  celegans_embryo_validation_scatter_<unit>[_<bin>].png + .svg   (+ pdf with --formats all)
  celegans_embryo_validation_scatter_<unit>[_<bin>].tsv   per-unit counts, densities, log2 ratio
"""

import argparse
import os

import numpy as np
import pandas as pd
import pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LogNorm
from scipy.ndimage import gaussian_filter
from scipy.stats import pearsonr, spearmanr

# Figure font: Arial (with a check — matplotlib otherwise falls back silently)
_font_file = font_manager.findfont("Arial", fallback_to_default=True)
if "arial" in os.path.basename(_font_file).lower():
    plt.rcParams["font.family"] = "Arial"
    print(f"[Font] Arial found: {_font_file}")
else:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    print(f"[Font] WARNING: Arial not installed — using {os.path.basename(_font_file)}")
plt.rcParams["svg.fonttype"] = "none"      # SVG text stays editable

NUCLEAR = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
MIN_MAPQ = 10
PSEUDO = 1.0
SAMPLE = "celegans_embryo"
FORMATS = ["png", "svg"]           # project rule: every plot as PNG + SVG
OUTDIR = "."


# =============================================================================
# Helpers
# =============================================================================
def parse_bp(text):
    """'1kb' -> 1000, '500bp' / '500' -> 500, '1mb' -> 1e6."""
    t = text.lower().strip()
    for suf, mul in (("mb", 10**6), ("kb", 10**3), ("bp", 1)):
        if t.endswith(suf):
            return int(float(t[: -len(suf)]) * mul)
    return int(float(t))


def save(fig, name):
    for ext in FORMATS:
        p = f"{OUTDIR}/{name}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
        print(f"    Saved: {p}")
    plt.close(fig)


def keep_read(r):
    return not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate
                or r.mapping_quality < MIN_MAPQ)


def midpoints(bam_path, chrom):
    """Midpoints of usable reads on one chromosome (int array)."""
    out = []
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for r in bam.fetch(chrom):
            if keep_read(r):
                out.append((r.reference_start + r.reference_end) // 2)
    return np.asarray(out, dtype=np.int64)


def load_intervals(path):
    """BED -> {chrom: (starts, ends)} sorted, for overlap tests."""
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"], comment="#")
    return {c: (g["s"].to_numpy(), g["e"].to_numpy()) for c, g in d.sort_values(["c", "s"]).groupby("c")}


def overlaps(iv, chrom, s, e):
    """Boolean array: does [s, e) overlap any interval on chrom?"""
    if chrom not in iv:
        return np.zeros(len(s), bool)
    st, en = iv[chrom]
    i = np.searchsorted(st, e, side="left")          # number of intervals starting before e
    # overlap if any of those ends after s; BED may be unmerged -> running max of ends
    run_max = np.maximum.accumulate(en)
    prev_end = np.where(i > 0, run_max[np.maximum(i - 1, 0)], -1)
    return prev_end > s


# =============================================================================
# Counting
# =============================================================================
def count_units(bams, units):
    """
    units: DataFrame chrom, start, end (non-overlapping NOT required).
    Returns {label: counts array} and {label: total nuclear reads}.
    Counting: read midpoint in [start, end) via sorted midpoints + searchsorted.
    """
    counts = {k: np.zeros(len(units), np.int64) for k in bams}
    totals = {k: 0 for k in bams}
    for c in NUCLEAR:
        idx = np.flatnonzero(units["chrom"].to_numpy() == c)
        for k, b in bams.items():
            mids = np.sort(midpoints(b, c))
            totals[k] += len(mids)
            if len(idx):
                s = units["start"].to_numpy()[idx]
                e = units["end"].to_numpy()[idx]
                counts[k][idx] = np.searchsorted(mids, e, "left") - np.searchsorted(mids, s, "left")
    # --- Validation
    for k in bams:
        assert totals[k] > 0, f"no usable reads in {bams[k]}"
        print(f"    {k}: {totals[k]:,d} usable nuclear reads | {counts[k].sum():,d} in units "
              f"({100 * counts[k].sum() / totals[k]:.1f}%)")
    return counts, totals


def make_bins(chrom_sizes, size):
    rows = []
    for c in NUCLEAR:
        L = chrom_sizes[c]
        st = np.arange(0, L, size)
        rows.append(pd.DataFrame({"chrom": c, "start": st, "end": np.minimum(st + size, L)}))
    b = pd.concat(rows, ignore_index=True)
    b["name"] = b["chrom"] + ":" + b["start"].astype(str)
    return b


def load_genes(path, exclude):
    g = pd.read_csv(path, sep="\t", header=None, comment="#", usecols=range(6),
                    names=["chrom", "start", "end", "name", "score", "strand"])
    g = g[g["chrom"].isin(NUCLEAR)]
    if exclude:
        rx = "|".join(f"(?:{p})" for p in exclude)
        hit = g["name"].str.contains(rx, case=False, regex=True, na=False)
        print(f"    name filter {exclude}: removed {hit.sum():,d}")
        g = g[~hit]
    g = g.assign(L=g["end"] - g["start"]).sort_values("L", ascending=False)
    g = g.drop_duplicates("name").drop(columns="L").sort_values(["chrom", "start"]).reset_index(drop=True)
    assert len(g), "no genes left"
    print(f"    {len(g):,d} genes")
    return g[["chrom", "start", "end", "name", "strand"]]


# =============================================================================
# Point density (for --style density)
# =============================================================================
DENSITY_GRID = 200      # cells per axis for the 2D histogram
DENSITY_SIGMA = 2.0     # Gaussian smoothing of the histogram, in cells


def point_density(x, y):
    """
    Local point density for each point, for a density-coloured scatter.

    How: count points on a DENSITY_GRID x DENSITY_GRID grid spanning ALL points
    (not just the plotted range, which stops at the 99.9th percentile — points
    past it must still be counted), smooth the counts with a Gaussian (DENSITY_SIGMA cells), then give
    each point the smoothed value of the cell it falls in. This is a fast
    approximation of a 2D kernel density estimate (a true KDE is O(n^2) and
    far too slow for ~100,000 genome bins), and it is what density scatters
    in R (ggpointdensity) and Python tutorials do.

    Returns density relative to the densest cell (0-1], same order as x/y.
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    lo, hi = min(x.min(), y.min()), max(x.max(), y.max())   # same grid on both axes
    edges = np.linspace(lo, hi, DENSITY_GRID + 1)
    H, _, _ = np.histogram2d(x, y, bins=[edges, edges])
    # --- Validation: every point landed on the grid
    assert H.sum() == len(x), f"{len(x) - H.sum():.0f} points fell outside the density grid"
    H = gaussian_filter(H, sigma=DENSITY_SIGMA)
    ix = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, DENSITY_GRID - 1)
    iy = np.clip(np.searchsorted(edges, y, side="right") - 1, 0, DENSITY_GRID - 1)
    dens = H[ix, iy] / H.max()
    # --- Validation: one finite, positive density per point
    assert len(dens) == len(x) and np.isfinite(dens).all(), "density lookup failed"
    assert (dens > 0).all(), "a point got zero density (outside the grid?)"
    return dens


# =============================================================================
# Plot
# =============================================================================
# Plot settings (set from the command line)
NORM = "rpk10m"      # 'rpk10m' = reads per kb per 10M (default) | 'cpm' = reads per million per unit
AXES = "linear"      # 'linear' = raw normalized values (default) | 'log2' = log2(value + 1) axes
X_SAMPLE = "untreated" # sample on the x-axis: 'untreated' (default, as in the Ascaris plot) | 'treated'
STYLE = "density"    # 'density' (default) | 'hexbin' | 'points' | 'auto' (points if <= 20,000 units)
HIST = False         # --hist: add the log2(untreated/treated) histogram next to the scatter


def load_peaks(path):
    """MACS broadPeak / narrowPeak / BED -> chrom start end name (nuclear chromosomes only)."""
    d = pd.read_csv(path, sep="\t", header=None, comment="#")
    d = d.iloc[:, :4] if d.shape[1] >= 4 else d.assign(n=[f"peak{i}" for i in range(len(d))])
    d.columns = ["chrom", "start", "end", "name"]
    n0 = len(d)
    d = d[d["chrom"].isin(NUCLEAR)].reset_index(drop=True)
    # --- Validation
    assert len(d), f"no peaks on chrI-V/X in {path}"
    assert (d["end"] > d["start"]).all(), "peak with end <= start"
    w = d["end"] - d["start"]
    print(f"    {len(d):,d} peaks on chrI-V/X (of {n0:,d}); width median {w.median():,.0f} bp "
          f"(range {w.min():,d}-{w.max():,d})")
    return d


def scatter(units, counts, totals, unit_label, file_tag, mask, min_reads, note):
    t = units.copy()
    t["untreated_reads"] = counts["untreated"]
    t["treated_reads"] = counts["treated"]
    kb = (t["end"] - t["start"]) / 1e3
    for k in ("untreated", "treated"):
        t[f"{k}_rpk10m"] = t[f"{k}_reads"] / kb / (totals[k] / 1e7)       # reads per kb per 10M
        t[f"{k}_cpm"] = t[f"{k}_reads"] / (totals[k] / 1e6)              # reads per million (per unit)
    val = {"rpk10m": "reads per kb per 10M", "cpm": "reads per million"}[NORM]
    U, T = t[f"untreated_{NORM}"], t[f"treated_{NORM}"]
    t["log2_untreated"] = np.log2(U + PSEUDO)
    t["log2_treated"] = np.log2(T + PSEUDO)
    t["log2_ratio"] = t["log2_untreated"] - t["log2_treated"]
    t["in_mask"] = False
    if mask is not None:
        for c in NUCLEAR:
            m = (t["chrom"] == c).to_numpy()
            t.loc[m, "in_mask"] = overlaps(mask, c, t.loc[m, "start"].to_numpy(), t.loc[m, "end"].to_numpy())
    keep = (t["untreated_reads"] + t["treated_reads"]) >= min_reads
    print(f"    {unit_label}: {keep.sum():,d} / {len(t):,d} units with >= {min_reads} reads (both libraries together)")
    d = t[keep]
    assert len(d) >= 10, "too few units left — lower --min-reads"

    # ---- statistics (always on log2 values; Pearson on raw values is driven by a few outliers)
    r = pearsonr(d["log2_treated"], d["log2_untreated"])[0]
    rho = spearmanr(d["log2_treated"], d["log2_untreated"]).correlation
    up = (d["log2_ratio"] >= 1).mean() * 100          # untreated >= 2x treated: RNase H-sensitive
    dn = (d["log2_ratio"] <= -1).mean() * 100
    med = d["log2_ratio"].median()
    print(f"    Pearson r (log2) = {r:.3f} | Spearman rho = {rho:.3f} | median log2(untreated/treated) = {med:.2f}")
    print(f"    >= 2-fold higher in untreated: {up:.1f}% | >= 2-fold higher in treated: {dn:.1f}%")
    if mask is not None:
        print(f"    units overlapping the mask: {d['in_mask'].sum():,d}")

    # ---- choose axes
    if AXES == "log2":
        xu, xt = d["log2_untreated"], d["log2_treated"]
        lab = lambda who: f"{who}: log2({val} + 1)"
    else:
        xu, xt = d[f"untreated_{NORM}"], d[f"treated_{NORM}"]
        lab = lambda who: f"{who}: {val}"
    names = {"untreated": "Untreated DRIP", "treated": "RNase H-treated"}
    X, Y = (xt, xu) if X_SAMPLE == "treated" else (xu, xt)
    xn, yn = (("treated", "untreated") if X_SAMPLE == "treated" else ("untreated", "treated"))
    above = "untreated > treated (RNase H-sensitive)" if X_SAMPLE == "treated" else \
            "treated > untreated"

    if HIST:
        fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5.8), gridspec_kw={"width_ratios": [1.15, 1]})
    else:
        fig, ax = plt.subplots(figsize=(6.8, 6.2))
    lo = 0
    hi = max(X.quantile(0.999), Y.quantile(0.999))
    hi = np.ceil(hi + 0.5) if AXES == "log2" else hi * 1.05
    style = STYLE if STYLE != "auto" else ("points" if len(d) <= 20000 else "hexbin")
    print(f"    plot style: {style}")
    if style == "density":
        # colour = local point density; densest points drawn LAST so they sit on top
        dens = point_density(X, Y)
        order = np.argsort(dens)
        sc = ax.scatter(X.to_numpy()[order], Y.to_numpy()[order], c=dens[order], s=6,
                        cmap="viridis", linewidths=0, rasterized=True)
        # rasterized=True: the points become one image inside the SVG, so a 100,000-point
        # SVG stays small and opens quickly; axes, lines and text stay editable vectors
        cb = fig.colorbar(sc, ax=ax, pad=0.01, fraction=0.046)
        cb.set_label("relative point density (densest = 1)")
        print(f"    density: median {np.median(dens):.3f} | "
              f"{(dens >= 0.5).mean() * 100:.1f}% of {unit_label} in the top half of the density range")
    elif style == "hexbin":
        hb = ax.hexbin(X, Y, gridsize=120, extent=(lo, hi, lo, hi), cmap="viridis", norm=LogNorm(),
                       mincnt=1, linewidths=0)
        cb = fig.colorbar(hb, ax=ax, pad=0.01)
        cb.set_label(f"number of {unit_label} per hexagon (log scale)")
    else:
        ax.scatter(X, Y, s=10, alpha=0.4, color="#2b6cb0", linewidths=0, label=f"{unit_label}")
    if mask is not None and d["in_mask"].any():
        mm = d["in_mask"].to_numpy()
        ax.scatter(X[mm], Y[mm], s=6, c="red", alpha=0.7, linewidths=0,
                   label=f"overlaps mask (n={mm.sum():,d})")
    xs = np.linspace(lo, hi, 200)
    ax.plot(xs, xs, color="black", lw=1, label="y = x")
    if AXES == "log2":
        ax.plot(xs, xs + 1, color="grey", lw=0.8, ls="--", label="2-fold")
        ax.plot(xs, xs - 1, color="grey", lw=0.8, ls="--")
    else:
        ax.plot(xs, 2 * xs, color="grey", lw=0.8, ls="--", label="2-fold")
        ax.plot(xs, xs / 2, color="grey", lw=0.8, ls="--")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xlabel(lab(names[xn]))
    ax.set_ylabel(lab(names[yn]))
    ax.set_title(f"C. elegans embryo DRIP — {unit_label} (n = {len(d):,d})\n"
                 f"Pearson r (log2) = {r:.2f}, Spearman ρ = {rho:.2f}\n"
                 f"≥ 2-fold higher in untreated: {up:.1f}% | in treated: {dn:.1f}%", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    if AXES == "linear":
        n_out = int(((X > hi) | (Y > hi)).sum())
        if n_out:
            ax.text(0.98, 0.02, f"{n_out} {'point' if n_out == 1 else 'points'} beyond the axes (top 0.1%)", transform=ax.transAxes,
                    ha="right", va="bottom", fontsize=7, color="grey")

    if HIST:
      bins = np.linspace(d["log2_ratio"].quantile(0.001), d["log2_ratio"].quantile(0.999), 120)
      ax2.hist(d["log2_ratio"], bins=bins, color="#3182bd", alpha=0.8)
      for v, ls in ((0, "-"), (1, "--"), (-1, "--")):
          ax2.axvline(v, color="black" if v == 0 else "grey", lw=1 if v == 0 else 0.8, ls=ls)
      ax2.axvline(med, color="red", lw=1, label=f"median = {med:.2f}")
      ax2.set_xlabel("log2(untreated / RNase H-treated)  (pseudocount 1)")
      ax2.set_ylabel(f"number of {unit_label}")
      ax2.set_title(f"≥ 2-fold higher in untreated: {up:.1f}%  |  in treated: {dn:.1f}%", fontsize=10)
      ax2.legend(frameon=False, fontsize=8)
    if note:
        fig.suptitle(note, fontsize=10, y=1.02)
    extra = ("" if NORM == "rpk10m" else "_cpm") + ("" if AXES == "log2" else "_linear") + \
            ("" if X_SAMPLE == "treated" else "_xuntr") + ("_hist" if HIST else "")
    name = f"{SAMPLE}_validation_scatter_{file_tag}{extra}"
    save(fig, name)
    t.to_csv(f"{OUTDIR}/{name}.tsv", sep="\t", index=False)
    print(f"    Saved: {OUTDIR}/{name}.tsv")


# =============================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Untreated vs RNase H-treated DRIP scatterplot")
    ap.add_argument("--untreated", required=True)
    ap.add_argument("--treated", required=True)
    ap.add_argument("--genome", required=True, help="chrom.sizes")
    ap.add_argument("--unit", default="bins",
                    help="comma-separated: bins, genes, peaks ('both' = bins,genes)")
    ap.add_argument("--peaks", default=None, help="peak file (MACS broadPeak/narrowPeak/BED) for --unit peaks")
    ap.add_argument("--peak-tag", default="", help="added to peak-plot file names, e.g. 'rnasehctrl_broad'")
    ap.add_argument("--norm", choices=["rpk10m", "cpm"], default="rpk10m",
                    help="rpk10m = reads per kb per 10M (default); cpm = reads per million per unit")
    ap.add_argument("--axes", choices=["linear", "log2"], default="linear",
                    help="linear = normalised values on plain axes (default); log2 = log2(value + 1)")
    ap.add_argument("--x", choices=["untreated", "treated"], default="untreated",
                    help="sample on the x-axis: untreated (default; RNase H-sensitive units then "
                         "fall BELOW the diagonal) or treated")
    ap.add_argument("--style", choices=["density", "auto", "hexbin", "points"], default="density",
                    help="density = points coloured by local density (default); hexbin; points; "
                         "auto = points if <= 20,000 units else hexbin")
    ap.add_argument("--hist", action="store_true",
                    help="add the log2(untreated/treated) histogram panel (default: scatter only)")
    ap.add_argument("--bin", default="1kb", help="bin size for --unit bins: e.g. 500bp, 1kb, 5kb")
    ap.add_argument("--genes", default=None, help="gene BED (chrom start end name score strand) for --unit genes")
    ap.add_argument("--exclude", default="^21ur-", help="gene-name regexes, comma-separated; 'none' keeps all")
    ap.add_argument("--min-reads", type=int, default=10, help="min reads in a unit (both libraries summed)")
    ap.add_argument("--mask", default=None, help="BED to highlight (e.g. rnaseh_artifacts_10x.bed); 'none' = off")
    ap.add_argument("--formats", default="png,svg", help="png | png,svg (default) | all")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    OUTDIR = a.outdir
    os.makedirs(OUTDIR, exist_ok=True)
    items = ["png", "svg", "pdf"] if a.formats.lower() == "all" else a.formats.lower().split(",")
    assert set(items) <= {"png", "svg", "pdf"}, f"--formats: unknown {items}"
    FORMATS = ["png"] + [x for x in ("svg", "pdf") if x in items]
    for f in (a.untreated, a.treated, a.genome):
        assert os.path.exists(f), f"not found: {f}"
    for b in (a.untreated, a.treated):
        with pysam.AlignmentFile(b, "rb") as bam:
            assert bam.has_index(), f"{b} has no .bai index (samtools index it)"
    assert a.min_reads >= 0
    sizes = pd.read_csv(a.genome, sep="\t", header=None, usecols=[0, 1], names=["c", "L"])
    chrom_sizes = dict(zip(sizes["c"], sizes["L"]))
    assert set(NUCLEAR) <= set(chrom_sizes), f"{a.genome} lacks {set(NUCLEAR) - set(chrom_sizes)}"

    NORM, AXES, X_SAMPLE, STYLE, HIST = a.norm, a.axes, a.x, a.style, a.hist
    units_wanted = {"both": ["bins", "genes"]}.get(a.unit.lower(), [u.strip() for u in a.unit.lower().split(",") if u.strip()])
    # --- Validation: unit names
    assert units_wanted and set(units_wanted) <= {"bins", "genes", "peaks"}, f"--unit: use bins, genes, peaks (got {a.unit})"
    print(f"[Check] units={units_wanted} norm={NORM} axes={AXES} x={X_SAMPLE} style={STYLE}")

    mask, note = None, ""
    if a.mask and a.mask.lower() != "none":
        assert os.path.exists(a.mask), f"--mask not found: {a.mask}"
        mask = load_intervals(a.mask)
        note = f"red = overlaps {os.path.basename(a.mask)}"
        print(f"[Check] highlight: {a.mask}")
    bams = {"untreated": a.untreated, "treated": a.treated}
    print(f"[Check] untreated: {a.untreated}\n[Check] treated:   {a.treated}")

    if "bins" in units_wanted:
        size = parse_bp(a.bin)
        assert size >= 50, "--bin too small"
        lab = f"{size // 1000}kb" if size % 1000 == 0 else f"{size}bp"
        print(f"[1] Genome-wide {lab} bins")
        units = make_bins(chrom_sizes, size)
        counts, totals = count_units(bams, units)
        scatter(units, counts, totals, f"{lab} bins", f"bins_{lab}", mask, a.min_reads, note)

    if "genes" in units_wanted:
        assert a.genes and os.path.exists(a.genes), "--unit genes needs --genes <gene BED>"
        print("[2] Gene bodies")
        excl = [] if a.exclude.lower() == "none" else [p for p in a.exclude.split(",") if p]
        units = load_genes(a.genes, excl)
        counts, totals = count_units(bams, units)
        scatter(units, counts, totals, "genes", "genes", mask, a.min_reads, note)

    if "peaks" in units_wanted:
        assert a.peaks and os.path.exists(a.peaks), "--unit peaks needs --peaks <peak file>"
        print(f"[3] Peaks: {a.peaks}")
        units = load_peaks(a.peaks)
        counts, totals = count_units(bams, units)
        ptag = f"peaks_{a.peak_tag}" if a.peak_tag else "peaks"
        scatter(units, counts, totals, "peaks", ptag, mask, a.min_reads, note)
    print("\nDone.")
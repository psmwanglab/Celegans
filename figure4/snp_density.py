#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
snp_density.py — SNP density along the C. elegans chromosomes (from a 10 kb bedGraph)

What it does
------------
1. Reads a SNP-density bedGraph: chrom, start, end, SNP count per window
   (e.g. snp_density_10kb_AB1.bedgraph). A first 'track ...' line is skipped, and
   chromosome names 'I', 'II', ... 'X' are renamed to 'chrI', ... 'chrX' (ce11 style).
   MtDNA / chrM and anything else outside chrI-V + X is ignored.
2. Whole chromosomes: total SNPs and SNPs per 100 kb (--per sets the unit; --measure
   the name, e.g. for the pi bedGraph from snp_diversity.py:
   --measure "Differences between two strains" --per 1000 -> per kb).
3. Bins: splits each chromosome into --bins equal bins (default 100) with EXACTLY
   the same edges as chrom_profile.py and gc_content.py
   (np.linspace(0, length, bins + 1), rounded), so all three tables join on
   chrom + bin. Each 10 kb window goes to the bin holding its midpoint;
       density = value in the bin / (bp of windows in the bin) x --per (default 100,000)
   (dividing by the covered bp, not the bin size, so a bin with a missing
   window is not pulled down).
4. Plots SNP density along each chromosome (points = bins, line = LOWESS, same
   frac as chrom_profile.py) and a bar chart per chromosome. Arial; PNG + SVG.

Inputs : --bedgraph  SNP density bedGraph (chrom start end count)
         --sizes     ce11 chrom.sizes (chrom <tab> length), for the bin edges
         --label     name used in titles, e.g. AB1
Outputs: <out>_per_chrom.tsv          chrom, length_bp, snps, density
         <out>_bins<N>.tsv            chrom, start, end, bin, snps, covered_bp, density
         <out>_bins<N>.png/.svg       SNP density along each chromosome
         <out>_per_chrom.png/.svg     SNP density per chromosome (bar chart)

Usage
-----
    python snp_density.py --bedgraph snp_density_10kb_AB1.bedgraph \
        --sizes ce11.chrom.size --out OUTDIR/AB1_snp --label AB1 --bins 100
"""

import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]   # Arial if installed
plt.rcParams["svg.fonttype"] = "none"                                              # editable SVG text
plt.rcParams["pdf.fonttype"] = 42

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
LOWESS_FRAC = 0.1   # fraction of bins in each smoothing window (same as chrom_profile.py)


def read_bedgraph(path):
    """bedGraph -> DataFrame(chrom, start, end, snps); 'track'/'browser'/'#' lines skipped."""
    # count the header lines first ('track ...' lines can have any number of words,
    # so they must be skipped before pandas guesses the number of columns)
    n_head = 0
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("track", "browser", "#")):
                break
            n_head += 1
    d = pd.read_csv(path, sep=r"\s+", header=None, skiprows=n_head, usecols=range(4),
                    names=["chrom", "start", "end", "snps"], engine="python")
    d = d.astype({"chrom": str, "start": int, "end": int, "snps": float})
    # 'I' -> 'chrI' (WormBase names -> UCSC ce11 names); 'chrI' stays as it is
    d["chrom"] = np.where(d.chrom.str.startswith("chr"), d.chrom, "chr" + d.chrom)
    return d


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="SNP density per chromosome and per bin (C. elegans)")
    ap.add_argument("--bedgraph", required=True, help="SNP density bedGraph (chrom start end count)")
    ap.add_argument("--sizes", required=True, help="ce11 chrom.sizes (chrom <tab> length)")
    ap.add_argument("--out", required=True, help="output prefix, e.g. OUTDIR/AB1_snp")
    ap.add_argument("--label", default="SNPs", help="name for titles, e.g. AB1")
    ap.add_argument("--bins", type=int, default=100, help="bins per chromosome (default 100)")
    ap.add_argument("--per", type=int, default=100_000,
                    help="density unit in bp (default 100000 = per 100 kb; 1000 = per kb)")
    ap.add_argument("--measure", default="SNPs",
                    help="what the bedGraph values are, for axis labels (default 'SNPs')")
    a = ap.parse_args()
    assert a.per > 0, "--per must be > 0"
    PER = a.per
    UNIT = "kb" if PER == 1000 else f"{PER / 1000:g} kb"         # e.g. '100 kb' or 'kb'
    YLAB = f"{a.measure} per {UNIT}"                             # axis label, e.g. 'SNPs per 100 kb'
    for f in (a.bedgraph, a.sizes):
        assert os.path.exists(f), f"not found: {f}"
    assert 10 <= a.bins <= 10000, "--bins should be 10-10000"
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    # [1] read inputs
    sizes = pd.read_csv(a.sizes, sep="\t", header=None, usecols=[0, 1], names=["chrom", "length"])
    sizes = sizes.set_index("chrom").length
    missing = [c for c in CHROMS if c not in sizes.index]
    assert not missing, f"{a.sizes} lacks {missing}"
    d = read_bedgraph(a.bedgraph)
    n_all = len(d)
    other = sorted(set(d.chrom) - set(CHROMS))
    d = d[d.chrom.isin(CHROMS)].reset_index(drop=True)
    print(f"[1] {a.bedgraph}: {n_all:,d} windows -> {len(d):,d} on chrI-V + X"
          + (f" (ignored: {other})" if other else ""))
    # --- Checkpoint: first rows, window size, value range
    print(d.head(3).to_string(index=False))
    w = (d.end - d.start)
    print(f"    window size: median {int(w.median()):,d} bp (min {w.min():,d}, max {w.max():,d}) | "
          f"SNPs per window: min {d.snps.min():g}, median {d.snps.median():g}, max {d.snps.max():g}")
    # --- Validation: sensible coordinates and counts, chromosomes match ce11
    assert len(d) > 0, "no windows on chrI-V + X — check chromosome names"
    assert (d.end > d.start).all() and (d.start >= 0).all(), "window with end <= start or start < 0"
    assert (d.snps >= 0).all() and d.snps.notna().all(), "negative or missing SNP counts"
    for c in CHROMS:
        assert (d.chrom == c).any(), f"no windows for {c}"

    # --- Checkpoint: do the windows fit the ce11 chromosome lengths?
    # The last window of a chromosome often runs a little past its end (fixed 10 kb
    # windows), which is harmless and clipped below. Windows that START past the end
    # mean the bedGraph was made on a slightly different assembly; those are dropped
    # and reported. Only a large mismatch (> 1% of a chromosome) stops the script.
    L = d.chrom.map(sizes)
    print("    bedGraph end vs ce11 length per chromosome:")
    for c in CHROMS:
        sub = d[d.chrom == c]
        n_past = int((sub.start >= sizes[c]).sum())
        n_cross = int(((sub.start < sizes[c]) & (sub.end > sizes[c])).sum())
        diff = int(sub.end.max() - sizes[c])
        print(f"      {c}: last window ends {sub.end.max():,d} | ce11 {sizes[c]:,d} | "
              f"diff {diff:+,d} bp | windows past end: {n_past} | crossing end: {n_cross}")
        assert diff <= 0.01 * sizes[c], (f"{c}: bedGraph runs {diff:,d} bp past the ce11 length — "
                                         "made on another assembly? Use the matching chrom.sizes.")
    past = d.start >= L
    if past.any():
        print(f"    dropped {int(past.sum())} window(s) starting past the chromosome end "
              f"({d.loc[past, 'snps'].sum():g} SNPs in them)")
    d = d[~past].reset_index(drop=True)

    # [2] whole chromosomes
    rows = []
    for c in CHROMS:
        sub = d[d.chrom == c]
        covered = int((sub.end.clip(upper=sizes[c]) - sub.start).sum())
        rows.append({"chrom": c, "length_bp": int(sizes[c]), "covered_bp": covered,
                     "snps": sub.snps.sum(), "density": sub.snps.sum() / covered * PER})
    per_chrom = pd.DataFrame(rows)
    genome_density = per_chrom.snps.sum() / per_chrom.covered_bp.sum() * PER
    print(f"[2] per chromosome ({a.label}): density = {YLAB}")
    print(per_chrom.round(2).to_string(index=False))
    print(f"    genome (chrI-V + X): total {per_chrom.snps.sum():,.1f} | {genome_density:.3f} {a.measure} per {UNIT}")
    # --- Validation: windows cover most of each chromosome
    low = per_chrom[per_chrom.covered_bp < 0.9 * per_chrom.length_bp]
    if len(low):
        print(f"    WARNING: windows cover < 90% of {list(low.chrom)} — gaps in the bedGraph?")

    # [3] bins: each window -> bin of its midpoint
    bin_rows = []
    for c in CHROMS:
        L = int(sizes[c])
        edges = np.linspace(0, L, a.bins + 1).round().astype(int)     # same as chrom_profile.py
        sub = d[d.chrom == c]
        mid = (sub.start + sub.end) // 2
        b = np.clip(np.searchsorted(edges, mid, side="right") - 1, 0, a.bins - 1)
        snps = np.bincount(b, weights=sub.snps, minlength=a.bins)
        cov = np.bincount(b, weights=(sub.end.clip(upper=L) - sub.start), minlength=a.bins)
        for i in range(a.bins):
            bin_rows.append({"chrom": c, "start": edges[i], "end": edges[i + 1], "bin": i + 1,
                             "snps": snps[i], "covered_bp": int(cov[i]),
                             "density": snps[i] / cov[i] * PER if cov[i] > 0 else np.nan})
    bins = pd.DataFrame(bin_rows)
    # --- Validation: no SNPs lost or gained when windows are grouped into bins
    assert np.isclose(bins.snps.sum(), d.snps.sum()), "SNP total changed when binning"
    assert len(bins) == len(CHROMS) * a.bins
    print(f"[3] {a.bins} bins per chromosome | {YLAB} per bin: "
          f"min {bins.density.min():.2f} | median {bins.density.median():.2f} | "
          f"max {bins.density.max():.2f} | empty bins (no windows): {bins.density.isna().sum()}")

    per_chrom.to_csv(f"{a.out}_per_chrom.tsv", sep="\t", index=False)
    bins.to_csv(f"{a.out}_bins{a.bins}.tsv", sep="\t", index=False)
    print(f"    saved {a.out}_per_chrom.tsv and {a.out}_bins{a.bins}.tsv")

    # [4a] SNP density along each chromosome: points = bins, line = LOWESS
    fig, axes = plt.subplots(2, 3, figsize=(13, 6.5), sharey=True)
    for ax, c in zip(axes.flat, CHROMS):
        sub = bins[bins.chrom == c].dropna(subset=["density"])
        ax.scatter(sub.bin, sub.density, s=12, color="#d95f0e", alpha=0.6, linewidths=0)
        smooth = lowess(sub.density, sub.bin, frac=LOWESS_FRAC, return_sorted=True)
        assert np.isfinite(smooth).all(), f"{c}: LOWESS failed"
        ax.plot(smooth[:, 0], smooth[:, 1], color="#7f2704", lw=2)
        ax.axhline(genome_density, color="grey", lw=0.8, ls="--")   # genome-wide density
        ax.set_title(f"{c} ({sizes[c] / 1e6:.1f} Mb)")
        ax.set_xlim(0, a.bins + 1)
        ax.set_ylim(bottom=0)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel(f"Chromosome position (bin; 1 = left end, {a.bins} = right end)")
    for ax in axes[:, 0]:
        ax.set_ylabel(YLAB)
    fig.suptitle(f"{a.label}, {a.bins} bins per chromosome "
                 f"(points = bins, line = LOWESS, dashed = genome-wide {genome_density:.3g} per {UNIT})")
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_bins{a.bins}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # [4b] SNP density per chromosome (bar chart, axis from 0)
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.bar(per_chrom.chrom, per_chrom.density, color="#d95f0e")
    ax.axhline(genome_density, color="grey", lw=0.8, ls="--")
    ax.set_ylabel(YLAB)
    ax.set_xlabel("Chromosome")
    ax.set_title(f"{a.label} per chromosome")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_per_chrom.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[4] saved {a.out}_bins{a.bins}.png/.svg and {a.out}_per_chrom.png/.svg")
    print("Done.")

#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
gc_content.py — GC content of the C. elegans chromosomes (ce11)

What it does
------------
1. Reads the genome FASTA (chrI-V + X only; chrM is skipped).
2. Whole chromosomes: GC% of each chromosome.
3. Bins: splits each chromosome into --bins equal bins (default 100) and computes
   GC% per bin. The bin edges are made EXACTLY like chrom_profile.py
   (np.linspace(0, length, bins + 1), rounded), so the table can be joined to the
   R-loop chromosome profile on chrom + bin.
   GC% = (G + C) / (A + C + G + T) x 100 — N bases (gaps) are left out of the
   denominator, so a bin with gaps is not pulled down; n_frac reports how much
   of each bin was N.
4. Plots GC% along each chromosome (one panel per chromosome): each bin is a point,
   and a LOWESS-smoothed line (frac = LOWESS_FRAC, same as chrom_profile.py) shows
   the trend. Also a bar chart of GC% per chromosome. Arial font; PNG + SVG.

Inputs : --fasta  ce11 genome FASTA (plain or bgzip; a .fai index is made if missing)
Outputs: <out>_per_chrom.tsv          chrom, length_bp, gc_pct, n_frac
         <out>_bins<N>.tsv            chrom, start, end, bin, gc_pct, n_frac
         <out>_bins<N>.png/.svg       GC% along each chromosome
         <out>_per_chrom.png/.svg     GC% per chromosome (bar chart)
Needs  : pysam, numpy, pandas, matplotlib, statsmodels (all in the 'project' conda env)

Usage
-----
    python gc_content.py --fasta ce11.fa --out OUTDIR/ce11_gc --bins 100
"""

import argparse
import os

import numpy as np
import pandas as pd
import pysam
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


def base_counts(seq):
    """Counts of G+C, A+T and N in a sequence (upper/lower case both counted)."""
    b = np.frombuffer(seq.upper().encode(), dtype="S1")
    gc = int(np.isin(b, [b"G", b"C"]).sum())
    at = int(np.isin(b, [b"A", b"T"]).sum())
    return gc, at, len(b) - gc - at                  # last = N and any other letter


def gc_pct(gc, at):
    """GC% over A/C/G/T bases only; NaN if the region is all N."""
    return 100 * gc / (gc + at) if gc + at > 0 else np.nan


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="GC content per chromosome and per bin (C. elegans)")
    ap.add_argument("--fasta", required=True, help="ce11 genome FASTA")
    ap.add_argument("--out", required=True, help="output prefix, e.g. OUTDIR/ce11_gc")
    ap.add_argument("--bins", type=int, default=100, help="bins per chromosome (default 100)")
    a = ap.parse_args()
    assert os.path.exists(a.fasta), f"FASTA not found: {a.fasta}"
    assert 10 <= a.bins <= 10000, "--bins should be 10-10000"
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    # [1] open the FASTA and check the chromosome names
    fa = pysam.FastaFile(a.fasta)                    # builds <fasta>.fai if it is missing
    missing = [c for c in CHROMS if c not in fa.references]
    assert not missing, (f"FASTA lacks {missing} — found {list(fa.references)[:8]}. "
                         "Is it ce11 with UCSC names (chrI ...)?")
    print(f"[1] FASTA: {a.fasta} | {len(fa.references)} sequences, using {CHROMS}")

    # [2] + [3] whole chromosomes and bins
    chrom_rows, bin_rows = [], []
    for c in CHROMS:
        L = fa.get_reference_length(c)
        seq = fa.fetch(c)
        assert len(seq) == L, f"{c}: read {len(seq):,d} bp, expected {L:,d}"
        gc, at, n = base_counts(seq)
        chrom_rows.append({"chrom": c, "length_bp": L, "gc_pct": gc_pct(gc, at), "n_frac": n / L})
        # same bin edges as chrom_profile.py
        edges = np.linspace(0, L, a.bins + 1).round().astype(int)
        for i in range(a.bins):
            s, e = edges[i], edges[i + 1]
            bgc, bat, bn = base_counts(seq[s:e])
            bin_rows.append({"chrom": c, "start": s, "end": e, "bin": i + 1,
                             "gc_pct": gc_pct(bgc, bat), "n_frac": bn / (e - s)})
    per_chrom = pd.DataFrame(chrom_rows)
    bins = pd.DataFrame(bin_rows)

    # --- Checkpoint: per-chromosome numbers (C. elegans genome GC is ~35%)
    print("[2] GC% per chromosome")
    print(per_chrom.round({"gc_pct": 2, "n_frac": 5}).to_string(index=False))
    total_gc = np.average(per_chrom.gc_pct, weights=per_chrom.length_bp * (1 - per_chrom.n_frac))
    print(f"    genome (chrI-V + X): {total_gc:.2f}% GC")
    # --- Validation: plausible values, right number of bins, bins tile each chromosome
    assert per_chrom.gc_pct.between(20, 60).all(), "GC% outside 20-60% — wrong FASTA?"
    assert len(bins) == len(CHROMS) * a.bins, "wrong number of bins"
    for c, L in zip(per_chrom.chrom, per_chrom.length_bp):
        sub = bins[bins.chrom == c]
        assert sub.start.min() == 0 and sub.end.max() == L, f"{c}: bins do not cover 0-{L}"
    print(f"[3] {a.bins} bins per chromosome | bin GC%: min {bins.gc_pct.min():.1f} | "
          f"median {bins.gc_pct.median():.1f} | max {bins.gc_pct.max():.1f} | "
          f"bins with any N: {(bins.n_frac > 0).sum()}")

    per_chrom.to_csv(f"{a.out}_per_chrom.tsv", sep="\t", index=False)
    bins.to_csv(f"{a.out}_bins{a.bins}.tsv", sep="\t", index=False)
    print(f"    saved {a.out}_per_chrom.tsv and {a.out}_bins{a.bins}.tsv")

    # [4a] GC% along each chromosome: one panel per chromosome, shared y-axis
    #      points = individual bins; line = LOWESS smooth of those points
    fig, axes = plt.subplots(2, 3, figsize=(13, 6.5), sharey=True)
    for ax, c in zip(axes.flat, CHROMS):
        sub = bins[bins.chrom == c].dropna(subset=["gc_pct"])     # all-N bins have no GC%
        L = per_chrom.set_index("chrom").length_bp[c]
        ax.scatter(sub.bin, sub.gc_pct, s=12, color="#2c7fb8", alpha=0.6, linewidths=0)
        smooth = lowess(sub.gc_pct, sub.bin, frac=LOWESS_FRAC, return_sorted=True)
        # --- Validation: one smoothed value per bin, no NaN
        assert len(smooth) == len(sub) and np.isfinite(smooth).all(), f"{c}: LOWESS failed"
        ax.plot(smooth[:, 0], smooth[:, 1], color="#08306b", lw=2)
        ax.axhline(total_gc, color="grey", lw=0.8, ls="--")       # genome-wide GC%
        ax.set_title(f"{c} ({L / 1e6:.1f} Mb)")
        ax.set_xlim(0, a.bins + 1)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel(f"Chromosome position (bin; 1 = left end, {a.bins} = right end)")
    for ax in axes[:, 0]:
        ax.set_ylabel("GC content (%)")
    fig.suptitle(f"C. elegans (ce11) GC content, {a.bins} bins per chromosome "
                 f"(points = bins, line = LOWESS, dashed = genome-wide {total_gc:.1f}%)")
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_bins{a.bins}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # [4b] GC% per chromosome (bar chart)
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.bar(per_chrom.chrom, per_chrom.gc_pct, color="#2c7fb8")
    ax.axhline(total_gc, color="grey", lw=0.8, ls="--")
    lo = np.floor(per_chrom.gc_pct.min() - 1)
    ax.set_ylim(lo, np.ceil(per_chrom.gc_pct.max() + 1))      # zoomed: differences are small
    ax.set_ylabel(f"GC content (%) — axis starts at {lo:.0f}%")
    ax.set_xlabel("Chromosome")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_per_chrom.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[4] saved {a.out}_bins{a.bins}.png/.svg and {a.out}_per_chrom.png/.svg")
    print("Done.")

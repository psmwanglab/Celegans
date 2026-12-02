#!/usr/bin/env python3
"""
location_pie.py — where do R-loop peaks lie? promoter / terminal / gene body / intergenic
=========================================================================================
Purpose : The genomic-location pie from rloop_gene_peaks.py [8], on its own. It reads the
          peaks you already called (no BAM files), so it takes seconds and you can try
          different promoter / terminal windows quickly.

Method  : 1. Cut the genome into 100 bp bins and give every bin ONE label, first match wins:
             promoter (TSS window) > terminal (TES window) > gene body (TSS..TES) > intergenic.
             Windows are strand-aware ('up' = 5' of the gene). Default +/-500 bp: the worm
             genome is so gene-dense that wide windows (e.g. -1 kb..+2 kb) cover ~60% of it.
          2. Peaks: each peak counted ONCE, by the label of the bin holding its summit
             (column 7 of _peaks.bed) -> pie 1 = % of peaks.
          3. Genome (expected by chance): base pairs per label, leaving out bins that are
             >= 50% masked (no peak can be called there) -> pie 2 = % of genome.
          4. Enrichment = % of peaks / % of genome (1 = chance, > 1 = preferred).

Inputs  : --peaks    <out>_peaks.bed from rloop_gene_peaks.py (chrom start end name score . summit)
          --genes    celegans_embryo_genes_opt.tsv from optimise_genes.py
          --mask     RNase H artefact BED (same one used for peak calling)
          --chrom-sizes ce11 chrom sizes
Outputs : <out>.png / .svg   two pies (Arial) + enrichment in the legend
          <out>.tsv          peaks, genome bp, %, enrichment per label
Deps    : python3, numpy, pandas, matplotlib
Example : python3 location_pie.py --peaks X_peaks.bed --genes genes_opt.tsv \\
              --mask rnaseh_artifacts_10x_ext3x.bed --chrom-sizes ce11.chrom.size \\
              --out X_location --promoter -500,500 --terminal -500,500
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]   # Arial if installed
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
BIN = 100                     # bp per label bin
LOCATIONS = ["promoter", "terminal", "gene body", "intergenic"]   # priority order
COLORS = ["#1b9e77", "#2c7fb8", "#fdae61", "#bdbdbd"]


def window(anchor, strand, up, dn):
    """Genomic [start, end) of 'up..dn' bp around anchor, read 5'->3' along the gene."""
    return (anchor + up, anchor + dn) if strand == "+" else (anchor - dn, anchor - up)


def label_genome(genes, sizes, p, t):
    """One label (index into LOCATIONS) per 100 bp bin. Painted lowest -> highest priority,
    so later paints win: intergenic -> gene body -> terminal -> promoter."""
    lab = {c: np.full(sizes[c] // BIN + 1, 3, dtype=np.int8) for c in CHROMS}

    def paint(c, lo, hi, code):
        b0, b1 = max(lo, 0) // BIN, min(-(-hi // BIN), len(lab[c]))       # bins touching [lo, hi)
        if b1 > b0:
            lab[c][b0:b1] = code

    for r in genes.itertuples():
        paint(r.chrom, min(r.TSS, r.TES), max(r.TSS, r.TES), 2)            # gene body
    for r in genes.itertuples():
        paint(r.chrom, *window(r.TES, r.strand, *t), 1)                    # terminal
    for r in genes.itertuples():
        paint(r.chrom, *window(r.TSS, r.strand, *p), 0)                    # promoter
    return lab


def callable_bins(mask, sizes):
    """True for 100 bp bins that are < 50% masked (a peak could be called there)."""
    out = {}
    for c in CHROMS:
        masked = np.zeros(sizes[c] + 1, dtype=bool)                        # per bp
        for s, e in mask.loc[mask.chrom == c, ["start", "end"]].itertuples(index=False):
            masked[s:e] = True
        n = len(masked) // BIN * BIN
        frac = np.append(masked[:n].reshape(-1, BIN).mean(1), masked[n:].mean() if n < len(masked) else 1)
        out[c] = frac[: sizes[c] // BIN + 1] < 0.5
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peaks", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--mask", required=True)
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--promoter", default="-500,500", help="'up,down' bp around the TSS (default -500,500)")
    ap.add_argument("--terminal", default="-500,500", help="'up,down' bp around the TES (default -500,500)")
    a = ap.parse_args()
    p = tuple(int(x) for x in a.promoter.split(","))
    t = tuple(int(x) for x in a.terminal.split(","))
    assert p[0] < p[1] and t[0] < t[1], "--promoter / --terminal must be 'up,down' with up < down"

    # [1] inputs
    sizes = pd.read_csv(a.chrom_sizes, sep="\t", header=None, usecols=[0, 1], names=["chrom", "len"])
    sizes = dict(zip(sizes.chrom, sizes.len))
    assert set(CHROMS) <= set(sizes), f"chrom sizes missing {set(CHROMS) - set(sizes)}"
    peaks = pd.read_csv(a.peaks, sep="\t", header=None, usecols=[0, 1, 2, 6],
                        names=["chrom", "start", "end", "summit"])
    genes = pd.read_csv(a.genes, sep="\t")
    mask = pd.read_csv(a.mask, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    # --- Validation: formats and coordinates
    assert {"chrom", "strand", "TSS", "TES"} <= set(genes.columns), "genes file needs chrom strand TSS TES"
    peaks = peaks[peaks.chrom.isin(CHROMS)]
    genes = genes[genes.chrom.isin(CHROMS)]
    assert len(peaks) > 0 and len(genes) > 0, "no peaks or genes on chrI-V/X"
    bad = ~((peaks.start <= peaks.summit) & (peaks.summit <= peaks.end) & (peaks.start >= 0))
    print(f"[1] peaks {len(peaks):,d} (summit outside peak: {int(bad.sum())}) | genes {len(genes):,d} | "
          f"mask regions {len(mask):,d}")
    assert not bad.any(), "summit outside its peak — is column 7 the summit?"
    print(peaks.head(3).to_string(index=False))

    # [2] label the genome, count
    print(f"[2] promoter = TSS {p[0]:+,d}..{p[1]:+,d} bp | terminal = TES {t[0]:+,d}..{t[1]:+,d} bp")
    lab = label_genome(genes, sizes, p, t)
    ok = callable_bins(mask, sizes)
    peak_n, genome_bp = np.zeros(4), np.zeros(4)
    for c in CHROMS:
        genome_bp += np.bincount(lab[c][ok[c]], minlength=4) * BIN
        sb = (peaks.loc[peaks.chrom == c, "summit"].to_numpy() // BIN).clip(0, len(lab[c]) - 1)
        peak_n += np.bincount(lab[c][sb], minlength=4)
    loc = pd.DataFrame({"location": LOCATIONS, "peaks": peak_n.astype(int), "genome_bp": genome_bp.astype(int)})
    loc["peak_pct"] = 100 * loc.peaks / loc.peaks.sum()
    loc["genome_pct"] = 100 * loc.genome_bp / loc.genome_bp.sum()
    loc["enrichment"] = loc.peak_pct / loc.genome_pct
    # --- Validation: each peak counted once; every label present in the genome
    assert loc.peaks.sum() == len(peaks)
    assert (loc.genome_bp > 0).all(), "a label covers no genome — check windows / gene file"
    print(f"    callable genome: {genome_bp.sum() / 1e6:.1f} Mb")
    print(loc.round(2).to_string(index=False))
    loc.to_csv(f"{a.out}.tsv", sep="\t", index=False, float_format="%.3f")

    # [3] pies
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8))
    for ax, col, title in ((axes[0], "peaks", f"R-loop peaks, by summit\n(n = {len(peaks):,d})"),
                           (axes[1], "genome_bp", f"Genome, expected\n({genome_bp.sum() / 1e6:.1f} Mb unmasked)")):
        ax.pie(loc[col], colors=COLORS, startangle=90, counterclock=False, autopct="%1.1f%%",
               pctdistance=0.75, wedgeprops=dict(edgecolor="white", lw=1), textprops=dict(fontsize=10))
        ax.set_title(title, fontsize=11)
    axes[1].legend([f"{l} ({e:.2f}x)" for l, e in zip(loc.location, loc.enrichment)],
                   title="Location (enrichment over genome)", loc="center left",
                   bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=9, title_fontsize=9)
    fig.suptitle(f"Genomic location of R-loop peaks | promoter = TSS {p[0]:+,d}..{p[1]:+,d} bp, "
                 f"terminal = TES {t[0]:+,d}..{t[1]:+,d} bp", fontsize=10)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=300, bbox_inches="tight")
    print(f"[3] saved {a.out}.png/.svg/.tsv")


if __name__ == "__main__":
    main()

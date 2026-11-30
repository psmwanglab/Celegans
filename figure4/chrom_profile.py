#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
chrom_profile.py
================
Chromosome-scale R-loop profile (metaplot) for C. elegans embryo DRIP-seq.

Each chromosome is divided into 100 equal-width bins (bin 1 = left end,
bin 100 = right end). DRIP reads are counted per bin, normalised to
reads-per-10M (using ONLY reads on chrI-V + chrX), then aggregated across
chromosomes bin-by-bin (mean by default, to match the Ascaris profile script).

FIXES relative to the previous version
--------------------------------------
1. The aggregated per-bin table is now WRITTEN by the analysis step and READ
   by the plot step (previously the plot step read a stale file that this
   script never produced).
2. Autosomes = chrI, chrII, chrIII, chrIV, chrV (previously only chrV).
3. Normalisation read count excludes chrM (same CPM bug fixed for Ascaris).
4. Aggregation uses the normalised count column.
5. Figures saved as PNG + SVG by default (--formats all adds PDF).
6. `--step plot` runs on its own (reads files from disk).
7. Per-bin counting done with pysam on the indexed BAM instead of
   bedtools coverage (which loaded the whole BAM into memory -> OOM kill).

CHECKPOINTS (what the log tells you, in run order)
-------------------------------------------------
[Start]  input files exist and are non-empty; the BAM has a .bai index
[Font]   Arial is found (otherwise a WARNING says which font is used instead)
[0]      chromosome names AND lengths match between chrom.sizes and the BAM
         header (a length mismatch = a different genome build)
[0b]     where reads sit, from the BAM index: nuclear / chrM / other contigs
[Mask]   overlapping mask intervals are merged (the counting logic needs this);
         bp masked per chromosome
[1]      nuclear read total; % of indexed nuclear reads kept by the read filter
[2]      bin table: row count, bin widths equal within a chromosome, bins tile
         each chromosome, NO reads lost (sum of bin counts >= nuclear total)
[3]      every row normalised with the same factor
[4]      chromosomes per group (5 / 1 / 6), and one bin re-computed by hand to
         confirm the aggregation
[Plot]   a table read from disk has the expected shape; WARNING if it is older
         than the BAM or mask (stale results)
[Saved]  every file written exists and is non-empty (size printed)
[Done]   list of all files written in this run

Usage
-----
    sbatch chrom_profile.sh                                # all steps, 20 kb track
    sbatch chrom_profile.sh --window 50kb                  # any window size
    sbatch chrom_profile.sh --window 10kb,20kb,100kb       # several sizes, one run
    sbatch chrom_profile.sh --step plot --window 50kb      # replot; counts 50 kb if needed
    sbatch chrom_profile.sh --bins 200                     # scaled profile with 200 bins
    sbatch chrom_profile.sh --bins 50,100,200 --window none  # bins only, several counts
    sbatch chrom_profile.sh --mask auto                    # use signal_filter.py's BED
    sbatch chrom_profile.sh --mask /path/regions.bed       # any BED of regions to exclude
    sbatch chrom_profile.sh --mask-level 5                 # use rnaseh_artifacts_5x.bed
    sbatch chrom_profile.sh --mask-level none,5,10         # compare levels (+ overlay plot)
    sbatch chrom_profile.sh --mask-level 10,10ext3         # plain vs two-threshold mask
    sbatch chrom_profile.sh --formats png                  # PNG only (default: png,svg)
    sbatch chrom_profile.sh --formats all                  # PNG + SVG + PDF
    sbatch chrom_profile.sh --step plot --font-size 16     # bigger text (replot only)
    python chrom_profile.py --step all
    python chrom_profile.py --step plot            # replot only
    python chrom_profile.py --step all --agg median
    python chrom_profile.py --step all --agg log2mean
    python chrom_profile.py --step all --window 10kb,20kb,1mb
"""

# =============================================================================
# Imports
# =============================================================================
import argparse
import os
import re
import time

import numpy as np
import pandas as pd
import pysam
import matplotlib
matplotlib.use("Agg")                     # headless backend for HPC (no display)
import matplotlib.pyplot as plt
from matplotlib import font_manager
from statsmodels.nonparametric.smoothers_lowess import lowess

# =============================================================================
# Figure font: Arial
# =============================================================================
# findfont() returns the file matplotlib WOULD use for "Arial". If Arial is not
# installed it silently falls back to DejaVu Sans, so we check the file name.
_font_file = font_manager.findfont("Arial", fallback_to_default=True)
if "arial" in os.path.basename(_font_file).lower():
    plt.rcParams["font.family"] = "Arial"
    print(f"[Font] Arial found: {_font_file}")
else:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    print(f"[Font] WARNING: Arial not installed — figures will use "
          f"{os.path.basename(_font_file)}. Install Arial in ~/.fonts and delete "
          f"~/.cache/matplotlib to fix.")
FONT_SIZE = 12                            # base font size in pt; set by --font-size


def set_font_size(base):
    """
    All figure text sizes come from ONE base size (pt), so changing --font-size
    rescales every plot consistently. Relative sizes:
        axis labels, chromosome names = base       titles       = base + 1
        tick numbers, legend          = base - 2   figure title = base + 2
    """
    # --- Validation: readable range for print figures
    assert 6 <= base <= 30, f"--font-size {base}: use 6 - 30 pt"
    plt.rcParams.update({
        "font.size": base,
        "axes.labelsize": base,            # x/y axis labels
        "axes.titlesize": base + 1,        # panel titles (e.g. chrI ... chrX)
        "xtick.labelsize": base - 2,       # tick numbers
        "ytick.labelsize": base - 2,
        "legend.fontsize": base - 2,
        "legend.title_fontsize": base - 2,
        "figure.titlesize": base + 2,      # fig.suptitle
        "figure.labelsize": base,          # fig.supylabel (fixed-window track)
    })
    print(f"[Font] size: labels {base} pt | titles {base + 1} | figure title {base + 2} "
          f"| ticks/legend {base - 2}")


set_font_size(FONT_SIZE)
plt.rcParams["svg.fonttype"] = "none"     # SVG text stays editable text (not paths)
plt.rcParams["pdf.fonttype"] = 42         # embed TrueType fonts in PDF

# =============================================================================
# Paths (edit here only)
# =============================================================================
GENOME = "/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size"
OUTDIR = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/misfiles"
PLOTDIR = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/plot"
BAM = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam"
SAMPLE = "celegans_embryo"

# =============================================================================
# Constants
# =============================================================================
N_BINS = 100
AUTOSOMES = ["chrI", "chrII", "chrIII", "chrIV", "chrV"]
SEX_CHROMS = ["chrX"]
NUCLEAR = AUTOSOMES + SEX_CHROMS          # chrM deliberately excluded
SCALE = 10_000_000                         # reads per 10 million
LOWESS_FRAC = 0.1
PSEUDOCOUNT = 1.0
FORMATS = ["png", "svg"]                   # figure formats; set by --formats
SAVED = []                                 # every file written (listed at the end)

# RNase H mask (set in main when --mask is used)
MASK = None              # {chrom: (starts ndarray, ends ndarray)} merged, sorted intervals
MIN_UNMASKED = 0.5       # a bin/window needs >=50% unmasked bp, otherwise it is set to NaN
LABEL = SAMPLE           # file-name label; becomes e.g. celegans_embryo_maskRH5x
MASK_NOTE = ""           # added to plot titles when masking is on

# Output file names (shared by analysis + plot steps)
# These depend on the number of bins; set_bins(n) fills them in (e.g. 100bin_...)
COV_BED = NORM_BED = AGG_TSV = None


def set_bins(n):
    """Switch the scaled-bin profile to n bins per chromosome (and its file names)."""
    global N_BINS, COV_BED, NORM_BED, AGG_TSV
    N_BINS = n
    COV_BED = f"{OUTDIR}/{n}bin_coverage_{LABEL}.bed"
    NORM_BED = f"{OUTDIR}/{n}bin_coverage_{LABEL}.norm.tsv"
    AGG_TSV = f"{OUTDIR}/{n}bin_profile_{LABEL}.tsv"     # bin | group | value


# =============================================================================
# Checkpoint helpers
# =============================================================================
def check_saved(path):
    """[Saved] confirm a file was really written (exists, > 0 bytes) and log it."""
    assert os.path.exists(path), f"Expected output not written: {path}"
    size = os.path.getsize(path)
    assert size > 0, f"Output file is EMPTY: {path}"
    print(f"    Saved: {path}  ({size / 1024:,.1f} KB)")
    SAVED.append(path)


def check_inputs():
    """[Start] all input files exist, are non-empty, and the BAM is indexed."""
    print("[Start] Checking input files")
    for name, p in [("chrom.sizes", GENOME), ("BAM", BAM)]:
        assert os.path.exists(p), f"{name} not found: {p}"
        assert os.path.getsize(p) > 0, f"{name} is empty: {p}"
        print(f"    {name:11s}: {p}  ({os.path.getsize(p) / 1e6:,.1f} MB)")
    # pysam needs an index for region queries; accept either naming convention
    bai = [p for p in (BAM + ".bai", BAM[:-4] + ".bai") if os.path.exists(p)]
    assert bai, f"No .bai index for {BAM} — run: samtools index {BAM}"
    # an index older than the BAM can give wrong counts without any error
    if os.path.getmtime(bai[0]) < os.path.getmtime(BAM):
        print(f"    WARNING: {os.path.basename(bai[0])} is OLDER than the BAM — "
              f"re-index with: samtools index {BAM}")
    else:
        print(f"    index      : {bai[0]}  (newer than BAM — OK)")


def report_index_stats(bam_path, chroms):
    """
    [0b] Where the mapped reads are, from the BAM index (= samtools idxstats).
    These counts include duplicates/secondary reads (no filtering), so they are
    an upper bound on what the counting functions will use.
    Returns the indexed read total on `chroms`.
    """
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        mapped = {s.contig: s.mapped for s in bam.get_index_statistics()}
    total = sum(mapped.values())
    nuc = sum(mapped.get(c, 0) for c in chroms)
    mito = sum(v for c, v in mapped.items() if c in ("chrM", "MtDNA", "M"))
    other = total - nuc - mito
    assert total > 0, "BAM index reports 0 mapped reads"
    print(f"[0b] Mapped reads in BAM index: {total:,d}")
    print(f"    nuclear (chrI-V, chrX): {nuc:>12,d}  ({nuc / total:6.1%})")
    print(f"    chrM                  : {mito:>12,d}  ({mito / total:6.1%})  <- excluded")
    print(f"    other contigs         : {other:>12,d}  ({other / total:6.1%})  <- excluded")
    if mito / total > 0.2:
        print("    WARNING: >20% of reads on chrM — this is why chrM must stay out of CPM")
    return nuc


def validate_norm_table(df, n_bins, label):
    """[Plot] a per-bin table read back from disk has the shape this run expects."""
    need = {"chrom", "start", "end", "bin", "count", "norm_count"}
    assert need.issubset(df.columns), f"{label}: columns are {list(df.columns)}"
    per_chrom = df["chrom"].value_counts()
    for c in NUCLEAR:
        assert per_chrom.get(c, 0) == n_bins, \
            f"{label}: {c} has {per_chrom.get(c, 0)} bins, expected {n_bins}"
    assert df["bin"].between(1, n_bins).all(), f"{label}: bin numbers outside 1-{n_bins}"
    assert (df["norm_count"].dropna() >= 0).all(), f"{label}: negative normalised counts"
    print(f"    [Check] {label}: {len(df):,d} rows, {n_bins} bins x {len(NUCLEAR)} chrom — OK")


def warn_if_stale(table_path, sources):
    """[Plot] WARN if a saved table is older than an input it was made from."""
    t = os.path.getmtime(table_path)
    print(f"    {os.path.basename(table_path)} written "
          f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(t))}")
    for s in sources:
        if s and os.path.exists(s) and os.path.getmtime(s) > t:
            print(f"    WARNING: {os.path.basename(s)} is NEWER than this table — "
                  f"results may be stale; rerun with --step all")


# =============================================================================
# Functions
# =============================================================================
def read_chrom_sizes(path, chroms):
    """
    Read a chrom.sizes file (chrom <TAB> length), skipping blank/malformed lines
    (a blank line caused the 'Interval :0-0' warning in the previous version).
    Returns {chrom: length} for the requested chromosomes only.
    """
    sizes = {}
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 2:          # blank or broken line -> skip
                continue
            sizes[parts[0]] = int(parts[1])
    print(f"    chromosomes in {os.path.basename(path)}: {list(sizes)}")
    missing = [c for c in chroms if c not in sizes]
    # --- Validation: catches 'I' vs 'chrI' naming mismatches
    assert not missing, f"Not in chrom.sizes: {missing}. Names found: {list(sizes)}"
    return {c: sizes[c] for c in chroms}


def check_bam_contigs(bam_path, chrom_sizes):
    """
    Make sure the BAM uses the same chromosome names AND lengths as chrom.sizes.
    Same names but different lengths = BAM aligned to a different genome build
    (e.g. ce10 vs ce11): bins would be placed at the wrong coordinates.
    """
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        bam_len = dict(zip(bam.references, bam.lengths))
    missing = [c for c in chrom_sizes if c not in bam_len]
    assert not missing, f"Not in BAM header: {missing}. BAM has: {sorted(bam_len)}"
    print(f"    {'chrom':7s} {'chrom.sizes':>12s} {'BAM header':>12s}")
    for c, L in chrom_sizes.items():
        print(f"    {c:7s} {L:>12,d} {bam_len[c]:>12,d}")
    bad = {c: (L, bam_len[c]) for c, L in chrom_sizes.items() if bam_len[c] != L}
    assert not bad, f"Length mismatch (chrom.sizes vs BAM) — different genome build? {bad}"
    print("    names and lengths match — OK")


def load_mask(bed_path):
    """
    Artifact BED from signal_filter.py -> {chrom: (sorted starts, sorted ends)}.
    Only the first 3 columns are needed, so any BED of regions to exclude works.
    """
    bed = pd.read_csv(bed_path, sep="\t", header=None, usecols=[0, 1, 2],
                      names=["chrom", "start", "end"])
    # --- Validation: well-formed intervals on the chromosomes we analyse
    assert (bed["end"] > bed["start"]).all(), "BED has empty/negative intervals"
    other = set(bed["chrom"]) - set(NUCLEAR)
    if other:
        print(f"    note: BED regions on {sorted(other)} ignored (not analysed)")
    print(f"[Mask] loaded {len(bed):,d} regions from {os.path.basename(bed_path)}")

    mask = {}
    sizes = read_chrom_sizes(GENOME, NUCLEAR)
    for c, g in bed.groupby("chrom"):
        g = g.sort_values("start")
        # MERGE overlapping / touching intervals. count_region() and
        # count_nuclear_reads() subtract reads once per interval, so two
        # overlapping intervals would subtract the same reads twice.
        merged = []
        for s, e in zip(g["start"], g["end"]):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        arr = np.array(merged, dtype=np.int64)
        mask[c] = (arr[:, 0], arr[:, 1])
        if c in sizes:
            # --- Validation: intervals inside the chromosome
            assert arr[:, 1].max() <= sizes[c], f"Mask interval past end of {c}"
            bp = int((arr[:, 1] - arr[:, 0]).sum())
            note = f" (merged from {len(g)})" if len(merged) < len(g) else ""
            print(f"    {c:7s}: {len(merged):5d} intervals{note} | "
                  f"{bp / 1e3:9,.1f} kb masked ({bp / sizes[c]:.2%} of chrom)")
    # --- Validation: merged intervals are sorted and non-overlapping
    for c, (s, e) in mask.items():
        assert (s[1:] > e[:-1]).all(), f"{c}: intervals still overlap after merge"
    return mask


def count_region(bam, c, s, e):
    """
    Reads in [s, e) with the RNase H mask applied.
    Returns (reads outside masked intervals, fraction of bp NOT masked).
    Masked intervals are merged and sorted, so a binary search finds the overlaps.
    """
    n = bam.count(contig=c, start=s, stop=e, read_callback="all")
    if MASK is None or c not in MASK:
        return n, 1.0
    starts, ends = MASK[c]
    i0 = np.searchsorted(ends, s, side="right")     # first interval ending after s
    i1 = np.searchsorted(starts, e, side="left")    # intervals starting before e
    masked_bp = 0
    for j in range(i0, i1):
        a, b = max(int(starts[j]), s), min(int(ends[j]), e)
        if b > a:
            n -= bam.count(contig=c, start=a, stop=b, read_callback="all")
            masked_bp += b - a
    return max(n, 0), 1 - masked_bp / (e - s)


def masked_value(n, frac):
    """
    Bin/window value after masking: NaN if <MIN_UNMASKED of it is usable,
    otherwise reads rescaled to the full bin length (count / unmasked fraction)
    so partly masked bins stay comparable with unmasked ones.
    """
    return np.nan if frac < MIN_UNMASKED else n / frac


def count_nuclear_reads(bam_path, chroms):
    """
    Total reads on chrI-V + chrX only (chrM excluded) for normalisation.

    read_callback="all" filters in C (fast, low memory) and drops reads that are
    unmapped, secondary, QC-fail or duplicate. The SAME filter is used for the
    per-bin counts below, so numerator and denominator are consistent.
    Requires a .bai index (the bash wrapper builds one if missing).
    """
    total = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for c in chroms:
            n = bam.count(contig=c, read_callback="all")
            removed = 0
            if MASK is not None and c in MASK:      # reads inside masked regions don't count
                for a, b in zip(*MASK[c]):
                    removed += bam.count(contig=c, start=int(a), stop=int(b),
                                         read_callback="all")
            print(f"    {c:7s}: {n - removed:>12,d} reads"
                  + (f"  ({removed:,d} in masked regions removed)" if MASK else ""))
            total += n - removed
    # --- Validation: a DRIP library should have well over 100k nuclear reads
    assert total > 100_000, f"Only {total} nuclear reads — check BAM / chrom names"

    # --- Validation: filtered count can't exceed the unfiltered index count
    indexed = report_index_stats(bam_path, chroms)
    if MASK is None:
        assert total <= indexed, f"Filtered ({total:,d}) > indexed ({indexed:,d}) reads?"
        kept = total / indexed
        print(f"    kept by read filter (no dup/secondary/QC-fail): {kept:.1%} of indexed")
        if kept < 0.5:
            print("    WARNING: filter removed >50% of reads — check duplicate rate")
    print(f"    TOTAL used for normalisation: {total:,d}")
    return total


def make_bins_and_coverage(chrom_sizes):
    """
    Split each chromosome into 100 equal bins and count reads per bin.

    WHY NOT bedtools coverage: `bedtools coverage -a bins -b reads.bam` loads the
    whole BAM (file B) into memory unless -sorted is used; with tens of millions
    of reads this was OOM-killed, which truncated the output and triggered the
    'Unexpected number of bins' assertion. Here pysam queries the indexed BAM one
    bin at a time, so memory use stays small.

    Note: bam.count() counts every read that OVERLAPS a bin, so a read spanning
    a boundary is counted in both bins. With ~140-210 kb bins and ~100-150 bp
    reads this affects a handful of reads per bin (<0.01%) — negligible.
    """
    rows = []
    with pysam.AlignmentFile(BAM, "rb") as bam:
        for c, length in chrom_sizes.items():
            # N_BINS+1 evenly spaced edges -> N_BINS bins (same idea as makewindows -n)
            edges = np.linspace(0, length, N_BINS + 1).round().astype(int)
            for i in range(N_BINS):
                start, end = int(edges[i]), int(edges[i + 1])
                n, frac = count_region(bam, c, start, end)
                rows.append((c, start, end, i + 1, masked_value(n, frac), round(frac, 4)))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "bin", "count", "unmasked_frac"])
    df.to_csv(COV_BED, sep="\t", index=False, header=False)

    # --- Validation checkpoint
    print("\n[Check] coverage table")
    exp = len(chrom_sizes) * N_BINS
    print(f"    shape: {df.shape} (expected {exp} rows x 6 cols)")
    assert df.shape == (exp, 6), f"Got {df.shape}, expected ({exp}, 6)"
    # bins within one chromosome should be equal width (np.linspace rounding: +-1 bp)
    df_w = df["end"] - df["start"]
    for c in chrom_sizes:
        w = df_w[df["chrom"] == c]
        assert w.max() - w.min() <= 1, f"{c}: bin widths range {w.min()}-{w.max()} bp"
        print(f"    {c:7s}: bin width {w.min():,d}-{w.max():,d} bp")
    assert df["bin"].between(1, N_BINS).all(), f"Bin numbers outside 1-{N_BINS}"
    assert (df["count"].dropna() >= 0).all()
    if MASK is not None:
        print(f"    bins partly masked: {(df['unmasked_frac'] < 1).sum()} | "
              f"set to NaN (<{MIN_UNMASKED:.0%} unmasked): {df['count'].isna().sum()}")
    # each chromosome's bins should tile it exactly with no gaps
    for c, length in chrom_sizes.items():
        sub = df[df["chrom"] == c]
        assert sub["start"].iloc[0] == 0 and sub["end"].iloc[-1] == length
        assert (sub["start"].iloc[1:].values == sub["end"].iloc[:-1].values).all()
    print(df.groupby("chrom")["count"].agg(["sum", "min", "max"]).to_string())
    zero = (df["count"] == 0).sum()
    print(f"    bins with zero reads: {zero} (expect very few)")
    check_saved(COV_BED)
    return df


def check_no_reads_lost(df, nuclear_reads, what):
    """
    [2] Sum of per-bin counts vs the nuclear total. Every read overlaps >= 1 bin,
    so the sum must be >= the total (ratio >= 1). It is slightly ABOVE 1 because
    reads crossing a bin edge are counted in both bins; the excess grows as bins
    get smaller (~read length / bin width). Only valid without a mask (masked
    counts are rescaled by the unmasked fraction).
    """
    if MASK is not None:
        print(f"    (read-sum check skipped for {what}: masked counts are rescaled)")
        return
    ratio = df["count"].sum() / nuclear_reads
    print(f"    sum of {what} counts / nuclear reads = {ratio:.4f} "
          f"(expect >= 1; excess = reads on bin edges)")
    assert ratio >= 0.999, f"{what}: {1 - ratio:.2%} of reads LOST between bins"
    if ratio > 1.05:
        print(f"    note: {ratio - 1:.1%} edge double-counting — normal for small bins")


def normalise(df, nuclear_reads):
    """Scale raw counts to reads per 10M nuclear reads."""
    norm = SCALE / nuclear_reads
    df = df.copy()
    df["norm_count"] = df["count"] * norm
    df.to_csv(NORM_BED, sep="\t", index=False)
    print(f"\n[Check] normalisation factor = {norm:.4f}  (nuclear reads = {nuclear_reads:,d})")
    # --- Validation: same factor on every row; NaN only where the mask set NaN
    ok = df["count"] > 0
    assert np.allclose(df.loc[ok, "norm_count"] / df.loc[ok, "count"], norm), \
        "Rows normalised with different factors"
    assert df["norm_count"].isna().sum() == df["count"].isna().sum(), "New NaNs after normalising"
    print(f"    median bin: {df['count'].median():,.0f} raw -> "
          f"{df['norm_count'].median():,.1f} per 10M")
    check_saved(NORM_BED)
    return df


def aggregate_bins(df, agg):
    """
    Aggregate normalised counts across chromosomes for each bin.
    Returns a long table: bin | group (autosome / chrX / all) | value
    """
    # --- Diagnostic: which chromosome-bins are extreme? A single hotspot
    #     (e.g. rDNA on chrI, 5S rDNA on chrV) can dominate a mean of 6 values.
    med = df["norm_count"].median()
    top = df.sort_values("norm_count", ascending=False).head(10).copy()
    top["x_median"] = (top["norm_count"] / med).round(1)
    print("\n[Check] top 10 chromosome-bins (x_median = fold over genome-wide median bin)")
    print(top[["chrom", "start", "end", "bin", "norm_count", "x_median"]].to_string(index=False))

    groups = {"autosome": AUTOSOMES, "chrX": SEX_CHROMS, "all": NUCLEAR}
    out = []
    for name, chroms in groups.items():
        sub = df[df["chrom"].isin(chroms)].copy()
        if agg == "log2mean":
            # mean of log2(norm + 1): outlier-robust, same transform as the
            # Ascaris log2 profiles (PSEUDOCOUNT = 1.0)
            sub["v"] = np.log2(sub["norm_count"] + PSEUDOCOUNT)
            g = sub.groupby("bin")["v"].mean().reset_index()
        else:
            g = sub.groupby("bin")["norm_count"].agg(agg).reset_index()
        g.columns = ["bin", "value"]
        g["group"] = name
        g["n_chrom"] = sub["chrom"].nunique()
        out.append(g)
    res = pd.concat(out, ignore_index=True).sort_values(["group", "bin"])

    # --- Validation: each group must have exactly N_BINS bins, and the right
    #     number of chromosomes (autosome 5, chrX 1, all 6)
    for name, chroms in groups.items():
        n = (res["group"] == name).sum()
        assert n == N_BINS, f"{name}: {n} bins (expected {N_BINS})"
        nc = res.loc[res["group"] == name, "n_chrom"].iloc[0]
        assert nc == len(chroms), f"{name}: {nc} chromosomes, expected {len(chroms)}"
    print(f"    chromosomes per group: autosome 5, chrX 1, all 6 — OK")

    # --- Validation: re-compute the 'all' value of the highest bin by hand
    #     (plain numpy, not groupby) to confirm the aggregation does what we expect
    chk = res[res["group"] == "all"].dropna(subset=["value"])
    if len(chk):
        b = int(chk.loc[chk["value"].idxmax(), "bin"])
        raw = df.loc[df["bin"] == b, "norm_count"].to_numpy(float)
        manual = {"mean": np.nanmean(raw), "median": np.nanmedian(raw),
                  "log2mean": np.nanmean(np.log2(raw + PSEUDOCOUNT))}[agg]
        got = chk.loc[chk["bin"] == b, "value"].iloc[0]
        assert np.isclose(manual, got), f"bin {b}: groupby {got} vs manual {manual}"
        print(f"    bin {b} ('all', {agg}) re-computed by hand: {manual:.3f} = {got:.3f} — OK")
    n_nan = res["value"].isna().sum()
    if n_nan:
        print(f"    note: {n_nan} group-bins are NaN (every chromosome masked there) — not plotted")

    res.to_csv(AGG_TSV, sep="\t", index=False)
    print(f"\n[Check] aggregated profile ({agg})")
    check_saved(AGG_TSV)
    print(res.groupby("group")[["value"]].describe().round(2).to_string())
    return res


def plot_profile(prof, title, outname, agg):
    """
    Scatter (per-bin value) + LOWESS line on a log2 y-axis; save PDF/PNG/SVG.

    y = log2(aggregated reads per 10M + 1). For --agg log2mean the values are
    already log2 (mean of log2 per chromosome), so they are plotted as they are.
    log2 keeps real signal levels, so 100-bin and 200-bin plots (and different
    samples) can be compared directly, unlike a z-score which rescales each plot.
    """
    prof = prof.sort_values("bin").dropna(subset=["value"])     # masked bins are NaN
    vals = prof["value"].to_numpy(dtype=float)
    # --- Validation: normalised counts can't be negative
    assert (vals >= 0).all(), "Negative values in aggregated profile"
    y = vals if agg == "log2mean" else np.log2(vals + PSEUDOCOUNT)
    print(f"    log2 range: {y.min():.2f} - {y.max():.2f} (median {np.median(y):.2f})")

    smooth = lowess(y, prof["bin"].to_numpy(), frac=LOWESS_FRAC, return_sorted=True)

    fig, ax = plt.subplots(figsize=(10, 5))
    # same style as the per-chromosome panels (plot_per_chromosome)
    ax.scatter(prof["bin"], y, s=12, color="steelblue", alpha=0.7)
    ax.plot(smooth[:, 0], smooth[:, 1], color="steelblue", lw=1.8)
    ax.set_xlim(0, N_BINS + 1)
    ax.set_xlabel(f"Chromosome position (bin; 1 = left end, {N_BINS} = right end)")
    ylab = "log2(R-loop reads per 10M + 1)"          # same label as per-chromosome plot
    ax.set_ylabel(ylab)
    ax.set_title(title)
    plt.tight_layout()

    for ext in FORMATS:
        path = f"{PLOTDIR}/{outname}.{ext}"
        fig.savefig(path, dpi=300, bbox_inches="tight")
        check_saved(path)
    plt.close(fig)


def plot_per_chromosome(norm_path, outname):
    """
    One panel per chromosome (chrI-V, chrX) in a single figure.

    x-axis: real position along the chromosome in Mb (bin midpoint), so
            chromosomes of different length are drawn to their own scale.
    y-axis: log2(normalised reads per 10M + 1), SHARED across panels so signal
            levels can be compared between chromosomes (z-score would hide that).
    Points = the N_BINS bins; line = LOWESS (frac = LOWESS_FRAC).
    """
    df = pd.read_csv(norm_path, sep="\t")
    # --- Validation: expected columns and N_BINS bins per chromosome
    need = {"chrom", "start", "end", "bin", "norm_count"}
    assert need.issubset(df.columns), f"Columns found: {list(df.columns)}"
    counts = df["chrom"].value_counts()
    for c in NUCLEAR:
        assert counts.get(c, 0) == N_BINS, f"{c}: {counts.get(c, 0)} bins (expected {N_BINS})"

    df["mid_mb"] = (df["start"] + df["end"]) / 2 / 1e6
    df["log2"] = np.log2(df["norm_count"] + PSEUDOCOUNT)

    # Shared y-limits with a little padding
    ymin, ymax = df["log2"].min(), df["log2"].max()
    pad = 0.05 * (ymax - ymin)

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=True)
    for ax, c in zip(axes.flat, NUCLEAR):
        sub = df[df["chrom"] == c].sort_values("start").dropna(subset=["log2"])
        smooth = lowess(sub["log2"], sub["mid_mb"], frac=LOWESS_FRAC, return_sorted=True)
        ax.scatter(sub["mid_mb"], sub["log2"], s=12, color="steelblue", alpha=0.7)
        ax.plot(smooth[:, 0], smooth[:, 1], color="steelblue", lw=1.8)
        ax.set_title(c)
        ax.set_xlim(0, sub["end"].max() / 1e6)
        ax.set_ylim(ymin - pad, ymax + pad)
        ax.set_xlabel("Position (Mb)")
        # per-chromosome summary printed for the log
        print(f"    {c:7s}: length {sub['end'].max()/1e6:5.2f} Mb | "
              f"log2 median {sub['log2'].median():.2f} | max bin {sub['log2'].max():.2f} "
              f"at {sub.loc[sub['log2'].idxmax(), 'mid_mb']:.2f} Mb")
    for ax in axes[:, 0]:
        ax.set_ylabel("log2(R-loop reads per 10M + 1)")
    fig.suptitle(f"C. elegans embryo R-loop profile per chromosome ({N_BINS} bins each){MASK_NOTE}")
    plt.tight_layout()
    for ext in FORMATS:
        path = f"{PLOTDIR}/{outname}.{ext}"
        fig.savefig(path, dpi=300, bbox_inches="tight")
        check_saved(path)
    plt.close(fig)


def count_fixed_windows(chrom_sizes, window, nuclear_reads):
    """
    Fixed-size windows (no proportional 100-bin scaling): each chromosome is
    tiled into `window`-bp windows from 0 to its end (last window is shorter).
    Counts use the same pysam filter as everywhere else, then are scaled to
    reads per 10M nuclear reads.
    """
    norm = SCALE / nuclear_reads
    rows = []
    with pysam.AlignmentFile(BAM, "rb") as bam:
        for c, length in chrom_sizes.items():
            for start in range(0, length, window):
                end = min(start + window, length)
                n, frac = count_region(bam, c, start, end)
                rows.append((c, start, end, masked_value(n, frac), round(frac, 4)))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "count", "unmasked_frac"])
    df["norm_count"] = df["count"] * norm

    # --- Validation checkpoint
    exp = sum(-(-L // window) for L in chrom_sizes.values())   # ceiling division
    print(f"\n[Check] fixed {window:,d}-bp windows: {len(df):,d} rows (expected {exp:,d})")
    assert len(df) == exp, "Window count mismatch"
    for c, L in chrom_sizes.items():
        assert df.loc[df["chrom"] == c, "end"].max() == L, f"{c} not tiled to its end"
    print(df.groupby("chrom")["count"].agg(["count", "sum", "median", "max"]).to_string())
    if MASK is not None:
        print(f"    windows set to NaN by the mask: {df['count'].isna().sum():,d} "
              f"(gaps in the track)")

    check_no_reads_lost(df, nuclear_reads, f"{window // 1000} kb window")
    out = win_tsv(window)
    df.to_csv(out, sep="\t", index=False)
    check_saved(out)
    return df


def parse_sizes(text):
    """
    Turn '--window' text into a list of window sizes in bp.
    Accepts comma-separated values with optional units, case-insensitive:
        '20kb' -> 20000   '20k' -> 20000   '1mb' -> 1000000   '20000' -> 20000
    """
    units = {"mb": 1_000_000, "m": 1_000_000, "kb": 1_000, "k": 1_000, "bp": 1, "": 1}
    sizes = []
    for item in text.lower().replace(" ", "").split(","):
        if not item:
            continue
        num = item.rstrip("kmbp")
        unit = item[len(num):]
        assert unit in units, f"Unknown unit in '{item}' (use bp, kb or mb)"
        bp = int(float(num) * units[unit])
        # --- Validation: sensible range, whole kb (file names use kb)
        assert 1_000 <= bp <= 1_000_000, f"'{item}' = {bp:,d} bp; use 1 kb - 1 Mb"
        assert bp % 1_000 == 0, f"'{item}' = {bp:,d} bp; use whole kb"
        sizes.append(bp)
    assert sizes, "No window size given"
    return sorted(set(sizes))


def parse_formats(text):
    """
    '--formats' text -> list of figure formats. PNG is always written (quick to
    view); svg and pdf are optional. e.g. 'png' | 'png,svg' | 'png,svg,pdf' | 'all'
    """
    allowed = ["png", "svg", "pdf"]
    t = text.lower().replace(" ", "")
    items = allowed if t == "all" else [x for x in t.split(",") if x]
    bad = [x for x in items if x not in allowed]
    assert not bad, f"--formats: unknown {bad}; choose from png, svg, pdf"
    return ["png"] + [x for x in ("svg", "pdf") if x in items]


def parse_bins(text):
    """
    '--bins' text -> list of bin counts per chromosome.
    Accepts '100', '100bins', '50,100,200' (case-insensitive).
    """
    out = []
    for item in text.lower().replace(" ", "").replace("bins", "").replace("bin", "").split(","):
        if not item:
            continue
        assert item.isdigit(), f"--bins value '{item}' is not a whole number"
        n = int(item)
        # --- Validation: >=10 so LOWESS has points; <=10000 (~1.4 kb bins on chrIII)
        assert 10 <= n <= 10_000, f"--bins {n}: use 10 - 10000"
        out.append(n)
    assert out, "No bin count given"
    return sorted(set(out))


def win_tsv(window):
    """File name for the fixed-window table (window size in the name)."""
    return f"{OUTDIR}/fixedwin_{window // 1000}kb_{LABEL}.norm.tsv"


def plot_fixed_windows(path, window, outname, trend_mb=1.0):
    """
    Browser-style coverage track for every chromosome in one figure.

    x-axis: position along the chromosome (Mb), linear, each panel to its own length.
    y-axis: log2(reads per 10M + 1) per window, SHARED across panels.
    Filled trace = every window. Dark line = rolling median over ~trend_mb Mb
    (a median, so single hotspots such as rDNA don't drag the trend line up).
    """
    df = pd.read_csv(path, sep="\t")
    need = {"chrom", "start", "end", "norm_count"}
    assert need.issubset(df.columns), f"Columns found: {list(df.columns)}"
    assert set(NUCLEAR).issubset(set(df["chrom"])), f"Chromosomes: {sorted(set(df['chrom']))}"

    df["mid_mb"] = (df["start"] + df["end"]) / 2 / 1e6
    df["log2"] = np.log2(df["norm_count"] + PSEUDOCOUNT)
    k = max(3, int(round(trend_mb * 1e6 / window)) | 1)        # odd window count
    # y-range from the 0.5th-99.9th percentile: shows real variation instead of a
    # solid block from 0, and stops a few rDNA-type hotspots squashing the scale
    lo, hi = df["log2"].quantile([0.005, 0.999])
    pad = 0.05 * (hi - lo)
    ymin, ymax = max(0, lo - pad), hi + pad

    fig, axes = plt.subplots(len(NUCLEAR), 1, figsize=(14, 2.2 * len(NUCLEAR)),
                             sharey=True)
    for ax, c in zip(axes, NUCLEAR):
        sub = df[df["chrom"] == c].sort_values("start")
        trend = sub["log2"].rolling(k, center=True, min_periods=1).median()
        ax.fill_between(sub["mid_mb"], ymin, sub["log2"], color="steelblue",
                        alpha=0.35, linewidth=0)
        ax.plot(sub["mid_mb"], trend, color="navy", lw=1.5)
        ax.set_xlim(0, sub["end"].max() / 1e6)
        ax.set_ylim(ymin, ymax)
        ax.set_ylabel(c, rotation=0, ha="right", va="center")
        n_clip = (sub["log2"] > ymax).sum()
        print(f"    {c:7s}: {len(sub):5d} windows | median log2 {sub['log2'].median():.2f} "
              f"| windows above y-limit: {n_clip}")
    axes[-1].set_xlabel("Position along chromosome (Mb)")
    fig.supylabel(f"log2(R-loop reads per 10M + 1) per {window // 1000} kb window")
    fig.suptitle(f"C. elegans embryo R-loop coverage — {window // 1000} kb windows "
                 f"(line = {trend_mb:g} Mb rolling median){MASK_NOTE}")
    plt.tight_layout()
    for ext in FORMATS:
        p2 = f"{PLOTDIR}/{outname}.{ext}"
        fig.savefig(p2, dpi=300, bbox_inches="tight")
        check_saved(p2)
    plt.close(fig)


def plot_level_overlay(profiles, n, agg, outname):
    """
    Compare masking levels: the 'all nuclear chromosomes' profile for each level
    on one plot (LOWESS lines + faint points), same log2 y-axis as other plots.
    profiles: {level_label: profile DataFrame (group == 'all')}
    """
    fig, ax = plt.subplots(figsize=(10, 5))
    colors = plt.cm.viridis(np.linspace(0, 0.85, len(profiles)))
    for (lab, prof), col in zip(profiles.items(), colors):
        prof = prof.sort_values("bin").dropna(subset=["value"])
        y = prof["value"].to_numpy(float)
        y = y if agg == "log2mean" else np.log2(y + PSEUDOCOUNT)
        sm = lowess(y, prof["bin"].to_numpy(), frac=LOWESS_FRAC, return_sorted=True)
        ax.scatter(prof["bin"], y, s=8, color=col, alpha=0.35)
        ax.plot(sm[:, 0], sm[:, 1], color=col, lw=2, label=lab)
        print(f"    {lab:>12s}: log2 median {np.median(y):.2f}, range {y.min():.2f}-{y.max():.2f}")
    ax.set_xlim(0, n + 1)
    ax.set_xlabel(f"Chromosome position (bin; 1 = left end, {n} = right end)")
    ax.set_ylabel("log2(R-loop reads per 10M + 1)")
    ax.set_title(f"C. elegans embryo R-loop profile — masking levels compared "
                 f"(all chromosomes, {n} bins, {agg})")
    ax.legend(title="Mask level", frameon=False)
    plt.tight_layout()
    for ext in FORMATS:
        path = f"{PLOTDIR}/{outname}.{ext}"
        fig.savefig(path, dpi=300, bbox_inches="tight")
        check_saved(path)
    plt.close(fig)


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="C. elegans DRIP-seq chromosome profile")
    ap.add_argument("--step", choices=["analysis", "plot", "all"], required=True)
    ap.add_argument("--agg", choices=["mean", "median", "log2mean"], default="mean",
                    help="Combine chromosomes per bin: mean (as Ascaris), median "
                         "(outlier-robust), or log2mean = mean of log2(norm+1)")
    ap.add_argument("--bins", default="100",
                    help="Scaled profile: number of bins per chromosome, e.g. 100 or "
                         "50,100,200 (default 100). Use 'none' to skip.")
    ap.add_argument("--window", default="20kb",
                    help="Fixed-size track: window size(s) in bp/kb/mb, e.g. 20kb or "
                         "10kb,50kb,1mb (default 20kb). Use 'none' to skip.")
    ap.add_argument("--formats", default="png,svg",
                    help="Figure formats: png is always saved; add svg and/or pdf, "
                         "e.g. png | png,svg | png,svg,pdf | all (default png,svg)")
    ap.add_argument("--font-size", type=float, default=FONT_SIZE,
                    help=f"Base font size in pt for all figure text (default {FONT_SIZE}). "
                         "Titles are +1/+2 pt, tick numbers and legend -2 pt.")
    ap.add_argument("--mask", default="none",
                    help="BED of regions to exclude (from signal_filter.py), or 'none'")
    ap.add_argument("--mask-level", default=None,
                    help="Masking level(s) = signal_filter fold(s), e.g. 5 or none,5,10, "
                         "or 10ext3 for the two-threshold mask (rnaseh_artifacts_10x_ext3x.bed). "
                         "Uses <mask-dir>/rnaseh_artifacts_<level>x.bed for each; 'none' "
                         "= unmasked. Runs the whole analysis once per level and adds an "
                         "overlay plot comparing levels. Overrides --mask.")
    ap.add_argument("--mask-dir", default=OUTDIR,
                    help="Folder holding the rnaseh_artifacts_<level>x.bed files (default OUTDIR)")
    args = ap.parse_args()

    FORMATS = parse_formats(args.formats)     # module-level name used by plot functions
    print(f"[Check] figure formats: {FORMATS}")
    if args.font_size != FONT_SIZE:
        set_font_size(args.font_size)         # re-apply with the requested base size

    bin_list = [] if args.bins.lower() == "none" else parse_bins(args.bins)
    windows = [] if args.window.lower() == "none" else parse_sizes(args.window)
    assert bin_list or windows, "Both --bins and --window are 'none' — nothing to do"
    print(f"[Check] bins per chromosome: {bin_list or 'skipped'}")
    print(f"[Check] fixed window sizes (bp): {windows or 'skipped'}")

    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(PLOTDIR, exist_ok=True)
    print(f"[Check] step={args.step} | agg={args.agg} | sample={SAMPLE}")
    print(f"    tables -> {OUTDIR}\n    plots  -> {PLOTDIR}")
    check_inputs()

    # ------------------- Which masking runs to do ---------------------------------------
    # Each run = (mask BED path or None). --mask-level gives several; --mask gives one.
    if args.mask_level:
        runs = []
        for item in args.mask_level.lower().replace(" ", "").split(","):
            if not item:
                continue
            if item in ("none", "0", "off"):
                runs.append(None)
                continue
            # Accepted: 10 | 10x | 10ext3 | 10x_ext3x  (ext = two-threshold mask)
            mm = re.fullmatch(r"(\d+(?:\.\d+)?)x?(?:_?ext(\d+(?:\.\d+)?)x?)?", item)
            assert mm, f"--mask-level '{item}': use e.g. 5, 10 or 10ext3"
            lvl = float(mm.group(1))
            ext = float(mm.group(2)) if mm.group(2) else None
            # --- Validation: fold levels must be > 1 (same rule as signal_filter.py)
            assert lvl > 1, f"--mask-level {item}: levels must be > 1 (or 'none')"
            if ext:
                assert 1 < ext < lvl, f"--mask-level {item}: ext must be > 1 and < {lvl:g}"
            tag = f"{lvl:g}x" + (f"_ext{ext:g}x" if ext else "")
            bed = f"{args.mask_dir}/rnaseh_artifacts_{tag}.bed"
            make = f"sbatch signal_filter.sh --fold {lvl:g}" + (f" --extend-fold {ext:g}" if ext else "")
            assert os.path.exists(bed), f"Mask {tag}: {bed} not found — make it with: {make}"
            runs.append(bed)
    else:
        runs = [None if args.mask.lower() == "none" else args.mask]
    print(f"[Check] masking runs: {[os.path.basename(r) if r else 'none' for r in runs]}")

    overlay = {}          # {n_bins: {level label: 'all' profile}} for the comparison plot

    for mask_bed in runs:
        # ---- set the mask for this run (globals used by the counting functions) ----
        if mask_bed:
            assert os.path.exists(mask_bed), f"mask BED not found: {mask_bed}"
            MASK = load_mask(mask_bed)
            # File-name tag from the BED name (rnaseh_artifacts_5x.bed -> maskRH5x) so
            # masked/unmasked results and different levels never overwrite each other
            # capture the FULL tag (10x or 10x_ext3x) — taking only the first
            # number would give the extended mask the same label as plain 10x
            m = re.search(r"(\d+(?:\.\d+)?x(?:_ext\d+(?:\.\d+)?x)?)\.bed$",
                          os.path.basename(mask_bed))
            LABEL = f"{SAMPLE}_maskRH{m.group(1)}" if m else f"{SAMPLE}_masked"
            level_name = m.group(1) if m else os.path.basename(mask_bed)
            MASK_NOTE = f"\nRNase H-resistant regions masked ({os.path.basename(mask_bed)})"
        else:
            MASK, LABEL, MASK_NOTE, level_name = None, SAMPLE, "", "none"
        print(f"\n################ mask level: {level_name}  (label {LABEL}) ################")

        # Chromosome sizes + normalisation total, per run (the total depends on the mask)
        _cache = {}

        def counting_inputs():
            if not _cache:
                print("[0] Checking chromosome names in chrom.sizes and BAM")
                _cache["sizes"] = read_chrom_sizes(GENOME, NUCLEAR)
                check_bam_contigs(BAM, _cache["sizes"])
                print("[1] Counting nuclear reads (chrI-V, chrX) for normalisation")
                _cache["nuclear"] = count_nuclear_reads(BAM, NUCLEAR)
            return _cache["sizes"], _cache["nuclear"]

        # ---------------- Scaled-bin profiles (one pass per bin count) ----------------
        for n in bin_list:
            set_bins(n)
            print(f"\n========== {n} bins per chromosome ==========")
            need_count = args.step in ("analysis", "all") or not os.path.exists(NORM_BED)
            if need_count:
                if args.step == "plot":
                    print(f"    {os.path.basename(NORM_BED)} not found — counting {n} bins now")
                sizes, nuclear = counting_inputs()
                print(f"[2] Building {n} bins per chromosome and counting reads")
                cov = make_bins_and_coverage(sizes)
                check_no_reads_lost(cov, nuclear, f"{n}-bin")
                print("[3] Normalising")
                cov = normalise(cov, nuclear)
            else:
                cov = pd.read_csv(NORM_BED, sep="\t")      # saved table, no BAM needed
                print(f"    using saved table (no recounting): {NORM_BED}")
                validate_norm_table(cov, n, os.path.basename(NORM_BED))
                warn_if_stale(NORM_BED, [BAM, mask_bed])
            print(f"[4] Aggregating across chromosomes ({args.agg})")
            prof = aggregate_bins(cov, args.agg)
            overlay.setdefault(n, {})[level_name] = prof[prof["group"] == "all"]

            if args.step in ("plot", "all"):
                print("[5] Plotting combined profiles")
                labels = {"autosome": "Autosomes (chrI–V)", "chrX": "chrX",
                          "all": "All nuclear chromosomes"}
                for grp, lab in labels.items():
                    plot_profile(prof[prof["group"] == grp],
                                 f"C. elegans embryo R-loop chromosome profile — {lab} "
                                 f"({n} bins, {args.agg}){MASK_NOTE}",
                                 f"chrom_profile_{LABEL}_{n}bins_{grp}_{args.agg}",
                                 args.agg)
                print("[6] Per-chromosome panels (single figure)")
                plot_per_chromosome(NORM_BED, f"chrom_profile_{LABEL}_{n}bins_per_chromosome")

        # ---------------- Fixed-size windows (one pass per size) ----------------------
        for w in windows:
            print(f"\n========== fixed {w // 1000} kb windows ==========")
            wpath = win_tsv(w)
            if args.step in ("analysis", "all") or not os.path.exists(wpath):
                sizes, nuclear = counting_inputs()
                print(f"[4b] Counting reads in fixed {w:,d}-bp windows")
                count_fixed_windows(sizes, w, nuclear)
            else:
                print(f"    using saved table (no recounting): {wpath}")
                warn_if_stale(wpath, [BAM, mask_bed])
            if args.step in ("plot", "all"):
                print(f"[7] Fixed-window coverage track ({w // 1000} kb), all chromosomes")
                plot_fixed_windows(wpath, w, f"chrom_profile_{LABEL}_fixedwin_{w // 1000}kb")

    # ------------------- Compare masking levels (only if more than one) -----------------
    if len(runs) > 1 and args.step in ("plot", "all"):
        tag = "_".join(overlay[next(iter(overlay))].keys()) if overlay else ""
        for n, profs in overlay.items():
            print(f"\n========== masking levels compared ({n} bins) ==========")
            plot_level_overlay(profs, n, args.agg,
                               f"chrom_profile_{SAMPLE}_{n}bins_masklevels_{tag}_{args.agg}")

    # ------------------- [Done] summary of everything written ---------------------------
    print(f"\n[Done] {len(SAVED)} files written this run:")
    for p in SAVED:
        assert os.path.exists(p), f"File listed as saved is missing: {p}"
        print(f"    {os.path.getsize(p) / 1024:>10,.1f} KB  {p}")
    if args.step in ("plot", "all"):
        n_fig = sum(p.endswith(tuple(FORMATS)) and p.startswith(PLOTDIR) for p in SAVED)
        assert n_fig > 0, "Plot step ran but no figures were saved"
        print(f"    figures: {n_fig} ({', '.join(FORMATS)})")
    print("\nDone.")
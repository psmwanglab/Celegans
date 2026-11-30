#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
signal_filter.py
================
Find RNase H-RESISTANT artifact regions in a DRIP-seq experiment, save them as a
BED file, and write a bigWig of the DRIP (untreated) signal with those regions
removed — for the genome browser and for masking downstream analyses.

Why the RNase H-treated library?
    RNase H digests the RNA strand of RNA:DNA hybrids, so true R-loop signal
    disappears after treatment. A region that is STILL a tall spike in the
    treated library is therefore not R-loop signal — typically a repeat /
    collapsed multi-copy region (rDNA, satellites) or a mapping artefact.
    Same idea as the ENCODE blacklist (Amemiya et al. 2019, Sci Rep), which
    uses input libraries instead.

Steps
    1. Count treated reads in fixed windows (default 1 kb) over chrI-V + chrX.
    2. Flag windows with reads > FOLD x (median window) and >= MIN_READS.
       2b. OPTIONAL two-threshold mode (--extend-fold, e.g. 3): windows from
           step 2 are "cores"; each core is extended into the unbroken run of
           neighbouring windows still > EXTEND_FOLD x median. A block is then
           masked out to its real edges, while blocks that never pass FOLD are
           still left alone (hysteresis thresholding, as peak callers use to
           trace peak edges). Files get an _ext<N>x tag, e.g.
           rnaseh_artifacts_10x_ext3x.bed
    3. Pad each flagged window (default 1 kb each side) and merge neighbours.
    4. Write BED:   rnaseh_artifacts_<FOLD>x.bed   (chrom start end name max_fold)
       and bigBed:  rnaseh_artifacts_<FOLD>x.bb    (for UCSC track hubs; needs the
                    UCSC tool bedToBigBed on PATH, e.g. conda ucsc-bedtobigbed)
    5. Write bigWig of the untreated sample, reads per 10M nuclear reads,
       with masked bins LEFT OUT (gaps in the browser, not zeros):
                    <sample>_maskRH<FOLD>x_<BIN>bp.bw
       Normalisation total also excludes reads inside masked regions.

Usage
-----
    sbatch signal_filter.sh                       # defaults (auto-find treated BAM)
    sbatch signal_filter.sh --fold 10             # stricter: only >10x spikes
    sbatch signal_filter.sh --fold 10 --extend-fold 3   # 10x cores, extended to 3x edges
    sbatch signal_filter.sh --bigwig-bin 100      # coarser bigWig
    python signal_filter.py                                  # uses TREATED_BAM / SAMPLE_BAM
    python signal_filter.py --treated T.bam --sample U.bam --outdir OUT
"""

# =============================================================================
# Imports
# =============================================================================
import argparse
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pysam

# =============================================================================
# Defaults (edit here, or override on the command line)
# =============================================================================
GENOME = "/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size"
OUTDIR = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/misfiles"
# ---- Sample files: EDIT THESE (command-line --treated / --sample override them) ----
TREATED_BAM = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam"
SAMPLE_BAM = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam"

NUCLEAR = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]   # chrM excluded
SCALE = 10_000_000          # signal unit: reads per 10M nuclear reads
MIN_READS = 10              # a treated window also needs >= this many reads to be flagged


# =============================================================================
# Helpers
# =============================================================================
def parse_bp(text):
    """'1kb' -> 1000, '500bp' -> 500, '50' -> 50, '1.5kb' -> 1500."""
    t = str(text).lower().replace(" ", "")
    for unit, mult in (("mb", 1_000_000), ("kb", 1_000), ("k", 1_000), ("bp", 1)):
        if t.endswith(unit):
            return int(float(t[: -len(unit)]) * mult)
    return int(float(t))


def read_chrom_sizes(path, chroms):
    """chrom.sizes -> {chrom: length} for the requested chromosomes (blank lines skipped)."""
    sizes = {}
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 2:
                sizes[parts[0]] = int(parts[1])
    missing = [c for c in chroms if c not in sizes]
    # --- Validation: catches 'I' vs 'chrI' naming mismatches
    assert not missing, f"Not in chrom.sizes: {missing}. Found: {list(sizes)}"
    return {c: sizes[c] for c in chroms}


def check_bam(path, chroms):
    """BAM exists, is indexed, and uses the same chromosome names."""
    assert os.path.exists(path), f"BAM not found: {path}"
    with pysam.AlignmentFile(path, "rb") as bam:
        assert bam.has_index(), f"No index for {path} — run samtools index"
        missing = [c for c in chroms if c not in bam.references]
    assert not missing, f"{os.path.basename(path)} lacks {missing}"


def keep_read(r):
    """Same read filter as pysam read_callback='all' / chrom_profile.py."""
    return not (r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate)


# =============================================================================
# Step 1-4: find artifacts in the RNase H-treated library -> BED
# =============================================================================
def pad_and_merge(hits, chrom_sizes, pad):
    """
    Pad each flagged window by `pad` bp on both sides (clipped to the chromosome)
    and merge windows that overlap or touch. Returns [chrom, start, end, max_fold].
    """
    merged = []
    for c, L in chrom_sizes.items():
        cur = None
        h = hits[hits["chrom"] == c].sort_values("start")
        for st, en, fd in zip(h["start"], h["end"], h["fold"]):
            st, en = max(0, st - pad), min(L, en + pad)
            if cur and st <= cur[2]:                      # overlaps/touches -> extend
                cur[2] = max(cur[2], en)
                cur[3] = max(cur[3], fd)
            else:
                if cur:
                    merged.append(cur)
                cur = [c, st, en, fd]
        if cur:
            merged.append(cur)
    return merged


def extend_cores(df, core, thr_ext):
    """
    Two-threshold (hysteresis) flagging, the way peak callers trace peak edges.

    core    : boolean Series, windows above the HIGH threshold (e.g. 10x median)
    thr_ext : LOW threshold in reads (e.g. 3x median)

    A window is kept if it is above the LOW threshold AND belongs to an unbroken
    run of above-LOW windows that contains at least one core window. So a block
    is masked out to where its signal drops below the low threshold, but a block
    that never reaches the high threshold is still NOT masked.

    Example (one chromosome, H = above high, L = above low only, . = below low):
        windows : .  L  L  H  H  L  .  L  L  .
        kept    : .  x  x  x  x  x  .  .  .  .     (right-hand L L has no core)
    """
    above = (df["count"] > thr_ext).to_numpy()
    is_core = core.to_numpy()
    keep = np.zeros(len(df), dtype=bool)
    # windows were built chromosome by chromosome in genomic order, so the row
    # positions for each chromosome are already sorted by start
    for c, idx in df.groupby("chrom", sort=False).indices.items():
        a, k = above[idx], is_core[idx]
        # run label: increases at every below-LOW window, so each unbroken run of
        # above-LOW windows shares one label
        run_id = np.cumsum(~a)
        core_runs = np.unique(run_id[k])
        keep[idx] = a & np.isin(run_id, core_runs)
    # --- Validation: every core window survives; extension only ever ADDS windows
    assert keep[is_core].all(), "A core window was lost during extension"
    return pd.Series(keep, index=df.index)


def find_artifacts(treated_bam, chrom_sizes, win, fold, pad, out_bed, ext_fold=None):
    rows = []
    with pysam.AlignmentFile(treated_bam, "rb") as bam:
        for c, L in chrom_sizes.items():
            for st in range(0, L, win):
                en = min(st + win, L)
                rows.append((c, st, en, bam.count(contig=c, start=st, stop=en,
                                                  read_callback="all")))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "count"])
    med = df["count"].median()
    # --- Validation: need background coverage to compare against
    assert med > 0, "Median treated window count is 0 — use a larger --win"
    thr = max(fold * med, MIN_READS)
    df["fold"] = df["count"] / med
    core = df["count"] > thr

    print(f"[1] Treated library: {os.path.basename(treated_bam)}")
    print(f"    {len(df):,d} windows of {win:,d} bp | median {med:.1f} reads/window")
    print(f"    core threshold: > {thr:.1f} reads ({fold:g}x median, min {MIN_READS})")
    print(f"    core windows: {int(core.sum()):,d} ({100 * core.mean():.2f}%)")

    if ext_fold:
        # ---- Two thresholds: extend each core block out to its real edges ----
        thr_ext = max(ext_fold * med, MIN_READS)
        # --- Validation: the low threshold must really be lower
        assert thr_ext < thr, (f"extension threshold ({thr_ext:.1f} reads) is not below the "
                               f"core threshold ({thr:.1f}) — use a smaller --extend-fold")
        keep = extend_cores(df, core, thr_ext)
        hits = df[keep]
        added = int(keep.sum() - core.sum())
        print(f"    extension threshold: > {thr_ext:.1f} reads ({ext_fold:g}x median)")
        print(f"    windows added by extension: {added:,d} "
              f"(total flagged {int(keep.sum()):,d})")
        # windows above the LOW threshold that were NOT attached to any core
        # (left unmasked on purpose — shows the extension is not just a lower cutoff)
        lone = int(((df["count"] > thr_ext) & ~keep).sum())
        print(f"    above {ext_fold:g}x but not touching a core (left unmasked): {lone:,d}")
    else:
        hits = df[core]
    print(f"    windows flagged: {len(hits):,d} ({100 * len(hits) / len(df):.2f}%)")

    # --- Pad and merge per chromosome
    merged = pad_and_merge(hits, chrom_sizes, pad)

    bed = pd.DataFrame(merged, columns=["chrom", "start", "end", "max_fold"])
    bed.insert(3, "name", [f"RNaseH_resistant_{i + 1}" for i in range(len(bed))])
    bed["max_fold"] = bed["max_fold"].round(1)
    bed.to_csv(out_bed, sep="\t", index=False, header=False)

    # --- Summary / validation
    genome = sum(chrom_sizes.values())
    masked = int((bed["end"] - bed["start"]).sum())
    assert (bed["end"] > bed["start"]).all(), "Empty interval in BED"
    print(f"[2] Merged artifact regions: {len(bed):,d} | {masked / 1e3:,.0f} kb "
          f"= {100 * masked / genome:.2f}% of chrI-V + X")
    if masked / genome > 0.10:
        print("    WARNING: >10% of the genome masked — consider a higher --fold")
    print(bed.groupby("chrom").size().reindex(chrom_sizes.keys(), fill_value=0)
          .rename("regions").to_string())
    print("    strongest 10 regions (max_fold = treated reads / median window):")
    print(bed.sort_values("max_fold", ascending=False).head(10).to_string(index=False))

    if ext_fold:
        # ---- How much did the extension change each region? ----
        # Rebuild the core-only regions (what --fold alone would give) and compare
        core_only = pd.DataFrame(pad_and_merge(df[core], chrom_sizes, pad),
                                 columns=["chrom", "start", "end", "max_fold"])
        core_bp = int((core_only["end"] - core_only["start"]).sum())
        print(f"\n[2a] Extension vs core only ({fold:g}x alone): "
              f"{core_bp / 1e3:,.0f} kb -> {masked / 1e3:,.0f} kb masked "
              f"(+{(masked - core_bp) / 1e3:,.0f} kb)")
        # --- Validation: every core-only region lies inside one extended region
        for r in core_only.itertuples():
            inside = bed[(bed["chrom"] == r.chrom) & (bed["start"] <= r.start)
                         & (bed["end"] >= r.end)]
            assert len(inside) == 1, f"core region {r.chrom}:{r.start}-{r.end} not covered"
        # bp added per extended region; the top ones are worth viewing in UCSC
        def core_bp_inside(r):
            """bp of core-only regions that sit inside extended region r."""
            m = ((core_only["chrom"] == r.chrom) & (core_only["start"] >= r.start)
                 & (core_only["end"] <= r.end))
            return int((core_only.loc[m, "end"] - core_only.loc[m, "start"]).sum())

        ext = bed.copy()
        ext["core_bp"] = [core_bp_inside(r) for r in bed.itertuples()]
        ext["final_bp"] = ext["end"] - ext["start"]
        ext["added_bp"] = ext["final_bp"] - ext["core_bp"]
        ext["locus"] = (ext["chrom"] + ":" + (ext["start"] + 1).astype(str) + "-"
                        + ext["end"].astype(str))
        print("    regions extended the most (paste the locus into UCSC to check):")
        print(ext.sort_values("added_bp", ascending=False).head(10)
              [["locus", "core_bp", "final_bp", "added_bp", "max_fold"]].to_string(index=False))

    print(f"    Saved: {out_bed}")
    return bed


def write_bigbed(bed, genome, out_bb):
    """
    BED -> bigBed for the genome browser (UCSC track hubs only accept big* files).
    Written as BED4 with the fold in the name (e.g. RNaseH_resistant_3_12.3x) so
    the strength shows when you click a region. Uses UCSC bedToBigBed; if it is not
    installed, the step is skipped with a message (the plain BED is still written).
    """
    tool = shutil.which("bedToBigBed")
    if tool is None:
        print("    WARNING: bedToBigBed not found on PATH — bigBed (.bb) NOT written.")
        print("    Get it once (no conda needed), then set BEDTOBIGBED in signal_filter.sh:")
        print("      wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedToBigBed")
        print("      chmod +x bedToBigBed")
        return None
    tmp = out_bb.replace(".bb", ".bed4.tmp")
    b4 = bed.copy()
    b4["name"] = b4["name"] + "_" + b4["max_fold"].astype(str) + "x"
    # bedToBigBed needs byte-order sort on chrom, then numeric start (= LC_ALL=C sort)
    b4 = b4.sort_values(["chrom", "start"], key=lambda col: col if col.name == "start"
                        else col.map(lambda x: x.encode()))
    b4[["chrom", "start", "end", "name"]].to_csv(tmp, sep="\t", index=False, header=False)
    res = subprocess.run([tool, "-type=bed4", tmp, genome, out_bb],
                         capture_output=True, text=True)
    os.remove(tmp)
    # --- Validation: tool succeeded and wrote a non-empty file
    if res.returncode != 0 or not os.path.exists(out_bb) or os.path.getsize(out_bb) == 0:
        print(f"    WARNING: bedToBigBed failed:\n{res.stderr.strip()}")
        return None
    print(f"    Saved: {out_bb} ({len(b4):,d} regions)")
    return out_bb


def bed_to_mask(bed):
    """BED DataFrame -> {chrom: (sorted starts, sorted ends)}."""
    return {c: (g.sort_values("start")["start"].to_numpy(),
                g.sort_values("start")["end"].to_numpy())
            for c, g in bed.groupby("chrom")}


# =============================================================================
# Step 5: masked bigWig of the DRIP sample
# =============================================================================
def write_masked_bigwig(sample_bam, chrom_sizes, mask, bin_bp, out_bw):
    """
    One pass over the BAM per chromosome: each read goes to the bin holding its
    alignment midpoint. Value = reads per 10M nuclear reads (masked reads
    excluded from the total). Bins touching a masked region are not written.
    """
    import pyBigWig       # imported here so the BED step still runs if it's missing

    per_chrom = {}
    total_kept = 0
    with pysam.AlignmentFile(sample_bam, "rb") as bam:
        for c, L in chrom_sizes.items():
            nb = -(-L // bin_bp)                                 # ceiling division
            mids = np.fromiter(((r.reference_start + r.reference_end) // 2
                                for r in bam.fetch(c)
                                if keep_read(r) and r.reference_end is not None),
                               dtype=np.int64)
            counts = np.bincount(np.clip(mids // bin_bp, 0, nb - 1), minlength=nb)
            keep = np.ones(nb, dtype=bool)
            if c in mask:
                for a, b in zip(*mask[c]):
                    keep[int(a) // bin_bp: -(-int(b) // bin_bp)] = False
            per_chrom[c] = (counts, keep)
            total_kept += int(counts[keep].sum())
            print(f"    {c:7s}: {len(mids):>11,d} reads | {int(counts[~keep].sum()):>9,d} "
                  f"in masked bins | {int((~keep).sum()):,d}/{nb:,d} bins masked")

    # --- Validation: masking must not remove most of the library
    assert total_kept > 100_000, f"Only {total_kept} reads left after masking"
    norm = SCALE / total_kept
    print(f"[4] Normalisation: {total_kept:,d} nuclear reads outside masked regions "
          f"-> factor {norm:.4f} (reads per 10M)")

    bw = pyBigWig.open(out_bw, "w")
    bw.addHeader([(c, L) for c, L in chrom_sizes.items()])
    written = 0
    for c, L in chrom_sizes.items():
        counts, keep = per_chrom[c]
        idx = np.flatnonzero(keep)
        starts = idx * bin_bp
        ends = np.minimum(starts + bin_bp, L)
        if len(idx):
            bw.addEntries([c] * len(idx), starts.tolist(), ends=ends.tolist(),
                          values=(counts[idx] * norm).astype(float).tolist())
        written += len(idx)
    bw.close()

    # --- Validation: re-open; chromosomes match and every masked region is empty
    chk = pyBigWig.open(out_bw)
    assert set(chk.chroms()) == set(chrom_sizes), "bigWig chromosome mismatch"
    for c, (st, en) in mask.items():
        for a, b in zip(st, en):
            assert not chk.intervals(c, int(a), int(b)), f"{c}:{a}-{b} still has signal"
    chk.close()
    print("    check: no signal inside any masked region")
    print(f"[5] bigWig: {written:,d} bins of {bin_bp} bp written -> {out_bw}")


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Signal filter: RNase H-resistant artifact BED + masked bigWig")
    ap.add_argument("--treated", default=TREATED_BAM,
                    help="RNase H-treated BAM (indexed); default TREATED_BAM at top of script")
    ap.add_argument("--sample", default=SAMPLE_BAM, help="DRIP (untreated) BAM for the bigWig")
    ap.add_argument("--genome", default=GENOME, help="chrom.sizes file")
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--fold", type=float, default=5.0,
                    help="Flag treated windows > FOLD x median (default 5; higher = less masked)")
    ap.add_argument("--extend-fold", default="none",
                    help="Two-threshold mode: extend each >FOLD core block into neighbouring "
                         "windows still > EXTEND_FOLD x median, e.g. 3 (default none = off). "
                         "Output gets an _ext<N>x tag so plain masks are not overwritten.")
    ap.add_argument("--win", default="1kb", help="Window for finding spikes (default 1kb)")
    ap.add_argument("--pad", default="1kb", help="Padding each side of a hit (default 1kb)")
    ap.add_argument("--bigwig-bin", default="50bp",
                    help="bigWig resolution, e.g. 50bp, 100bp, 1kb, or 'none' (default 50bp)")
    args = ap.parse_args()

    win, pad = parse_bp(args.win), parse_bp(args.pad)
    assert args.fold > 1, "--fold must be > 1"
    ext_fold = None if args.extend_fold.lower() in ("none", "off", "0") else float(args.extend_fold)
    if ext_fold:
        # --- Validation: 1 < extend-fold < fold (1x would mask everything near a core)
        assert 1 < ext_fold < args.fold, \
            f"--extend-fold {ext_fold:g} must be > 1 and < --fold {args.fold:g}"
    # file-name tag shared by BED, bigBed and bigWig, e.g. 10x or 10x_ext3x
    tag = f"{args.fold:g}x" + (f"_ext{ext_fold:g}x" if ext_fold else "")
    assert 100 <= win <= 100_000, "--win: use 100 bp - 100 kb"
    assert 0 <= pad <= 100_000, "--pad: use 0 - 100 kb"
    bw_bin = None if args.bigwig_bin.lower() == "none" else parse_bp(args.bigwig_bin)
    if bw_bin:
        assert 10 <= bw_bin <= 10_000, "--bigwig-bin: use 10 bp - 10 kb"
    os.makedirs(args.outdir, exist_ok=True)

    print(f"[0] treated: {args.treated}\n    sample:  {args.sample}")
    print(f"    fold {args.fold:g} | extend-fold {f'{ext_fold:g}' if ext_fold else 'off'} | "
          f"win {win:,d} bp | pad {pad:,d} bp | "
          f"bigWig {f'{bw_bin} bp' if bw_bin else 'off'}")
    sizes = read_chrom_sizes(args.genome, NUCLEAR)
    check_bam(args.treated, NUCLEAR)
    check_bam(args.sample, NUCLEAR)

    out_bed = f"{args.outdir}/rnaseh_artifacts_{tag}.bed"
    bed = find_artifacts(args.treated, sizes, win, args.fold, pad, out_bed, ext_fold)
    if len(bed):
        print("[2b] bigBed of the artifact regions")
        write_bigbed(bed, args.genome, out_bed.replace(".bed", ".bb"))
    else:
        print("[2b] no artifact regions — bigBed not written")

    if bw_bin:
        print("[3] Writing masked bigWig of the DRIP sample")
        stem = os.path.basename(args.sample).replace(".filter.bam", "").replace(".bam", "")
        out_bw = f"{args.outdir}/{stem}_maskRH{tag}_{bw_bin}bp.bw"
        write_masked_bigwig(args.sample, sizes, bed_to_mask(bed), bw_bin, out_bw)

    print("\nDone.")
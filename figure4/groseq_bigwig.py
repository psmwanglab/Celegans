#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
groseq_bigwig.py
================
Makes strand-specific GRO-seq (global run-on sequencing) signal tracks (bigWig) for
the genome browser (IGV / UCSC), from the BAM made by groseq_process.sh.

What it does
------------
1. Takes the 5' END of every uniquely mapped read (MAPQ >= MIN_MAPQ) on chrI-V + X,
   the same way groseq_counts.py counts reads (= position of engaged Pol II).
2. Counts 5' ends per strand in bins of --bin bp (default 50 bp: wide enough that a
   transcribed gene gives a solid track, narrow enough to see promoter peaks).
3. Optional strand check (--genes): GRO-seq reads should mostly be SENSE to genes.
   If most are antisense, the library is reverse-stranded and the strands are swapped
   (same rule as groseq_counts.py).
4. Normalizes to RPKM (reads per kilobase per million nuclear reads), the same unit
   as groseq_counts.py:
       value = reads in bin / (bin size in kb) / (nuclear reads in millions)
   Why RPKM and not CPM per bin: CPM in a small bin is tiny (1 read in 10 M = 0.1),
   so the track looks flat on a 0-100 browser scale. RPKM is a read DENSITY, so it
   does not depend on the bin size, and transcribed genes typically fall around
   1-100 -> the tracks read well on a fixed 0-100 scale.
   chrM / unplaced reads are not counted, so they cannot distort the scale.
5. Writes two bigWigs, both with POSITIVE values (so any 0-to-N browser scale shows
   them; the strand is told apart by name and colour):
       <out>_plus.bw    transcription on the + strand
       <out>_minus.bw   transcription on the - strand
   Use --negative-minus to store the - strand as negative values instead (strands
   above / below zero when overlaid, as in Core et al. 2008 Science); then the
   browser scale must include negative numbers.
6. Writes <out>_tracks.txt: ready-to-paste UCSC custom-track lines with display
   settings that make the signal visible (fixed 0-100 scale, 'maximum' windowing so
   peaks are not averaged away when zoomed out, light smoothing, blue + / red - colours).

Inputs : one indexed BAM (groseq_process.sh: groseq/bam/<sample>.bam + .bai)
Outputs: <out>_plus.bw, <out>_minus.bw, <out>_tracks.txt
Needs  : pysam, pyBigWig, numpy (all in the 'project' conda env)

Usage
-----
    python groseq_bigwig.py --bam groseq/bam/SRR639126.bam --out groseq/bigwig/SRR639126 \
        --genes misc_files/ce11genes.sorted.bed --bin 10
"""

import argparse
import os

import numpy as np
import pandas as pd
import pysam
import pyBigWig

NUCLEAR = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
MIN_MAPQ = 10        # bowtie2: MAPQ >= 10 ~ uniquely placed reads (same as groseq_counts.py)


def count_5prime_ends(bam_path, bin_bp):
    """
    One pass over the BAM. Returns {chrom: (plus_bins, minus_bins)}, chrom lengths,
    and the number of reads used. Each read adds 1 to the bin holding its 5' end:
    + strand read -> leftmost base; - strand read -> rightmost base.
    """
    bins, lengths, total = {}, {}, 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        assert bam.has_index(), f"{bam_path} has no index (run: samtools index {bam_path})"
        missing = [c for c in NUCLEAR if c not in bam.references]
        assert not missing, f"BAM lacks {missing} — is it aligned to ce11?"
        for c in NUCLEAR:
            L = bam.get_reference_length(c)
            n_bins = L // bin_bp + 1
            plus = np.zeros(n_bins, dtype=np.int64)
            minus = np.zeros(n_bins, dtype=np.int64)
            for r in bam.fetch(c):
                if (r.is_unmapped or r.is_secondary or r.is_supplementary or
                        r.mapping_quality < MIN_MAPQ):
                    continue
                if r.is_reverse:
                    minus[(r.reference_end - 1) // bin_bp] += 1
                else:
                    plus[r.reference_start // bin_bp] += 1
            bins[c] = (plus, minus)
            lengths[c] = L
            total += int(plus.sum() + minus.sum())
            print(f"    {c}: {L:,d} bp | + {plus.sum():,d} | - {minus.sum():,d} reads")
    # --- Validation: there must be reads to normalize by
    assert total > 0, f"No usable reads (MAPQ >= {MIN_MAPQ}) in {bam_path}"
    return bins, lengths, total


def sense_fraction(bins, genes_bed, bin_bp):
    """Fraction of read 5' ends inside genes that are on the gene's strand."""
    g = pd.read_csv(genes_bed, sep="\t", header=None, usecols=range(6),
                    names=["chrom", "start", "end", "gene", "score", "strand"])
    g = g[g["chrom"].isin(NUCLEAR) & g["strand"].isin(["+", "-"])]
    assert len(g) > 0, f"No usable genes (chrI-V/X, strand +/-) in {genes_bed}"
    sense = anti = 0
    for c, sub in g.groupby("chrom"):
        plus, minus = bins[c]
        cp = np.concatenate([[0], np.cumsum(plus)])     # prefix sums -> fast range sums
        cm = np.concatenate([[0], np.cumsum(minus)])
        s, e = sub["start"].to_numpy() // bin_bp, sub["end"].to_numpy() // bin_bp + 1
        p, m = cp[e] - cp[s], cm[e] - cm[s]
        on_plus = (sub["strand"] == "+").to_numpy()
        sense += int(np.where(on_plus, p, m).sum())
        anti += int(np.where(on_plus, m, p).sum())
    return sense / max(sense + anti, 1), sense + anti


def write_bigwig(path, lengths, bins, which, scale, sign, bin_bp):
    """Write one strand (which = 0 plus, 1 minus) as RPKM; empty bins are skipped."""
    bw = pyBigWig.open(path, "w")
    bw.addHeader([(c, lengths[c]) for c in NUCLEAR])     # header order = chrom order below
    for c in NUCLEAR:
        counts = bins[c][which]
        idx = np.nonzero(counts)[0]                       # only bins with reads
        if len(idx) == 0:
            continue
        starts = idx * bin_bp
        ends = np.minimum(starts + bin_bp, lengths[c])    # last bin stops at chrom end
        vals = sign * counts[idx] * scale
        bw.addEntries([c] * len(idx), starts.tolist(), ends=ends.tolist(),
                      values=vals.astype(float).tolist())
    bw.close()
    # --- Validation: file opens and holds data
    chk = pyBigWig.open(path)
    s = chk.header()
    chk.close()
    assert s["nBasesCovered"] > 0, f"{path} is empty"
    print(f"    Saved: {path} | bases covered {s['nBasesCovered']:,d}")


def write_track_lines(path, name, url_base, minus_negative):
    """
    UCSC custom-track lines for the two bigWigs. Settings chosen so the signal shows:
      viewLimits=0:100          fixed scale, so samples / regions are comparable
      windowingFunction         'maximum' keeps peaks when many bins share one pixel
                                ('minimum' for a negative - strand, whose peaks are < 0)
      smoothingWindow=2         light smoothing of neighbouring bins
    """
    url = url_base.rstrip("/") + "/"
    minus_win = "minimum" if minus_negative else "maximum"
    minus_lim = "-100:0" if minus_negative else "0:100"
    lines = [
        f'track type=bigWig name="{name}_plus" description="GRO-seq {name} + strand (RPKM)" '
        f'color=0,0,255 autoScale=off viewLimits=0:100 windowingFunction=maximum '
        f'smoothingWindow=2 visibility=full bigDataUrl={url}{name}_plus.bw',
        f'track type=bigWig name="{name}_minus" description="GRO-seq {name} - strand (RPKM)" '
        f'color=255,0,0 autoScale=off viewLimits={minus_lim} windowingFunction={minus_win} '
        f'smoothingWindow=2 visibility=full bigDataUrl={url}{name}_minus.bw',
    ]
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"    Saved: {path} (paste into UCSC > My Data > Custom Tracks)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="GRO-seq BAM -> strand-specific RPKM bigWigs")
    ap.add_argument("--bam", required=True, help="indexed GRO-seq BAM")
    ap.add_argument("--out", required=True, help="output prefix, e.g. OUTDIR/SRR639126")
    ap.add_argument("--bin", type=int, default=50, help="bin size in bp (default 50)")
    ap.add_argument("--genes", default=None,
                    help="gene BED6 for the strand check (recommended)")
    ap.add_argument("--negative-minus", action="store_true",
                    help="store the - strand as negative values (default: positive)")
    ap.add_argument("--url", default="https://YOUR_WEB_FOLDER",
                    help="web folder holding the .bw files, used in <out>_tracks.txt")
    a = ap.parse_args()
    assert os.path.exists(a.bam), f"BAM not found: {a.bam}"
    assert 1 <= a.bin <= 1000, "--bin should be 1-1000 bp"
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    print(f"[1] Counting read 5' ends (MAPQ >= {MIN_MAPQ}, {a.bin} bp bins): {a.bam}")
    bins, lengths, total = count_5prime_ends(a.bam, a.bin)
    print(f"    nuclear reads used: {total:,d}")

    print("[2] Strand check")
    if a.genes:
        frac, n = sense_fraction(bins, a.genes, a.bin)
        print(f"    reads inside genes: {n:,d} | sense fraction {frac:.2f}")
        if frac < 0.5:
            # reverse-stranded library: read strand is opposite to the RNA strand
            print("    -> library looks reverse-stranded: swapping + and - strands")
            bins = {c: (m, p) for c, (p, m) in bins.items()}
        elif frac < 0.7:
            print("    WARNING: weak strandedness (sense < 70%) — check the tracks in IGV")
    else:
        print("    skipped (no --genes): + track = reads on the + strand")

    # counts -> RPKM: divide by million nuclear reads AND by bin size in kb
    scale = (1e6 / total) * (1000 / a.bin)
    print(f"[3] Writing bigWigs (RPKM: 1 read in a bin = {scale:.3f})")
    # --- Checkpoint: typical signal height, to choose a browser scale by hand
    nz = np.concatenate([np.concatenate([p[p > 0], m[m > 0]]) for p, m in bins.values()])
    q50, q99 = np.percentile(nz, [50, 99]) * scale
    print(f"    non-empty bins: median {q50:.2f} RPKM | 99th percentile {q99:.2f} RPKM")
    # --- Validation: warn if the data will not read well on a 0-100 scale
    if q99 < 5:
        print("    WARNING: most bins < 5 RPKM -> faint on 0-100. Shallow library? "
              "Try a bigger --bin (e.g. 200) or a lower browser limit.")
    elif q50 > 100:
        print("    WARNING: typical bins > 100 RPKM -> clipped on 0-100. Try a smaller "
              "--bin or a higher browser limit.")
    else:
        print("    OK: values suit a 0-100 browser scale")
    minus_sign = -1 if a.negative_minus else +1
    write_bigwig(f"{a.out}_plus.bw", lengths, bins, 0, scale, +1, a.bin)
    write_bigwig(f"{a.out}_minus.bw", lengths, bins, 1, scale, minus_sign, a.bin)
    write_track_lines(f"{a.out}_tracks.txt", os.path.basename(a.out), a.url,
                      a.negative_minus)
    print("Done.")

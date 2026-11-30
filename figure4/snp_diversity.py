#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
snp_diversity.py — species-wide SNP diversity of C. elegans in 10 kb windows

Input  : a table made by bcftools from the CaeNDR hard-filtered isotype VCF
         (one line per biallelic SNP that passed filters):
             CHROM  POS  AC  AN
         AC = copies of the ALT allele, AN = called alleles (2 per called strain).
         Wild C. elegans strains are inbred (homozygous), so each strain is one
         haplotype: k = AC / 2 strains carry the SNP, n = AN / 2 strains were called.
What it computes per window (default 10 kb, windows from 0 to the chromosome end):
   seg_sites = SNPs that vary among the strains (0 < k < n)
   pi_sum    = sum over those SNPs of  n/(n-1) * 2 p (1-p),  p = k/n
               (expected differences per site between two random strains;
               summed over the window = differences in that window).
               pi per bp = pi_sum / window size (C. elegans arms ~ 0.003, centres
               much lower; Andersen et al. 2012 Nat Genet).
Outputs: <out>_segsites_10kb.bedgraph   chrom start end seg_sites
         <out>_pi_10kb.bedgraph         chrom start end pi_sum
         (both feed straight into snp_density.py for the 100-bin profiles)

Usage
-----
    python snp_diversity.py --table snps_AC_AN.tsv.gz --sizes ce11.chrom.size \
        --out OUTDIR/WI_20261101 --window 10000
"""

import argparse
import os

import numpy as np
import pandas as pd

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="SNP diversity (segregating sites, pi) in windows")
    ap.add_argument("--table", required=True, help="CHROM POS AC AN table from bcftools query")
    ap.add_argument("--sizes", required=True, help="ce11 chrom.sizes")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--window", type=int, default=10000, help="window size in bp (default 10000)")
    a = ap.parse_args()
    for f in (a.table, a.sizes):
        assert os.path.exists(f), f"not found: {f}"
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    sizes = pd.read_csv(a.sizes, sep="\t", header=None, usecols=[0, 1], names=["chrom", "length"])
    sizes = sizes.set_index("chrom").length

    # [1] read the SNP table (only 4 columns, so even a few million lines fit in memory)
    t = pd.read_csv(a.table, sep="\t", header=None, names=["chrom", "pos", "AC", "AN"],
                    dtype={"chrom": str}, na_values=".")
    n_raw = len(t)
    t["chrom"] = np.where(t.chrom.str.startswith("chr"), t.chrom, "chr" + t.chrom)   # I -> chrI
    t = t[t.chrom.isin(CHROMS)].dropna()
    t = t.astype({"pos": int, "AC": int, "AN": int})
    print(f"[1] {n_raw:,d} SNP lines -> {len(t):,d} on chrI-V + X with AC and AN")
    print(t.head(3).to_string(index=False))
    # --- Validation: counts make sense
    assert len(t) > 0, "no SNPs on chrI-V + X — check the bcftools step and chromosome names"
    assert (t.AC >= 0).all() and (t.AN > 0).all() and (t.AC <= t.AN).all(), "AC/AN out of range"
    assert (t.pos >= 1).all() and (t.pos <= t.chrom.map(sizes)).all(), \
        "SNP position outside the ce11 chromosome — wrong reference?"

    # [2] per-site values (strains = haplotypes: halve AC and AN)
    k, n = t.AC / 2, t.AN / 2
    seg = (k > 0) & (k < n) & (n >= 2)              # varies among the called strains
    p = k / n
    t["pi_site"] = np.where(seg, n / (n - 1) * 2 * p * (1 - p), 0.0)
    t["seg"] = seg.astype(int)
    print(f"[2] segregating sites: {int(seg.sum()):,d} / {len(t):,d} | "
          f"strains called per site: median {n.median():.0f} (min {n.min():.0f}, max {n.max():.0f})")
    # --- Validation: per-site pi is between 0 and ~1
    assert t.pi_site.between(0, 1.01).all(), "per-site pi outside 0-1"

    # [3] sum into windows (0-based windows; VCF POS is 1-based -> POS-1)
    rows = []
    for c in CHROMS:
        L = int(sizes[c])
        nw = -(-L // a.window)                       # ceiling division
        sub = t[t.chrom == c]
        w = (sub.pos.to_numpy() - 1) // a.window
        segw = np.bincount(w, weights=sub.seg, minlength=nw)
        piw = np.bincount(w, weights=sub.pi_site, minlength=nw)
        starts = np.arange(nw) * a.window
        ends = np.minimum(starts + a.window, L)
        rows.append(pd.DataFrame({"chrom": c, "start": starts, "end": ends,
                                  "seg_sites": segw.astype(int), "pi_sum": piw}))
        print(f"    {c}: {nw:,d} windows | seg sites {int(segw.sum()):,d} | "
              f"pi per bp {piw.sum() / L:.5f}")
    win = pd.concat(rows, ignore_index=True)
    # --- Validation: nothing lost in windowing
    assert win.seg_sites.sum() == t.seg.sum(), "segregating-site total changed in windowing"
    assert np.isclose(win.pi_sum.sum(), t.pi_site.sum()), "pi total changed in windowing"
    genome_pi = win.pi_sum.sum() / sizes[CHROMS].sum()
    print(f"[3] genome (chrI-V + X) pi per bp: {genome_pi:.5f}")

    for col, name in (("seg_sites", "segsites"), ("pi_sum", "pi")):
        path = f"{a.out}_{name}_{a.window // 1000}kb.bedgraph"
        with open(path, "w") as fh:
            fh.write(f'track type=bedGraph name="{os.path.basename(a.out)}_{name}"\n')
            win[["chrom", "start", "end", col]].to_csv(fh, sep="\t", header=False, index=False,
                                                       float_format="%.6g")
        print(f"    saved {path}")
    print("Done.")

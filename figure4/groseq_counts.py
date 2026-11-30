#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
groseq_counts.py
================
Per-gene nascent transcription from GRO-seq (Kruesi et al. 2013, eLife 2:e00808;
N2 embryo GRO-seq, GEO GSE43084), for grouping C. elegans genes by how actively
they are transcribed.

What it does
------------
1. Reads the gene BED (chrom start end name score strand), removes 21U-RNAs etc.
   (same --exclude rule as gene_profile.py) and keeps one entry per gene name.
2. For every GRO-seq BAM (one per replicate), takes the 5' END of each read
   (= position of engaged Pol II, as in Kruesi et al.) and counts, per gene:
       sense     = 5' ends inside the gene on the gene's strand
       antisense = 5' ends inside the gene on the opposite strand
   Only uniquely mapped reads (MAPQ >= MIN_MAPQ) on chrI-V + X are used.
3. Checks the library strand: GRO-seq reads should mostly be SENSE to genes. If
   most reads are antisense, the library is reverse-stranded and the two counts
   are swapped automatically (and reported).
4. RPKM per replicate = sense reads / (gene kb x million nuclear reads);
   replicate agreement reported as Spearman correlation.
5. Groups genes by mean RPKM:
       silent  : < MIN_READS sense reads summed over replicates
       low / medium / high : tertiles of the remaining genes
   Output: <out>/groseq_embryo_genes.tsv  (per-gene counts, RPKM, group)
           <out>/groseq_embryo_groups.tsv (gene <tab> group) -> for gene_profile.py

Usage
-----
    python groseq_counts.py --genes genes.bed --bams rep1.bam rep2.bam --out OUTDIR
"""

import argparse
import os
import re

import numpy as np
import pandas as pd
import pysam
from scipy.stats import spearmanr

NUCLEAR = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
MIN_MAPQ = 10        # bowtie2: MAPQ >= 10 ~ uniquely placed reads
MIN_READS = 10       # genes with fewer sense reads (all replicates summed) = 'silent'


def load_genes(path, exclude):
    """Gene BED (>= 6 columns) -> one row per gene name, nuclear chromosomes only."""
    g = pd.read_csv(path, sep="\t", header=None, comment="#", usecols=range(6),
                    names=["chrom", "start", "end", "gene", "score", "strand"])
    n0 = len(g)
    g = g[g["chrom"].isin(NUCLEAR) & g["strand"].isin(["+", "-"])]
    if exclude:
        rx = "|".join(f"(?:{p})" for p in exclude)
        hit = g["gene"].str.contains(rx, case=False, regex=True, na=False)
        print(f"    name filter {exclude}: removed {hit.sum():,d}")
        g = g[~hit]
    g = g.assign(length=g["end"] - g["start"]).sort_values("length", ascending=False)
    g = g.drop_duplicates("gene").sort_values(["chrom", "start"]).reset_index(drop=True)
    # --- Validation
    assert len(g), "No genes left — check the gene BED"
    assert (g["length"] > 0).all()
    print(f"    {n0:,d} BED lines -> {len(g):,d} genes (chrI-V/X, one per name)")
    return g


def five_prime_counts(bam_path, genes):
    """
    Per-gene sense/antisense counts of read 5' ends.
    5' end of a read: reference_start if the read maps to '+', reference_end-1 if '-'.
    Read strand '+' counts as sense for '+' genes (corrected later if reverse-stranded).
    """
    sense = np.zeros(len(genes), dtype=np.int64)
    anti = np.zeros(len(genes), dtype=np.int64)
    total = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        assert bam.has_index(), f"{bam_path} has no index"
        for c in NUCLEAR:
            sub = genes[genes["chrom"] == c]
            L = bam.get_reference_length(c)
            plus = np.zeros(L, dtype=np.int32)       # 5'-end pile-up per strand
            minus = np.zeros(L, dtype=np.int32)
            for r in bam.fetch(c):
                if (r.is_unmapped or r.is_secondary or r.is_supplementary or
                        r.mapping_quality < MIN_MAPQ):
                    continue
                if r.is_reverse:
                    minus[r.reference_end - 1] += 1
                else:
                    plus[r.reference_start] += 1
            total += int(plus.sum() + minus.sum())
            cp = np.concatenate([[0], np.cumsum(plus)])     # prefix sums -> O(1) per gene
            cm = np.concatenate([[0], np.cumsum(minus)])
            for i, g in zip(sub.index, sub.itertuples(index=False)):
                p = cp[g.end] - cp[g.start]
                m = cm[g.end] - cm[g.start]
                sense[i], anti[i] = (p, m) if g.strand == "+" else (m, p)
    # --- Validation
    assert total > 0, f"No usable reads in {bam_path}"
    return sense, anti, total


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Per-gene GRO-seq counts and transcription groups")
    ap.add_argument("--genes", required=True, help="gene BED (chrom start end name score strand)")
    ap.add_argument("--bams", nargs="+", required=True, help="GRO-seq BAMs, one per replicate")
    ap.add_argument("--names", nargs="*", help="replicate names (default: BAM file stems)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude", default="^21ur-", help="gene-name regex(es), comma-separated; 'none' = keep all")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    names = args.names or [re.sub(r"\.bam$", "", os.path.basename(b)) for b in args.bams]
    assert len(names) == len(args.bams), "--names must match --bams"
    excl = [] if args.exclude.lower() == "none" else [p for p in args.exclude.split(",") if p]

    print("[1] Genes")
    genes = load_genes(args.genes, excl)

    print("[2] Counting read 5' ends per gene and strand")
    totals = {}
    for nm, b in zip(names, args.bams):
        s, a, tot = five_prime_counts(b, genes)
        frac_sense = s.sum() / max(s.sum() + a.sum(), 1)
        print(f"    {nm}: {tot:,d} usable reads on chrI-V/X | inside genes: "
              f"{s.sum() + a.sum():,d} | sense fraction {frac_sense:.2f}")
        if frac_sense < 0.5:
            # reverse-stranded library: what we called antisense is the transcript strand
            print(f"    -> {nm} looks reverse-stranded: swapping sense/antisense")
            s, a = a, s
        # --- Validation: GRO-seq should be strongly strand-specific
        fs = s.sum() / max(s.sum() + a.sum(), 1)
        if fs < 0.7:
            print(f"    WARNING: {nm} only {fs:.0%} sense after orientation — weak strandedness")
        genes[f"{nm}_sense"] = s
        genes[f"{nm}_antisense"] = a
        genes[f"{nm}_rpkm"] = s / (genes["length"] / 1e3) / (tot / 1e6)
        totals[nm] = tot

    print("[3] Replicate agreement")
    rp = [f"{n}_rpkm" for n in names]
    if len(rp) > 1:
        for i in range(len(rp)):
            for j in range(i + 1, len(rp)):
                rho = spearmanr(genes[rp[i]], genes[rp[j]]).correlation
                print(f"    Spearman {names[i]} vs {names[j]}: rho = {rho:.3f}")
                if rho < 0.8:
                    print("    WARNING: replicates agree poorly (rho < 0.8)")
    genes["mean_rpkm"] = genes[rp].mean(axis=1)
    genes["total_sense"] = genes[[f"{n}_sense" for n in names]].sum(axis=1)

    print("[4] Transcription groups")
    silent = genes["total_sense"] < MIN_READS
    genes["group"] = "silent"
    expr = genes.loc[~silent, "mean_rpkm"]
    cuts = expr.quantile([1 / 3, 2 / 3]).to_numpy()
    genes.loc[~silent, "group"] = pd.cut(expr, [-np.inf, cuts[0], cuts[1], np.inf],
                                         labels=["low", "medium", "high"]).astype(str)
    summ = genes.groupby("group")["mean_rpkm"].agg(["size", "median", "min", "max"])
    print(summ.reindex(["silent", "low", "medium", "high"]).round(2).to_string())
    print(f"    tertile cut-offs (mean RPKM): {cuts[0]:.2f}, {cuts[1]:.2f}; "
          f"silent = < {MIN_READS} sense reads in total")

    out1 = f"{args.out}/groseq_embryo_genes.tsv"
    out2 = f"{args.out}/groseq_embryo_groups.tsv"
    genes.to_csv(out1, sep="\t", index=False)
    genes[["gene", "group", "mean_rpkm"]].to_csv(out2, sep="\t", index=False)
    print(f"    Saved: {out1}\n    Saved: {out2}")
    print("\nDone.")

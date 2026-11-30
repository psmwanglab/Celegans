#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
export_gene_groups.py — save the GRO-seq transcription groups (silent, Q1-Q4) as gene lists

The groups are made EXACTLY as in plot_all_genes_expression.py, so the 'Q4' list here
is the same set of genes as the Q4 line / heatmap in that figure:
    gro_per_kb = GRO-seq sense reads in the annotated gene / annotated gene length (kb)
    silent     = fewer than MIN_READS (10) GRO-seq reads in the gene
    Q1 .. Q4   = quartiles of gro_per_kb among the remaining (expressed) genes
                 (Q1 = lowest, Q4 = highest; pandas qcut, same as the plot script)
    IMPORTANT: if you change MIN_READS or the grouping in one script, change the other too.

Input   : <prefix>.tsv from optimise_genes.py (celegans_embryo_genes_opt.tsv)
          needs columns chrom, gene, strand, TSS, TES, TSS_annot, TES_annot, gro_reads

Outputs : <out>_genes.tsv            ALL genes, one row each, with group and ranks
          <out>_genes_<group>.tsv    one file per group chosen with --groups (e.g. _genes_Q4.tsv)
          <out>_genes_<group>.bed    same genes as BED6 (TSS -> TES), for IGV / UCSC / bedtools
          <out>_genes_<group>.bb     the same as bigBed (UCSC track hubs / IGV; needs bedToBigBed)
          <out>_genes_groups.bed/.bb ALL genes in one track, BED9 coloured by group
                                     (same colours as the figure; silent grey .. Q4 dark blue)
          bigBed needs --chrom-sizes and the UCSC tool bedToBigBed (on PATH or --bedtobigbed);
          --no-bigbed writes the BED files only.
Columns of the .tsv files:
          rank_all      1 = most transcribed gene overall (silent genes ranked last)
          rank_in_group 1 = most transcribed gene within its group
          group, gro_reads, gro_per_kb, gene, chrom, strand, TSS, TES, start, end,
          length_bp (TSS -> TES), annot_length_bp, + tss_source / tes_source if present
          Rows are sorted by rank_all, i.e. the same top-to-bottom order as the heatmap.

HOW TO RUN
==========
    sbatch export_gene_groups.sh                    # all-genes table + one file per group
    sbatch export_gene_groups.sh --groups Q4        # all-genes table + Q4 files only
    bash   export_gene_groups.sh --groups Q4        # it is fast (no BAMs): fine on a login node
    python export_gene_groups.py --genes celegans_embryo_genes_opt.tsv \\
           --out OUTDIR/celegans_embryo_gro --groups Q4 --chrom-sizes ce11.chrom.size
Browser: UCSC -> upload the .bb to a web-reachable place and add it as a custom track / hub
         (for the coloured track set itemRgb on); IGV -> File > Load from File (.bb or .bed).
Then, e.g. in Python:  q4 = pd.read_csv("..._genes_Q4.tsv", sep="\\t")["gene"]
"""
import argparse
import os
import shutil
import subprocess

import numpy as np
import pandas as pd

# Default bedToBigBed (UCSC tool) location, used if it is not on PATH
BEDTOBIGBED_DEFAULT = "/nfs/home/pmaharj1/UTK0146/Prabal/bin/bedToBigBed"

# ---- settings: MUST match plot_all_genes_expression.py ----
CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
MIN_READS = 10                      # fewer GRO-seq reads in the gene = silent
GROUPS = ["silent", "Q1", "Q2", "Q3", "Q4"]
# browser colours = figure colours (plot_all_genes_expression.py COLORS), as "R,G,B" for BED9
COLORS = {"silent": "#bdbdbd", "Q1": "#c6dbef", "Q2": "#6baed6", "Q3": "#2171b5", "Q4": "#08306b"}
RGB = {k: ",".join(str(int(v[i:i + 2], 16)) for i in (1, 3, 5)) for k, v in COLORS.items()}


def parse_groups(text):
    """'all' -> every group; 'q4,silent' -> ['silent', 'Q4'] (fixed order, case-insensitive)."""
    if text.strip().lower() == "all":
        return list(GROUPS)
    canon = {g.lower(): g for g in GROUPS}
    asked = [x.strip().lower() for x in text.split(",") if x.strip()]
    # --- Validation: only real group names
    bad = [x for x in asked if x not in canon]
    assert asked and not bad, f"--groups: unknown {bad or text!r}; choose from {GROUPS} or 'all'"
    return [g for g in GROUPS if g.lower() in asked]


def read_chrom_sizes(path):
    """chrom.sizes (chrom <tab> length) -> {chrom: length}; blank lines skipped."""
    sizes = {}
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 2:
                sizes[p[0]] = int(p[1])
    # --- Validation: catches 'I' vs 'chrI' naming mismatches
    missing = [c for c in CHROMS if c not in sizes]
    assert not missing, f"{path} lacks {missing} (found {list(sizes)[:8]})"
    return sizes


def write_bed(df, path, bed_type, sizes):
    """
    Write a BED6 or BED9 file the way bedToBigBed needs it:
      sorted by chrom (byte order) then start; 0 <= start < end <= chromosome length.
    BED9 adds thickStart/thickEnd (= start/end) and itemRgb (colour by group).
    """
    b = df.assign(score=0).sort_values(["chrom", "start"])     # Python string order = byte order
    cols = ["chrom", "start", "end", "gene", "score", "strand"]
    if bed_type == "bed9":
        b = b.assign(thickStart=b["start"], thickEnd=b["end"], itemRgb=b["group"].map(RGB))
        cols += ["thickStart", "thickEnd", "itemRgb"]
    # --- Validation: coordinates are legal for the genome browser
    assert (b["start"] >= 0).all() and (b["end"] > b["start"]).all(), f"{path}: bad interval"
    if sizes:
        over = b["end"] > b["chrom"].map(sizes)
        assert not over.any(), f"{path}: {int(over.sum())} genes end past the chromosome end"
    b[cols].to_csv(path, sep="\t", header=False, index=False)
    return path


def to_bigbed(bed, bed_type, chrom_sizes, tool):
    """BED -> bigBed with UCSC bedToBigBed; stops with its error message if it fails."""
    bb = bed[:-4] + ".bb"
    res = subprocess.run([tool, f"-type={bed_type}", bed, chrom_sizes, bb],
                         capture_output=True, text=True)
    # --- Validation: tool succeeded and wrote a non-empty file
    ok = res.returncode == 0 and os.path.exists(bb) and os.path.getsize(bb) > 0
    assert ok, f"bedToBigBed failed for {bed}:\n{res.stderr.strip()}"
    return bb


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Save GRO-seq transcription groups as gene lists")
    ap.add_argument("--genes", required=True, help="optimise_genes.py <prefix>.tsv")
    ap.add_argument("--out", required=True, help="output prefix, e.g. OUTDIR/celegans_embryo_gro")
    ap.add_argument("--groups", default="all",
                    help="groups to write as separate files: all (default) or e.g. Q4 / silent,Q4")
    ap.add_argument("--chrom-sizes", default=None,
                    help="chrom.sizes of ce11 (needed for bigBed and the chromosome-end check)")
    ap.add_argument("--bedtobigbed", default=None,
                    help="path to UCSC bedToBigBed (default: on PATH, else " + BEDTOBIGBED_DEFAULT + ")")
    ap.add_argument("--no-bigbed", action="store_true", help="write BED files only")
    a = ap.parse_args()

    # ---- bigBed set-up: check BEFORE any work, so a missing tool fails fast
    sizes, tool = None, None
    if a.chrom_sizes:
        assert os.path.exists(a.chrom_sizes), f"--chrom-sizes not found: {a.chrom_sizes}"
        sizes = read_chrom_sizes(a.chrom_sizes)
    if not a.no_bigbed:
        assert sizes, "bigBed needs --chrom-sizes (or use --no-bigbed for BED only)"
        # Order: --bedtobigbed, then PATH, then the lab copy in BEDTOBIGBED_DEFAULT
        tool = a.bedtobigbed or shutil.which("bedToBigBed") or BEDTOBIGBED_DEFAULT
        assert tool and os.access(tool, os.X_OK), (
            f"bedToBigBed not found or not executable: {tool}\n"
            f"Get it once on a login node:\n"
            f"  wget -O {BEDTOBIGBED_DEFAULT} "
            "https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedToBigBed && "
            f"chmod +x {BEDTOBIGBED_DEFAULT}\n"
            "then rerun (or use --no-bigbed for BED files only)")
    print(f"[0] bigBed: {'off (--no-bigbed)' if a.no_bigbed else tool}")
    show = parse_groups(a.groups)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    # ---------------------------------------------------------------- [1] read genes
    g = pd.read_csv(a.genes, sep="\t")
    need = {"chrom", "gene", "strand", "TSS", "TES", "TSS_annot", "TES_annot", "gro_reads"}
    # --- Validation: this is the optimise_genes.py table
    assert need <= set(g.columns), f"{a.genes} lacks columns {sorted(need - set(g.columns))}"
    n0 = len(g)
    # same chromosome filter (and row order) as plot_all_genes_expression.py
    g = g[g.chrom.isin(CHROMS)].reset_index(drop=True)
    assert g["gene"].is_unique, "gene names repeat — expected one row per gene"
    print(f"[1] genes: {n0:,d} rows -> {len(g):,d} on chrI-V/X")

    # ---------------------------------------------------------------- [2] groups (same as plot script)
    # transcription level per gene: GRO-seq reads per kb of the ANNOTATED gene
    g["annot_length_bp"] = (g.TES_annot - g.TSS_annot).abs()
    assert (g["annot_length_bp"] > 0).all(), "a gene has annotated length 0"
    g["gro_per_kb"] = g.gro_reads / (g["annot_length_bp"] / 1000)
    expressed = g.gro_reads >= MIN_READS
    g["group"] = "silent"
    g.loc[expressed, "group"] = pd.qcut(g.loc[expressed, "gro_per_kb"], 4,
                                        labels=GROUPS[1:]).astype(str)

    # --- Validation: groups do not overlap in gro_per_kb (Q1 < Q2 < Q3 < Q4)
    summ = g.groupby("group").gro_per_kb.agg(["size", "min", "median", "max"]).reindex(GROUPS)
    print(f"[2] groups (silent = < {MIN_READS} GRO-seq reads; Q1-Q4 = quartiles of reads per kb):")
    print(summ.round(2).to_string())
    for lo, hi in zip(GROUPS[1:-1], GROUPS[2:]):
        assert summ.loc[lo, "max"] <= summ.loc[hi, "min"], f"{lo} and {hi} overlap"
    assert summ["size"].sum() == len(g), "some genes have no group"

    # ---------------------------------------------------------------- [3] ranks
    # rank_all: same order as the heatmap (highest gro_per_kb first; silent genes last)
    key = g.gro_per_kb.where(expressed, -1)
    g = g.iloc[np.argsort(-key.to_numpy(), kind="stable")].reset_index(drop=True)
    g["rank_all"] = np.arange(1, len(g) + 1)
    g["rank_in_group"] = g.groupby("group").cumcount() + 1

    # gene span from the (optimised) ends, as used in the figure
    g["start"] = np.minimum(g.TSS, g.TES)
    g["end"] = np.maximum(g.TSS, g.TES)
    g["length_bp"] = g["end"] - g["start"]
    cols = ["rank_all", "rank_in_group", "group", "gro_reads", "gro_per_kb", "gene", "chrom",
            "strand", "TSS", "TES", "start", "end", "length_bp", "annot_length_bp"] + \
           [c for c in ("tss_source", "tes_source") if c in g.columns]
    g["gro_per_kb"] = g["gro_per_kb"].round(3)

    # ---------------------------------------------------------------- [4] write
    out_all = f"{a.out}_genes.tsv"
    g[cols].to_csv(out_all, sep="\t", index=False)
    print(f"[3] saved {out_all} ({len(g):,d} genes)")
    for grp in show:
        sub = g[g.group == grp]
        tsv, bed = f"{a.out}_genes_{grp}.tsv", f"{a.out}_genes_{grp}.bed"
        sub[cols].to_csv(tsv, sep="\t", index=False)
        # BED6 (0-based, sorted by position): chrom start end gene score strand
        write_bed(sub, bed, "bed6", sizes)
        bb = to_bigbed(bed, "bed6", a.chrom_sizes, tool) if tool else None
        # --- Validation: file has every gene of the group, nothing else
        chk = pd.read_csv(tsv, sep="\t")
        assert len(chk) == len(sub) and (chk.group == grp).all(), f"{tsv} check failed"
        print(f"    {grp:6s}: {len(sub):,d} genes | gro_per_kb {sub.gro_per_kb.min():.1f} - "
              f"{sub.gro_per_kb.max():.1f} | median length {sub.length_bp.median():,.0f} bp "
              f"| chrX {100 * (sub.chrom == 'chrX').mean():.1f}% -> {os.path.basename(tsv)}, .bed"
              + (", .bb" if bb else ""))

    # ---------------------------------------------------------------- [5] one coloured track
    # every gene in one browser track, coloured by group (BED9 itemRgb)
    allbed = write_bed(g, f"{a.out}_genes_groups.bed", "bed9", sizes)
    allbb = to_bigbed(allbed, "bed9", a.chrom_sizes, tool) if tool else None
    print(f"[4] all genes coloured by group -> {os.path.basename(allbed)}"
          + (f", {os.path.basename(allbb)}" if allbb else "")
          + "  (" + ", ".join(f"{k} {COLORS[k]}" for k in GROUPS) + ")")
    print("Done.")

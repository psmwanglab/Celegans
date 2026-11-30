#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
gene_profile.py
===============
R-loop (DRIP-seq) signal across C. elegans genes.

Outputs (per masking level)
---------------------------
1. Metagene profile  : upstream 2 kb | gene body scaled to 100 bins | downstream 2 kb,
                       strand-aware; all genes + one line per gene category.
                       (Same layout as Sanz et al. 2016 Mol Cell, Fig. 2.)
2. TSS- and TES-centred profiles : +/-3 kb around TSS and TES, strand-aware.
                       Default: promoter genes in the TSS panel, terminal genes
                       in the TES panel (--tss-groups / --tes-groups to change).
3. Per-gene table    : R-loop density in promoter / terminal / gene body /
                       extended windows, fold over genome background, category.
4. Gene categories   : promoter_terminal, promoter, terminal, gene_body,
                       extended_promoter, extended_terminal, none — same windows
                       and priority as the Ascaris 03D_02 / 03D_02b scripts
                       (Sanz et al. 2016 Supplemental Experimental Procedures):
                         promoter  = TSS +/- 2 kb
                         terminal  = TES +/- 2 kb
                         gene_body = inside transcript, outside promoter/terminal
                         extended  = further 3 kb beyond promoter/terminal, away
                                     from the gene

How a window is called "R-loop positive"
----------------------------------------
  * default (signal-based): window density >= CALL_FOLD x genome background,
    where background = median density of all 1 kb tiles (chrI-V + X, unmasked).
  * --peaks FILE (peak-based, like Ascaris): window overlaps >= 1 peak.
  NOTE: Ascaris 03D_02b used peaks; if you compare the two organisms, use the
  same mode for both.

Signal units
------------
Each read is placed at its alignment midpoint in 10 bp bins; signal =
reads per kb per 10M nuclear reads (chrI-V + X; masked reads excluded from the
total). Masked bins (RNase H artifacts) are NaN and ignored in every average.
Plots show log2(signal + 1), matching chrom_profile.py.

Gene ends (--tss)
-----------------
  annot  : 5' and 3' ends from the gene file (default).
  janes  : 5' end = experimental TSS from Jänes et al. 2018 (eLife); 3' end annotated.
  groseq : BOTH ends from rloop_gene_rank.py (<label>_genes_all.tsv, or its
           _genes_optimised.bed), which carries the ends made by optimise_genes.py:
           TSS = Jänes et al. 2018 TSS where one exists, otherwise the start of sense
           GRO-seq signal; TES = end of GRO-seq read-through (Kruesi et al. 2013
           GRO-seq, SRR639126). The tss_source column says which. Every window
           (promoter = TSS +/- 2 kb, terminal = TES +/- 2 kb, gene body, extended),
           the metagene and the TSS/TES-centred profiles then use these ends, so the
           profiles match the gene ranking. Outputs get _gends.
           --ends-require tss|tes|both keeps only genes whose TSS / TES / both ends
           have source 'groseq' (default none = all genes). NOTE: genes whose TSS came
           from Jänes have tss_source 'janes', so 'tss' / 'both' EXCLUDE them (silent and operon
           genes then keep annotated ends, as in rloop_gene_rank.py).

Usage
-----
    sbatch gene_profile.sh                         # unmasked
    sbatch gene_profile.sh --mask-level 5          # mask rnaseh_artifacts_5x.bed
    sbatch gene_profile.sh --mask-level none,5     # both
    sbatch gene_profile.sh --mask-level 10ext3     # extended mask rnaseh_artifacts_10x_ext3x.bed
    sbatch gene_profile.sh --mask-level 10,10ext3  # plain vs extended (labels m10 / m10ext3)
    sbatch gene_profile.sh --peaks /path/peaks.broadPeak   # peak-based categories
    sbatch gene_profile.sh --exclude '^21ur-,^mir-'       # remove 21U-RNAs and miRNAs
    sbatch gene_profile.sh --exclude none                  # keep every gene
    sbatch gene_profile.sh --hide all,promoter_terminal,extended_terminal,none   # fewer metagene lines
    sbatch gene_profile.sh --tss-groups promoter,all --tes-groups terminal,all  # TSS/TES panel lines
    sbatch gene_profile.sh --tss janes                     # experimental TSSs (Jänes 2018)
    sbatch gene_profile.sh --tss groseq --mask-level 10ext3              # GRO-seq TSS + TES
    sbatch gene_profile.sh --tss groseq --ends-require both --mask-level 10ext3
"""

# =============================================================================
# Imports
# =============================================================================
import argparse
import gzip
import os
import re

import numpy as np
import pandas as pd
import pysam
import matplotlib
matplotlib.use("Agg")                      # headless backend for HPC
import matplotlib.pyplot as plt
from matplotlib import font_manager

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

# =============================================================================
# Paths (EDIT HERE, or override on the command line)
# =============================================================================
GENOME = "/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size"
BAM = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam"
GENE_FILE = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/misc_files/ce11genes.sorted.bed"  # BED6+, GTF/GTF.gz or refGene .bb
# Experimental TSSs (Jänes et al. 2018 eLife, Figure 2—source data 1; ce11 columns used)
TSS_FILE = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/misc_files/elife-37344-fig2-data1-v2.txt"
# GRO-seq-optimised TSS + TES per gene (rloop_gene_rank.py; used by --tss groseq)
ENDS_FILE = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/rloop_gene_rank/celegans_embryo_m10ext3_genes_all.tsv"
OUTDIR = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/gene_profile"
MASK_DIR = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/misfiles"
SAMPLE = "celegans_embryo" # organism + stage: start of every output file name

# =============================================================================
# Constants
# =============================================================================
NUCLEAR = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]   # chrM excluded
SCALE = 10_000_000          # reads per 10M nuclear reads
RES = 10                    # bp per signal bin (midpoint array resolution)
PSEUDOCOUNT = 1.0           # log2(signal + 1) in plots

PROM_FLANK = 2000           # promoter / terminal window: TSS/TES +/- 2 kb  (Sanz 2016)
EXT_FLANK = 3000            # extended window: further 3 kb beyond      (Sanz 2016)
META_FLANK = 2000           # metagene up/downstream flank
META_FLANK_BINS = 20        # -> 100 bp per flank bin
META_BODY_BINS = 100        # gene body scaled to 100 bins
MIN_GENE_LEN = 1000         # genes shorter than this are left out of the metagene only
CENTER_FLANK = 3000         # TSS/TES-centred plots: +/- 3 kb
CENTER_BIN = 50             # bp per bin in TSS/TES plots
CALL_FOLD = 2.0             # signal-based call: window >= 2x genome background
MIN_UNMASKED = 0.5          # a window needs >= 50% unmasked bp to be scored
# Genes removed by name before analysis (regular expressions, case-insensitive).
# 21ur-* = 21U-RNA / piRNA loci (~21 nt, ~15,000, clustered on chrIV): not
# transcription units in the sense of a metagene, and they would swamp the counts.
EXCLUDE_PATTERNS = ["^21ur-"]
# Line groups left OFF the metagene / TSS-TES plots (set by --hide). Names:
# all, promoter_terminal, promoter, terminal, gene_body, extended_promoter,
# extended_terminal, none. Hidden groups are still written to the profile TSVs.
HIDE = set()
HIDE_TAG = ""
# Short codes for line groups, used only in file names
CODES = {"all": "A", "promoter_terminal": "PT", "promoter": "P", "terminal": "T",
         "gene_body": "B", "extended_promoter": "EP", "extended_terminal": "ET", "none": "N"}
# Lines drawn in the TSS- and TES-centred panels (set by --tss-groups / --tes-groups).
# Same names as above ('all' = all genes). The TSV still holds every group.
CAT_PLOT = "pie"            # category chart: pie (default) or bar (--cat-plot)
TSS_MODE = "annot"          # --tss: 'annot' gene file | 'janes' Jänes TSS | 'groseq' GRO-seq TSS + TES
ENDS_REQUIRE = "none"       # --ends-require (with --tss groseq): none | tss | tes | both
END_NOTE = ""               # added to plot titles, e.g. ' — GRO-seq TSS/TES'
TSS_MAX_SHIFT = 20000       # a Jänes TSS must lie within 20 kb of the annotated 5' end
TSS_TAG = ""                # file-name tag: '_jtss' (Jänes) or '_gends' (GRO-seq TSS + TES)
TSS_GROUPS = ["promoter"]
TES_GROUPS = ["terminal"]

CATEGORIES = ["promoter_terminal", "promoter", "terminal", "gene_body",
              "extended_promoter", "extended_terminal", "none"]
CAT_COLORS = dict(zip(CATEGORIES, plt.cm.tab10(np.linspace(0, 0.9, len(CATEGORIES)))))
FORMATS = ["png", "svg"]    # project rule: every plot as PNG + SVG
# Transcription groups from GRO-seq (groseq_counts.py -> groseq_embryo_groups.tsv),
# used by --groups-from. Lightest = silent, darkest = most transcribed.
EXPR_ORDER = ["silent", "low", "medium", "high"]
EXPR_COLORS = {"silent": "#9e9e9e", "low": "#9ecae1", "medium": "#3182bd", "high": "#08306b"}
GROUPS = None               # DataFrame gene -> group (+ mean_rpkm), set by --groups-from
EXPR_SHOW = list(EXPR_ORDER)  # --expr-groups: groups drawn in _gro_meta / _gro_tsstes
EXPR_TAG = ""               # '_high' etc. in file names when not all groups are drawn
TOP_N = 0                   # --top-n: extra TSS/TES plot of the N most transcribed genes (0 = off)
TOP_MIN_LEN = 0             # --top-min-length: only genes >= this length (bp) are ranked


# =============================================================================
# Small helpers
# =============================================================================
def read_chrom_sizes(path, chroms):
    sizes = {}
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 2:
                sizes[p[0]] = int(p[1])
    missing = [c for c in chroms if c not in sizes]
    assert not missing, f"Not in chrom.sizes: {missing}. Found: {list(sizes)}"
    return {c: sizes[c] for c in chroms}


def load_intervals(bed_path):
    """BED (first 3 cols) -> {chrom: (sorted starts, sorted ends)}, merged-ish lookup."""
    df = pd.read_csv(bed_path, sep="\t", header=None, usecols=[0, 1, 2],
                     names=["chrom", "start", "end"], comment="#")
    assert (df["end"] > df["start"]).all(), f"Bad intervals in {bed_path}"
    out = {}
    for c, g in df.groupby("chrom"):
        g = g.sort_values("start")
        out[c] = (g["start"].to_numpy(), g["end"].to_numpy())
    return out, len(df)


def overlaps_any(iv, c, s, e):
    """True if [s, e) overlaps any interval in iv[c] (iv from load_intervals)."""
    if c not in iv or e <= s:
        return False
    st, en = iv[c]
    i = np.searchsorted(st, e, side="left")          # intervals starting before e
    return bool(i > 0 and np.max(en[:i]) > s) if i else False


def parse_mask_level(item, mask_dir):
    """
    One --mask-level item -> (BED path or None, label tag).
      none / 0 / off      -> (None, "")
      10  | 10x           -> rnaseh_artifacts_10x.bed        tag m10
      10ext3 | 10x_ext3x  -> rnaseh_artifacts_10x_ext3x.bed  tag m10ext3
    The ext form is the two-threshold mask from signal_filter.py --extend-fold;
    its tag keeps the ext part so its outputs never overwrite the plain mask's.
    """
    item = item.strip().lower()
    if item in ("none", "", "0", "off"):
        return None, ""
    m = re.fullmatch(r"(\d+(?:\.\d+)?)x?(?:_?ext(\d+(?:\.\d+)?)x?)?", item)
    assert m, f"--mask-level '{item}': use e.g. none, 10 or 10ext3"
    lvl = float(m.group(1)); ext = float(m.group(2)) if m.group(2) else None
    # --- Validation: same rules as signal_filter.py
    assert lvl > 1, f"--mask-level {item}: level must be > 1"
    if ext:
        assert 1 < ext < lvl, f"--mask-level {item}: ext must be > 1 and < {lvl:g}"
    name = f"{lvl:g}x" + (f"_ext{ext:g}x" if ext else "")
    bed = f"{mask_dir}/rnaseh_artifacts_{name}.bed"
    make = f"sbatch signal_filter.sh --fold {lvl:g}" + (f" --extend-fold {ext:g}" if ext else "")
    assert os.path.exists(bed), f"{bed} not found — run: {make}"
    return bed, f"m{lvl:g}" + (f"ext{ext:g}" if ext else "")


def save(fig, name):
    for ext in FORMATS:
        p = f"{OUTDIR}/{name}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
        print(f"    Saved: {p}")
    plt.close(fig)


# =============================================================================
# 1. Genes from the refGene bigBed
# =============================================================================
def exclude_genes(tx, patterns):
    """Drop entries whose gene name matches any pattern; report what was removed."""
    if not patterns:
        print("    name filter: off")
        return tx
    rx = "|".join(f"(?:{p})" for p in patterns)
    hit = tx["gene"].str.contains(rx, case=False, regex=True, na=False)
    print(f"    name filter {patterns}: removed {hit.sum():,d} of {len(tx):,d} entries")
    if hit.any():
        print("      removed per chromosome: " + ", ".join(
            f"{c} {n:,d}" for c, n in tx.loc[hit, "chrom"].value_counts().sort_index().items()))
        print(f"      examples: {list(tx.loc[hit, 'gene'].head(5))}")
    else:
        # --- Validation: a filter that matches nothing usually means a name mismatch
        print("      WARNING: no names matched — check how 21U-RNAs are named in the gene file "
              f"(first names: {list(tx['gene'].head(5))})")
    return tx[~hit].reset_index(drop=True)


def load_genes(path, chrom_sizes):
    """Dispatch on file type: .gtf / .gtf.gz -> GTF reader, .bb -> bigBed reader."""
    low = path.lower()
    if low.endswith((".bed", ".bed.gz")):
        tx = load_transcripts_bed(path, chrom_sizes)
    elif low.endswith((".gtf", ".gtf.gz")):
        tx = load_transcripts_gtf(path, chrom_sizes)
    elif low.endswith((".bb", ".bigbed")):
        tx = load_transcripts_bigbed(path, chrom_sizes)
    else:
        raise SystemExit(f"Unknown gene file type: {path} (use .bed, .gtf, .gtf.gz or .bb)")
    tx = exclude_genes(tx, EXCLUDE_PATTERNS)
    return collapse_to_genes(tx, chrom_sizes)


def load_transcripts_bed(path, chrom_sizes):
    """
    Genes from a BED file with at least 6 columns:
        chrom  start  end  name  score  strand   (extra columns, e.g. BED12, ignored)
    BED is already 0-based half-open, so coordinates are used as they are.
    'name' is used as the gene ID; if a name appears more than once (isoforms),
    the longest entry is kept by collapse_to_genes().
    """
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt") as fh:
        lines = [l for l in fh if l.strip() and not l.startswith(("#", "track", "browser"))]
    ncol = len(lines[0].rstrip("\n").split("\t"))
    print(f"    BED: {len(lines):,d} lines, {ncol} columns; first line:")
    print("      " + lines[0].rstrip()[:150])
    # --- Validation: strand is required for TSS/TES
    assert ncol >= 6, (f"{path} has {ncol} columns — need >= 6 "
                       "(chrom start end name score strand) to know each gene's strand")
    rows = []
    for l in lines:
        f = l.rstrip("\n").split("\t")
        if f[0] in chrom_sizes:
            rows.append((f[0], int(f[1]), int(f[2]), f[3], f[3], f[5]))
    tx = pd.DataFrame(rows, columns=["chrom", "start", "end", "transcript", "gene", "strand"])
    other = len(lines) - len(tx)
    print(f"    {len(tx):,d} entries on chrI-V/X ({other:,d} on other contigs skipped)")
    assert len(tx), "No BED entries on chrI-V/X — check chromosome names (chrI vs I)"
    bad = ~tx["strand"].isin(["+", "-"])
    if bad.any():
        print(f"    WARNING: {bad.sum():,d} entries without +/- strand dropped "
              f"(values: {list(tx.loc[bad, 'strand'].unique()[:5])})")
        tx = tx[~bad]
    n_dup = tx["gene"].duplicated().sum()
    print(f"    names appearing more than once: {n_dup:,d} (collapsed to the longest)")
    return tx


def load_transcripts_gtf(path, chrom_sizes):
    """
    Transcripts from a GTF (e.g. UCSC ce11.refGene.gtf.gz).
    UCSC refGene GTFs have exon/CDS lines but usually no 'transcript' lines, so
    each transcript's span = min exon start .. max exon end. GTF is 1-based,
    inclusive -> converted to 0-based half-open (BED style) here.
    Gene symbol = gene_name if present, else gene_id (UCSC puts the symbol in gene_id).
    A transcript ID that maps to several places is kept per (chrom, strand) locus.
    """
    attr_re = re.compile(r'(\S+)\s+"([^"]*)"')
    opener = gzip.open if path.lower().endswith(".gz") else open
    spans = {}           # (tx_id, chrom, strand) -> [start, end, gene]
    n_lines = n_exon = 0
    feats = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            n_lines += 1
            feats[f[2]] = feats.get(f[2], 0) + 1
            if f[2] != "exon" or f[0] not in chrom_sizes:
                continue
            n_exon += 1
            a = dict(attr_re.findall(f[8]))
            tid = a.get("transcript_id")
            gene = a.get("gene_name") or a.get("gene_id") or tid
            if tid is None:
                continue
            key = (tid, f[0], f[6])
            s0, e0 = int(f[3]) - 1, int(f[4])          # 1-based inclusive -> 0-based half-open
            if key in spans:
                spans[key][0] = min(spans[key][0], s0)
                spans[key][1] = max(spans[key][1], e0)
            else:
                spans[key] = [s0, e0, gene]
    print(f"    GTF: {n_lines:,d} records; feature types: "
          f"{dict(sorted(feats.items(), key=lambda kv: -kv[1])[:6])}")
    # --- Validation
    assert n_exon > 0, ("No exon lines on chrI-V/X in the GTF — check chromosome names "
                        "(GTF must use chrI, not I)")
    tx = pd.DataFrame([(c, s0, e0, tid, g, st) for (tid, c, st), (s0, e0, g) in spans.items()],
                      columns=["chrom", "start", "end", "transcript", "gene", "strand"])
    print(f"    {n_exon:,d} exons on chrI-V/X -> {len(tx):,d} transcripts")
    return tx


def load_transcripts_bigbed(bb_path, chrom_sizes):
    """
    Read transcripts from a UCSC refGene bigBed and collapse to ONE transcript
    per gene (the longest), so each gene is counted once.
    Gene symbol = 'name2'/'geneName' column when present (bigGenePred), else name.
    """
    import pyBigWig
    bb = pyBigWig.open(bb_path)
    assert bb.isBigBed(), f"{bb_path} is not a bigBed file"
    sql = bb.SQL().decode() if isinstance(bb.SQL(), bytes) else bb.SQL()
    fields = re.findall(r"^\s*\S+\s+(\w+)\s*;", sql, flags=re.M)
    print(f"    bigBed fields: {fields[:14]}{' ...' if len(fields) > 14 else ''}")
    # column index (within the 'rest' string = fields from #4 on) of the gene symbol
    sym_idx = None
    for key in ("name2", "geneName"):
        if key in fields:
            sym_idx = fields.index(key) - 3
            break
    print(f"    gene symbol column: {fields[sym_idx + 3] if sym_idx is not None else 'name (no name2)'}")

    bb_chroms = bb.chroms()
    missing = [c for c in chrom_sizes if c not in bb_chroms]
    assert not missing, f"bigBed lacks {missing}; it has {list(bb_chroms)[:10]}"
    rows = []
    for c in chrom_sizes:
        for s, e, rest in (bb.entries(c, 0, bb_chroms[c]) or []):
            f = rest.split("\t")
            sym = f[sym_idx] if sym_idx is not None and len(f) > sym_idx and f[sym_idx] not in ("", ".") else f[0]
            rows.append((c, s, e, f[0], sym, f[2]))
    bb.close()
    tx = pd.DataFrame(rows, columns=["chrom", "start", "end", "transcript", "gene", "strand"])
    assert len(tx), "No transcripts read from the bigBed"
    return tx


def collapse_to_genes(tx, chrom_sizes):
    """One transcript per gene (the longest), so each gene is counted once."""
    # --- Validation
    assert len(tx), "No transcripts loaded"
    assert tx["strand"].isin(["+", "-"]).all(), f"Odd strand values: {tx['strand'].unique()}"
    assert (tx["end"] > tx["start"]).all()

    tx = tx.copy()
    tx["length"] = tx["end"] - tx["start"]
    genes = (tx.sort_values("length", ascending=False)
               .drop_duplicates("gene", keep="first")
               .sort_values(["chrom", "start"]).reset_index(drop=True))
    genes["TSS"] = np.where(genes["strand"] == "+", genes["start"], genes["end"])
    genes["TES"] = np.where(genes["strand"] == "+", genes["end"], genes["start"])
    print(f"    {len(tx):,d} transcripts -> {len(genes):,d} genes (longest transcript each)")
    print(f"    gene length: median {genes['length'].median():,.0f} bp | "
          f"{(genes['length'] >= MIN_GENE_LEN).sum():,d} genes >= {MIN_GENE_LEN} bp (metagene)")
    print(genes.groupby("chrom").size().reindex(chrom_sizes.keys(), fill_value=0)
          .rename("genes").to_string())
    return genes


# =============================================================================
# 1b. Experimental TSSs (Jänes et al. 2018)
# =============================================================================
def load_janes_tss(path):
    """
    Coding-promoter TSSs from Jänes et al. 2018 (eLife 7:e37344), Figure 2—source data 1.
    Each element is annotated per strand; a strand counts when annot_<strand> ==
    'coding_promoter'. TSS = tss_<strand>_ce11 (max short-cap signal within 125 bp
    of the accessibility peak; +60 bp best guess when no reproducible short cap).
    'emb' = transcription elongation from the promoter in wild-type embryos
    (lcap_wt_emb_<strand>_passed_jump OR _incr).
    """
    d = pd.read_csv(path, sep="\t", low_memory=False)
    need = {"chrom_ce11", "annot_fwd", "annot_rev", "tss_fwd_ce11", "tss_rev_ce11",
            "promoter_gene_id_fwd", "promoter_locus_id_fwd", "lcap_wt_emb_fwd_passed_jump"}
    # --- Validation: is this really the Jänes table?
    assert need <= set(d.columns), f"{path} lacks columns {sorted(need - set(d.columns))}"
    parts = []
    for s, strand in (("fwd", "+"), ("rev", "-")):
        m = d[f"annot_{s}"] == "coding_promoter"
        parts.append(pd.DataFrame({
            "chrom": d.loc[m, "chrom_ce11"], "tss": d.loc[m, f"tss_{s}_ce11"].astype(int),
            "strand": strand,
            "gene_id": d.loc[m, f"promoter_gene_id_{s}"], "locus": d.loc[m, f"promoter_locus_id_{s}"],
            "emb": (d.loc[m, f"lcap_wt_emb_{s}_passed_jump"] | d.loc[m, f"lcap_wt_emb_{s}_passed_incr"]),
            "scap": d.loc[m, f"scap_{s}_passed"]}))
    t = pd.concat(parts, ignore_index=True)
    print(f"    Jänes table: {len(d):,d} elements -> {len(t):,d} coding promoters for "
          f"{t['gene_id'].nunique():,d} genes ({t['emb'].sum():,d} active in embryo)")
    return t


def load_optimised_ends(path):
    """
    GRO-seq-optimised gene ends from rloop_gene_rank.py:
      <label>_genes_all.tsv     (preferred: also has tss_source / tes_source and the
                                 annotated ends TSS_annot / TES_annot)
      <label>_genes_optimised.bed  (BED6; ends only, sources unknown)
    Returns one row per gene: gene, chrom, strand, TSS, TES, tss_source, tes_source
    (+ TSS_annot, TES_annot when available).
    """
    if path.lower().endswith(".bed"):
        d = pd.read_csv(path, sep="\t", header=None, usecols=range(6), comment="#",
                        names=["chrom", "start", "end", "gene", "score", "strand"],
                        dtype={"chrom": str, "gene": str})
        d["TSS"] = np.where(d["strand"] == "+", d["start"], d["end"])
        d["TES"] = np.where(d["strand"] == "+", d["end"], d["start"])
        d["tss_source"] = d["tes_source"] = "unknown"
        print(f"    ends file (BED6): {len(d):,d} genes; TSS/TES sources not in a BED -> 'unknown'")
    else:
        d = pd.read_csv(path, sep="\t", dtype={"chrom": str, "gene": str})
        need = {"gene", "chrom", "strand", "TSS", "TES"}
        # --- Validation: is this rloop_gene_rank.py output?
        assert need <= set(d.columns), (f"{path} lacks columns {sorted(need - set(d.columns))} — "
                                        "use <label>_genes_all.tsv from rloop_gene_rank.py")
        for c in ("tss_source", "tes_source"):
            if c not in d.columns:
                d[c] = "unknown"
        print(f"    ends file: {len(d):,d} genes")
    keep = ["gene", "chrom", "strand", "TSS", "TES", "tss_source", "tes_source"] + \
           [c for c in ("TSS_annot", "TES_annot") if c in d.columns]
    d = d[keep].copy()
    # --- Validation: one row per gene, valid strand, TES on the 3' side of the TSS
    assert d["gene"].is_unique, f"{path}: gene names repeat"
    assert d["strand"].isin(["+", "-"]).all(), f"{path}: strand must be + or -"
    ok3 = np.where(d["strand"] == "+", d["TES"] > d["TSS"], d["TES"] < d["TSS"])
    assert ok3.all(), f"{path}: {int((~ok3).sum())} genes have the TES on the 5' side of the TSS"
    for c in ("tss_source", "tes_source"):
        print(f"    {c}: " + ", ".join(f"{k} {n:,d}" for k, n in d[c].value_counts().items()))
    return d


def apply_optimised_ends(genes, ends, require):
    """
    Replace BOTH ends of every gene with the GRO-seq-optimised TSS and TES.
    Matching by gene name; chromosome and strand must agree.
    require: none (all genes) | tss | tes | both -> keep only genes whose TSS /
             TES / both ends were set by GRO-seq (source 'groseq').
    Genes not in the ends file are dropped (reported).
    """
    e = ends.rename(columns={c: f"{c}_opt" for c in ends.columns if c != "gene"})
    m = genes.merge(e, on="gene", how="left")
    found = m["TSS_opt"].notna()
    same = found & (m["chrom"] == m["chrom_opt"]) & (m["strand"] == m["strand_opt"])
    print(f"    genes matched in the ends file: {int(found.sum()):,d} / {len(m):,d} "
          f"({100 * found.mean():.1f}%) | chromosome/strand disagree: {int((found & ~same).sum()):,d}")
    # --- Validation: the two scripts should use the same genes (same gene BED + ^21ur- rule)
    if found.mean() < 0.95:
        print("    WARNING: < 95% of genes found — was rloop_gene_rank.py run on the same gene "
              "file with the same --exclude?")
    assert same.sum() > 0, "no genes matched the ends file — check gene names"
    m = m[same].copy()
    # --- Validation: annotated ends should be identical in both scripts
    if "TSS_annot_opt" in m.columns:
        diff = ((m["TSS"] != m["TSS_annot_opt"]) | (m["TES"] != m["TES_annot_opt"])).sum()
        print(f"    annotated ends identical in both scripts: {len(m) - int(diff):,d} / {len(m):,d}"
              + (f"  WARNING: {int(diff):,d} differ (different gene file?)" if diff else ""))

    # optional: only genes whose ends really came from GRO-seq
    g_tss = m["tss_source_opt"] == "groseq"
    g_tes = m["tes_source_opt"] == "groseq"
    if require != "none":
        assert (m["tss_source_opt"] != "unknown").any(), \
            "--ends-require needs tss_source/tes_source: use <label>_genes_all.tsv, not the BED"
        keep = {"tss": g_tss, "tes": g_tes, "both": g_tss & g_tes}[require]
        print(f"    --ends-require {require}: {int(keep.sum()):,d} / {len(m):,d} genes kept")
        m, g_tss, g_tes = m[keep], g_tss[keep], g_tes[keep]
    print(f"    ends set by GRO-seq: TSS {int(g_tss.sum()):,d}, TES {int(g_tes.sum()):,d}, "
          f"both {int((g_tss & g_tes).sum()):,d} of {len(m):,d} genes")

    out = m.copy()
    out["TSS_annot"], out["TES_annot"] = out["TSS"], out["TES"]
    out["TSS"] = out["TSS_opt"].astype(int)
    out["TES"] = out["TES_opt"].astype(int)
    out["tss_source"], out["tes_source"] = out["tss_source_opt"], out["tes_source_opt"]
    out["start"] = np.minimum(out["TSS"], out["TES"])
    out["end"] = np.maximum(out["TSS"], out["TES"])
    out["length"] = out["end"] - out["start"]
    out = out.drop(columns=[c for c in out.columns if c.endswith("_opt")])

    # --- Validation / report: how far the ends moved
    tss_sh = np.where(out["strand"] == "+", out["TSS_annot"] - out["TSS"], out["TSS"] - out["TSS_annot"])
    tes_sh = np.where(out["strand"] == "+", out["TES"] - out["TES_annot"], out["TES_annot"] - out["TES"])
    for nm, sh, sign in (("TSS", tss_sh, "upstream"), ("TES", tes_sh, "downstream")):
        moved = sh[sh != 0]
        if len(moved):
            print(f"    {nm} moved for {len(moved):,d} genes (+ = {sign}): median {np.median(moved):,.0f} bp, "
                  f"IQR {np.percentile(moved, 25):,.0f} to {np.percentile(moved, 75):,.0f} bp")
    assert (out["end"] > out["start"]).all(), "a gene has end <= start after applying GRO-seq ends"
    assert np.where(out["strand"] == "+", out["TSS"] == out["start"], out["TSS"] == out["end"]).all(), \
        "TSS not at the gene's 5' end"
    print(f"    gene length (GRO-seq ends): median {out['length'].median():,.0f} bp "
          f"(annotated: {genes['length'].median():,.0f} bp) | "
          f"{(out['length'] >= MIN_GENE_LEN).sum():,d} genes >= {MIN_GENE_LEN} bp (metagene)")
    return out.sort_values(["chrom", "start"]).reset_index(drop=True)


def apply_janes_tss(genes, jt, missing, src="Jänes"):
    """
    Replace each gene's annotated 5' end with its Jänes TSS.
    Matching: gene name in the gene file == Jänes locus name OR WormBase gene ID,
    same chromosome and strand, and within TSS_MAX_SHIFT of the annotated 5' end.
    Choice when a gene has several promoters: embryo-active first, then reproducible
    short-cap TSS, then closest to the annotated 5' end.
    missing = 'drop' (default; genes without a Jänes TSS removed) or 'keep'
    (they keep the annotated 5' end; mixes two kinds of TSS — not recommended).
    """
    by_locus = jt.set_index("locus", drop=False)
    by_id = jt.set_index("gene_id", drop=False)
    new_tss, info = [], []
    n_name = n_none = n_far = 0
    for g in genes.itertuples(index=False):
        cand = None
        for idx in (by_locus, by_id):
            if g.gene in idx.index:
                cand = idx.loc[[g.gene]]
                break
        if cand is None:
            n_name += 1; new_tss.append(np.nan); info.append(""); continue
        cand = cand[(cand["chrom"] == g.chrom) & (cand["strand"] == g.strand)].copy()
        cand["dist"] = (cand["tss"] - g.TSS).abs()
        cand = cand[cand["dist"] <= TSS_MAX_SHIFT]
        if cand.empty:
            n_far += 1; new_tss.append(np.nan); info.append(""); continue
        best = cand.sort_values(["emb", "scap", "dist"], ascending=[False, False, True]).iloc[0]
        new_tss.append(int(best["tss"]))
        info.append("emb" if best["emb"] else "not_emb")
    out = genes.copy()
    out["TSS_annot"] = out["TSS"]
    out["TSS_janes"] = new_tss
    out["janes_tss_embryo"] = info
    hit = out["TSS_janes"].notna()

    # --- Validation / report
    shift = np.where(out["strand"] == "+", out["TSS_annot"] - out["TSS_janes"],
                     out["TSS_janes"] - out["TSS_annot"])           # >0 = Jänes TSS upstream
    sh = pd.Series(shift[hit.to_numpy()])
    print(f"    genes matched to a {src} TSS: {hit.sum():,d} / {len(out):,d} "
          f"({100 * hit.mean():.1f}%) | not in table: {n_name:,d} | no promoter within "
          f"{TSS_MAX_SHIFT // 1000} kb on same strand: {n_far:,d}")
    if hit.sum() == 0:
        raise SystemExit("No genes matched — gene names in the gene file are neither Jänes "
                         f"locus names nor WBGene IDs (first names: {list(genes['gene'].head(5))})")
    if src == "Jänes":
        print(f"    of matched: {(out['janes_tss_embryo'] == 'emb').sum():,d} embryo-active promoters")
    print(f"    {src} TSS relative to annotated 5' end (+ = upstream): median {sh.median():,.0f} bp, "
          f"IQR {sh.quantile(.25):,.0f} to {sh.quantile(.75):,.0f} bp; "
          f"{(sh > 0).mean() * 100:.0f}% upstream")

    if missing == "drop":
        out = out[hit].copy()
        print(f"    genes without a {src} TSS removed (--tss-missing drop): {len(out):,d} genes kept")
    else:
        out["TSS_janes"] = out["TSS_janes"].fillna(out["TSS_annot"])
        print(f"    genes without a {src} TSS keep the annotated 5' end (--tss-missing keep)")
    # move the 5' end of each gene to the new TSS; TES (3' end) unchanged
    out["TSS"] = out["TSS_janes"].astype(int)
    plus = out["strand"] == "+"
    out.loc[plus, "start"] = out.loc[plus, "TSS"]
    out.loc[~plus, "end"] = out.loc[~plus, "TSS"]
    bad = out["end"] <= out["start"]
    if bad.any():
        print(f"    {bad.sum():,d} genes dropped: {src} TSS lies beyond the gene's 3' end")
        out = out[~bad]
    out["length"] = out["end"] - out["start"]
    return out.reset_index(drop=True)


# =============================================================================
# 2. Signal arrays (read midpoints, 10 bp bins, masked bins = NaN)
# =============================================================================
def build_signal(bam_path, chrom_sizes, mask):
    arrays, total, removed = {}, 0, 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        assert bam.has_index(), f"{bam_path} has no index"
        for c, L in chrom_sizes.items():
            nb = -(-L // RES)
            mids = np.fromiter(((r.reference_start + r.reference_end) // 2
                                for r in bam.fetch(c)
                                if not (r.is_unmapped or r.is_secondary or r.is_qcfail
                                        or r.is_duplicate) and r.reference_end is not None),
                               dtype=np.int64)
            cnt = np.bincount(np.clip(mids // RES, 0, nb - 1), minlength=nb).astype(float)
            if mask and c in mask:
                m = np.zeros(nb, bool)
                for a, b in zip(*mask[c]):
                    m[int(a) // RES: -(-int(b) // RES)] = True
                removed += int(cnt[m].sum())
                cnt[m] = np.nan
            total += int(np.nansum(cnt))
            arrays[c] = cnt
            print(f"    {c:7s}: {len(mids):>11,d} reads | "
                  f"{int(np.isnan(cnt).sum()):,d} masked {RES}-bp bins")
    # --- Validation
    assert total > 100_000, f"Only {total} reads after masking"
    # reads per 10M nuclear reads, per kb: count per bin * norm * (1000 / RES)
    factor = SCALE / total * (1000 / RES)
    for c in arrays:
        arrays[c] *= factor
    print(f"    nuclear reads used: {total:,d} ({removed:,d} removed by mask) | "
          f"unit: reads per kb per 10M")
    return arrays


def genome_background(arrays):
    """Median density of 1 kb tiles (>= 50% unmasked) across chrI-V + X."""
    k = 1000 // RES
    vals = []
    for a in arrays.values():
        n = len(a) // k
        t = a[: n * k].reshape(n, k)
        ok = np.isfinite(t).mean(1) >= MIN_UNMASKED
        vals.append(np.nanmean(t[ok], axis=1))
    v = np.concatenate(vals)
    bg = float(np.median(v))
    # --- Validation
    assert bg > 0, "Genome background is 0 — library too sparse for 1 kb tiles"
    print(f"    genome background (median 1 kb tile): {bg:.3f} reads/kb/10M "
          f"(from {len(v):,d} tiles)")
    return bg


def window_density(arr, s, e):
    """Mean signal in [s, e) or NaN if empty / < MIN_UNMASKED usable."""
    if e <= s:
        return np.nan, 0.0
    i0, i1 = max(s // RES, 0), min(-(-e // RES), len(arr))
    if i1 <= i0:
        return np.nan, 0.0
    seg = arr[i0:i1]
    frac = float(np.isfinite(seg).mean())
    return (float(np.nanmean(seg)) if frac >= MIN_UNMASKED else np.nan), frac


def binned(arr, lo, hi, nbins):
    """Signal over [lo, hi) averaged into nbins equal bins (NaN-aware, padded off-chrom)."""
    i0, i1 = lo // RES, -(-hi // RES)
    idx = np.arange(i0, i1)
    seg = np.full(len(idx), np.nan)
    ok = (idx >= 0) & (idx < len(arr))
    seg[ok] = arr[idx[ok]]
    edges = np.linspace(0, len(seg), nbins + 1).round().astype(int)[:-1]
    fin = np.isfinite(seg)
    sums = np.add.reduceat(np.where(fin, seg, 0.0), edges)
    cnts = np.add.reduceat(fin.astype(int), edges)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnts > 0, sums / cnts, np.nan)


# =============================================================================
# 3. Per-gene windows, densities and categories
# =============================================================================
def gene_windows(g, L):
    """Strand-aware windows (genomic coords, clipped to chromosome)."""
    tss, tes, s, e = int(g.TSS), int(g.TES), int(g.start), int(g.end)
    clip = lambda a, b: (max(0, a), min(L, b))
    w = {"promoter": clip(tss - PROM_FLANK, tss + PROM_FLANK),
         "terminal": clip(tes - PROM_FLANK, tes + PROM_FLANK),
         "gene_body": clip(s + PROM_FLANK, e - PROM_FLANK)}      # empty if gene < 4 kb
    if g.strand == "+":
        w["extended_promoter"] = clip(tss - PROM_FLANK - EXT_FLANK, tss - PROM_FLANK)
        w["extended_terminal"] = clip(tes + PROM_FLANK, tes + PROM_FLANK + EXT_FLANK)
    else:
        w["extended_promoter"] = clip(tss + PROM_FLANK, tss + PROM_FLANK + EXT_FLANK)
        w["extended_terminal"] = clip(tes - PROM_FLANK - EXT_FLANK, tes - PROM_FLANK)
    return w


def score_genes(genes, arrays, chrom_sizes, bg, peaks):
    keys = ["promoter", "terminal", "gene_body", "extended_promoter", "extended_terminal"]
    rec = []
    for g in genes.itertuples(index=False):
        w = gene_windows(g, chrom_sizes[g.chrom])
        row = {}
        for k in keys:
            d, frac = window_density(arrays[g.chrom], *w[k])
            row[f"{k}_density"] = d
            row[f"{k}_fold"] = d / bg if np.isfinite(d) else np.nan
            row[f"{k}_unmasked_frac"] = round(frac, 3)
            if peaks is not None:
                row[f"{k}_pos"] = overlaps_any(peaks, g.chrom, *w[k]) and frac >= MIN_UNMASKED
            else:
                row[f"{k}_pos"] = bool(np.isfinite(d) and d / bg >= CALL_FOLD)
        p, t = row["promoter_pos"], row["terminal_pos"]
        row["category"] = ("promoter_terminal" if p and t else "promoter" if p else
                           "terminal" if t else "gene_body" if row["gene_body_pos"] else
                           "extended_promoter" if row["extended_promoter_pos"] else
                           "extended_terminal" if row["extended_terminal_pos"] else "none")
        rec.append(row)
    out = pd.concat([genes.reset_index(drop=True), pd.DataFrame(rec)], axis=1)

    # --- Validation: every gene exactly one category, counts add up
    counts = out["category"].value_counts().reindex(CATEGORIES, fill_value=0)
    assert counts.sum() == len(out)
    print("    gene categories:")
    for c, n in counts.items():
        print(f"      {c:18s} {n:6,d} ({100 * n / len(out):5.1f}%)")
    return out, counts


# =============================================================================
# 4. Profiles
# =============================================================================
def metagene_matrix(genes, arrays):
    """Rows = genes (>= MIN_GENE_LEN), cols = 20 up + 100 body + 20 down bins."""
    sel = genes[genes["length"] >= MIN_GENE_LEN]
    M = np.full((len(sel), 2 * META_FLANK_BINS + META_BODY_BINS), np.nan)
    for i, g in enumerate(sel.itertuples(index=False)):
        a = arrays[g.chrom]
        up = binned(a, g.start - META_FLANK, g.start, META_FLANK_BINS)
        body = binned(a, g.start, g.end, META_BODY_BINS)
        dn = binned(a, g.end, g.end + META_FLANK, META_FLANK_BINS)
        row = np.concatenate([up, body, dn])
        M[i] = row[::-1] if g.strand == "-" else row        # orient 5' -> 3'
    return sel.reset_index(drop=True), M


def centred_matrix(genes, arrays, anchor):
    nb = 2 * CENTER_FLANK // CENTER_BIN
    M = np.full((len(genes), nb), np.nan)
    for i, g in enumerate(genes.itertuples(index=False)):
        x = int(getattr(g, anchor))
        row = binned(arrays[g.chrom], x - CENTER_FLANK, x + CENTER_FLANK, nb)
        M[i] = row[::-1] if g.strand == "-" else row
    return M


def summarise(M):
    """Mean and 95% CI (mean +/- 1.96 SEM) per column, NaN-aware."""
    n = np.isfinite(M).sum(0)
    mean = np.nanmean(M, 0)
    sem = np.nanstd(M, 0) / np.sqrt(np.maximum(n, 1))
    return mean, mean - 1.96 * sem, mean + 1.96 * sem, n


def plot_profiles(ax, x, M, cats, title, xticks, xlabels, min_genes=30, show=None):
    """All genes (black) + one line per category with >= min_genes genes."""
    out = []
    groups = [("all genes", np.ones(len(M), bool), "black")] + \
             [(c, cats == c, CAT_COLORS[c]) for c in CATEGORIES]
    for lab, m, col in groups:
        if m.sum() < min_genes:
            continue
        mean, lo, hi, n = summarise(M[m])
        f = lambda v: np.log2(np.clip(v, 0, None) + PSEUDOCOUNT)
        key = "all" if lab == "all genes" else lab
        drawn = (key in show) if show is not None else (key not in HIDE)
        if drawn:                                 # not drawn: line skipped, numbers kept
            ax.plot(x, f(mean), color=col, lw=2.2 if lab == "all genes" else 1.4,
                    label=f"{lab} (n={m.sum():,d})")
            ax.fill_between(x, f(lo), f(hi), color=col, alpha=0.15, linewidth=0)
        out.append(pd.DataFrame({"group": lab, "bin": np.arange(len(x)), "x": x,
                                 "mean": mean, "ci_low": lo, "ci_high": hi, "n_genes": n}))
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels)
    ax.set_xlim(min(xticks[0], x[0]), max(xticks[-1], x[-1]))   # keep end tick labels visible
    ax.set_ylabel("log2(R-loop reads per kb per 10M + 1)")
    ax.set_title(title, fontsize=11)
    return pd.concat(out, ignore_index=True)


# =============================================================================
# 4b. R-loop signal by transcription level (GRO-seq groups, --groups-from)
# =============================================================================
def load_groups(path):
    """TSV with columns 'gene' and 'group' (optional 'mean_rpkm'), e.g. groseq_embryo_groups.tsv."""
    g = pd.read_csv(path, sep="\t")
    assert {"gene", "group"} <= set(g.columns), f"{path}: needs columns 'gene' and 'group'"
    g["group"] = g["group"].astype(str).str.lower()
    unknown = set(g["group"]) - set(EXPR_ORDER)
    assert not unknown, f"{path}: unknown groups {sorted(unknown)} (expected {EXPR_ORDER})"
    g = g.drop_duplicates("gene")
    print(f"[Check] transcription groups: {path}")
    print("    " + " | ".join(f"{k} {n:,d}" for k, n in
                              g["group"].value_counts().reindex(EXPR_ORDER, fill_value=0).items()))
    return g


def plot_group_lines(ax, x, M, groups, min_genes=30):
    """One line (mean, 95% CI shading) per transcription group, log2(signal + 1)."""
    out = []
    f = lambda v: np.log2(np.clip(v, 0, None) + PSEUDOCOUNT)
    for grp in EXPR_ORDER:
        m = groups == grp
        if m.sum() < min_genes:
            print(f"    (skipped {grp}: only {m.sum()} genes)")
            continue
        mean, lo, hi, n = summarise(M[m])
        if grp in EXPR_SHOW:                 # not drawn: still written to the TSV
            ax.plot(x, f(mean), color=EXPR_COLORS[grp], lw=1.8, label=f"{grp} (n={m.sum():,d})")
            ax.fill_between(x, f(lo), f(hi), color=EXPR_COLORS[grp], alpha=0.18, linewidth=0)
        out.append(pd.DataFrame({"group": grp, "bin": np.arange(len(x)), "x": x, "mean": mean,
                                 "ci_low": lo, "ci_high": hi, "n_genes": n}))
    ax.set_ylabel("log2(R-loop reads per kb per 10M + 1)")
    return pd.concat(out, ignore_index=True)


def expression_profiles(table, arrays, label_cat, note):
    """
    Metagene, TSS/TES profiles, window boxplots and category make-up split by
    GRO-seq transcription group (silent / low / medium / high).
    Same idea as Sanz et al. 2016 (Mol Cell 63:167), Fig. 3: DRIP signal rises with
    nascent transcription (GRO-seq).
    """
    from scipy.stats import kruskal, spearmanr
    print("[6] R-loop signal by transcription level (GRO-seq groups)")
    t = table.merge(GROUPS, on="gene", how="inner")
    # --- Validation: most genes should find a group (same gene BED + same exclusions)
    frac = len(t) / len(table)
    print(f"    {len(t):,d} / {len(table):,d} genes ({100 * frac:.1f}%) matched a transcription group")
    assert len(t) > 0, "No gene names in common with --groups-from — same gene file used for both?"
    if frac < 0.8:
        print("    WARNING: < 80% matched — check the two gene files use the same names")
    grp_all = t["group"].to_numpy()
    # ---- what is in each group? (chrX = dosage-compensated; length can bias RPKM)
    comp = t.groupby("group").agg(n=("gene", "size"), pct_chrX=("chrom", lambda c: 100 * (c == "chrX").mean()),
                                  median_len_bp=("length", "median")).reindex(EXPR_ORDER)
    print("    group composition:\n" + comp.round(1).to_string())
    comp.to_csv(f"{OUTDIR}/{label_cat}_gro_composition.tsv", sep="\t")

    # ---- metagene by group
    sel, M = metagene_matrix(t, arrays)
    nb = 2 * META_FLANK_BINS + META_BODY_BINS
    x = np.arange(nb)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    prof = plot_group_lines(ax, x, M, sel["group"].to_numpy())
    ax.set_xticks([0, META_FLANK_BINS, META_FLANK_BINS + META_BODY_BINS, nb - 1])
    ax.set_xticklabels([f"-{META_FLANK // 1000} kb", "TSS", "TES", f"+{META_FLANK // 1000} kb"])
    ax.set_xlim(0, nb - 1)
    for b in (META_FLANK_BINS, META_FLANK_BINS + META_BODY_BINS):
        ax.axvline(b, color="grey", lw=0.8, ls="--")
    ax.set_xlabel("Position (flanks 100 bp bins; gene body scaled to 100 bins)")
    ax.set_title(f"C. elegans embryo R-loop metagene — "
                 f"{'by GRO-seq level' if not EXPR_TAG else '+'.join(g for g in EXPR_ORDER if g in EXPR_SHOW) + ' GRO-seq genes'}"
                 f"{note}", fontsize=11)
    ax.legend(frameon=False, fontsize=8, title="GRO-seq group", title_fontsize=8)
    save(fig, f"{label_cat}_gro_meta{EXPR_TAG}")
    prof.to_csv(f"{OUTDIR}/{label_cat}_gro_meta.tsv", sep="\t", index=False)

    # ---- TSS / TES centred, all genes of each group
    nbc = 2 * CENTER_FLANK // CENTER_BIN
    xc = (np.arange(nbc) + 0.5) * CENTER_BIN - CENTER_FLANK
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
    outs = []
    for ax, anchor in zip(axes, ["TSS", "TES"]):
        p = plot_group_lines(ax, xc, centred_matrix(t, arrays, anchor), grp_all)
        ax.set_xticks([-CENTER_FLANK, -CENTER_FLANK // 2, 0, CENTER_FLANK // 2, CENTER_FLANK])
        ax.set_xticklabels([f"{-CENTER_FLANK // 1000} kb", f"{-CENTER_FLANK / 2000:g} kb", anchor,
                            f"+{CENTER_FLANK / 2000:g} kb", f"+{CENTER_FLANK // 1000} kb"])
        ax.set_xlim(-CENTER_FLANK, CENTER_FLANK)
        ax.axvline(0, color="grey", lw=0.8, ls="--")
        ax.set_xlabel(f"Distance from {anchor} (bp, strand-aware; {CENTER_BIN} bp bins)")
        who = ("all genes by GRO-seq level" if not EXPR_TAG else
               "+".join(g for g in EXPR_ORDER if g in EXPR_SHOW) + " GRO-seq genes")
        ax.set_title(f"Centred on {anchor} — {who}", fontsize=11)
        ax.legend(frameon=False, fontsize=8)
        p.insert(0, "anchor", anchor)
        outs.append(p)
    axes[1].set_ylabel("")
    if note:
        fig.suptitle(note.strip(" —"), fontsize=10, y=1.0)
    save(fig, f"{label_cat}_gro_tsstes{EXPR_TAG}")
    pd.concat(outs).to_csv(f"{OUTDIR}/{label_cat}_gro_tsstes.tsv", sep="\t", index=False)

    # ---- per-window boxplots + statistics
    wins = ["promoter", "gene_body", "terminal"]
    fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=True)
    stats = []
    for ax, w in zip(axes, wins):
        col = f"{w}_density"
        data = [np.log2(t.loc[(t["group"] == g) & np.isfinite(t[col]), col] + PSEUDOCOUNT)
                for g in EXPR_ORDER]
        keep = [i for i, d in enumerate(data) if len(d) >= 5]
        if not keep:                      # e.g. gene-body window empty (genes < 4 kb)
            ax.text(0.5, 0.5, "too few genes", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(f"{w.replace('_', ' ')} window", fontsize=10)
            continue
        # tick labels set separately: boxplot(labels=) was renamed in newer matplotlib
        bp = ax.boxplot([data[i] for i in keep], showfliers=False, patch_artist=True, widths=0.6)
        ax.set_xticks(range(1, len(keep) + 1))
        ax.set_xticklabels([f"{EXPR_ORDER[i]}\nn={len(data[i]):,d}" for i in keep], fontsize=8)
        for patch, i in zip(bp["boxes"], keep):
            patch.set_facecolor(EXPR_COLORS[EXPR_ORDER[i]]); patch.set_alpha(0.7)
        H, pk = kruskal(*[data[i] for i in keep]) if len(keep) > 1 else (np.nan, np.nan)
        ok = np.isfinite(t[col])
        rho, ps = (spearmanr(t.loc[ok, "mean_rpkm"], t.loc[ok, col]) if "mean_rpkm" in t
                   else (np.nan, np.nan))
        stats.append({"window": w, "kruskal_H": H, "kruskal_p": pk, "spearman_rho_vs_rpkm": rho,
                      "spearman_p": ps, **{f"median_{EXPR_ORDER[i]}": float(np.median(data[i]))
                                          for i in keep}})
        ax.set_title(f"{w.replace('_', ' ')} window\nKruskal–Wallis p = {pk:.1e}; "
                     f"Spearman ρ = {rho:.2f}", fontsize=10)
        ax.set_xlabel("GRO-seq group")
    axes[0].set_ylabel("log2(R-loop reads per kb per 10M + 1)")
    fig.suptitle(f"R-loop density per window by transcription level{note}", fontsize=11, y=1.04)
    save(fig, f"{label_cat}_gro_box")
    st = pd.DataFrame(stats)
    st.to_csv(f"{OUTDIR}/{label_cat}_gro_stats.tsv", sep="\t", index=False)
    print(st.round(4).to_string(index=False))

    # ---- R-loop category make-up of each group (% of genes, stacked)
    ct = pd.crosstab(t["group"], t["category"]).reindex(index=EXPR_ORDER, columns=CATEGORIES,
                                                         fill_value=0)
    ct = ct.loc[ct.sum(1) > 0]
    pct = 100 * ct.div(ct.sum(1), axis=0)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    bottom = np.zeros(len(pct))
    for c in CATEGORIES:
        ax.bar(pct.index, pct[c], bottom=bottom, color=CAT_COLORS[c], label=c, edgecolor="white", lw=0.5)
        bottom += pct[c].to_numpy()
    for i, (g, n) in enumerate(ct.sum(1).items()):
        ax.text(i, 101, f"n={n:,d}", ha="center", va="bottom", fontsize=8)
    ax.set_ylim(0, 108)
    ax.set_ylabel("% of genes in group")
    ax.set_xlabel("GRO-seq group")
    ax.set_title(f"R-loop category by transcription level{note}", fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
    save(fig, f"{label_cat}_gro_cats")
    ct.to_csv(f"{OUTDIR}/{label_cat}_gro_cats.tsv", sep="\t")
    # --- Validation: every matched gene counted once
    assert ct.to_numpy().sum() == len(t)

    if TOP_N:
        top_n_profiles(t, arrays, label_cat, note)


def top_n_profiles(t, arrays, label_cat, note):
    """
    TSS- and TES-centred R-loop profiles for only the TOP_N most transcribed genes
    (highest GRO-seq mean RPKM; silent genes never included). Optionally only genes
    >= TOP_MIN_LEN bp are ranked, because RPKM favours short genes.
    """
    print(f"[7] Top {TOP_N:,d} most transcribed genes (GRO-seq RPKM"
          f"{f', genes >= {TOP_MIN_LEN:,d} bp' if TOP_MIN_LEN else ''})")
    assert "mean_rpkm" in t.columns, "--top-n needs a 'mean_rpkm' column in the --groups-from file"
    pool = t[(t["group"] != "silent") & (t["length"] >= TOP_MIN_LEN)]
    top = pool.sort_values("mean_rpkm", ascending=False).head(TOP_N).reset_index(drop=True)
    # --- Validation: enough genes, and report what was selected
    if len(top) < TOP_N:
        print(f"    WARNING: only {len(top):,d} genes available (asked for {TOP_N:,d})")
    assert len(top) >= 30, "fewer than 30 genes to plot"
    print(f"    selected {len(top):,d} genes | RPKM {top['mean_rpkm'].min():.2f} to "
          f"{top['mean_rpkm'].max():.2f} (median {top['mean_rpkm'].median():.2f}) | "
          f"median length {top['length'].median():,.0f} bp (all expressed: "
          f"{pool['length'].median():,.0f} bp) | chrX {100 * (top['chrom'] == 'chrX').mean():.1f}%")
    print(f"    R-loop categories in top set: "
          + ", ".join(f"{c} {n}" for c, n in top["category"].value_counts().items()))

    nbc = 2 * CENTER_FLANK // CENTER_BIN
    xc = (np.arange(nbc) + 0.5) * CENTER_BIN - CENTER_FLANK
    f = lambda v: np.log2(np.clip(v, 0, None) + PSEUDOCOUNT)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
    outs = []
    for ax, anchor in zip(axes, ["TSS", "TES"]):
        M = centred_matrix(top, arrays, anchor)
        mean, lo, hi, n = summarise(M)
        ax.plot(xc, f(mean), color=EXPR_COLORS["high"], lw=2, label=f"top {len(top):,d} genes")
        ax.fill_between(xc, f(lo), f(hi), color=EXPR_COLORS["high"], alpha=0.2, linewidth=0)
        ax.set_xticks([-CENTER_FLANK, -CENTER_FLANK // 2, 0, CENTER_FLANK // 2, CENTER_FLANK])
        ax.set_xticklabels([f"{-CENTER_FLANK // 1000} kb", f"{-CENTER_FLANK / 2000:g} kb", anchor,
                            f"+{CENTER_FLANK / 2000:g} kb", f"+{CENTER_FLANK // 1000} kb"])
        ax.set_xlim(-CENTER_FLANK, CENTER_FLANK)
        ax.axvline(0, color="grey", lw=0.8, ls="--")
        ax.set_xlabel(f"Distance from {anchor} (bp, strand-aware; {CENTER_BIN} bp bins)")
        ax.set_title(f"Centred on {anchor} — top {len(top):,d} transcribed genes", fontsize=11)
        ax.legend(frameon=False, fontsize=8)
        outs.append(pd.DataFrame({"anchor": anchor, "bin": np.arange(nbc), "x": xc, "mean": mean,
                                  "ci_low": lo, "ci_high": hi, "n_genes": n}))
    axes[0].set_ylabel("log2(R-loop reads per kb per 10M + 1)")
    if note:
        fig.suptitle(note.strip(" —"), fontsize=10, y=1.0)
    tag = f"_gro_top{TOP_N}" + (f"_min{TOP_MIN_LEN // 1000}kb" if TOP_MIN_LEN >= 1000 and TOP_MIN_LEN % 1000 == 0
                                else f"_min{TOP_MIN_LEN}bp" if TOP_MIN_LEN else "")
    save(fig, f"{label_cat}{tag}_tsstes")
    pd.concat(outs).to_csv(f"{OUTDIR}/{label_cat}{tag}_tsstes.tsv", sep="\t", index=False)
    cols = ["gene", "chrom", "start", "end", "strand", "TSS", "TES", "length", "mean_rpkm", "category"]
    top.assign(rank=np.arange(1, len(top) + 1))[["rank"] + cols].to_csv(
        f"{OUTDIR}/{label_cat}{tag}_genes.tsv", sep="\t", index=False)
    print(f"    Saved: {OUTDIR}/{label_cat}{tag}_genes.tsv")


# =============================================================================
# 5. One full run for a given mask
# =============================================================================
def run(mask_bed, mtag, args, chrom_sizes, genes, peaks):
    if mask_bed:
        mask, n = load_intervals(mask_bed)
        # e.g. celegans_embryo_m10 (plain 10x) or celegans_embryo_m10ext3 (extended mask)
        label = f"{SAMPLE}_{mtag}" + TSS_TAG
        note = f" — masked ({os.path.basename(mask_bed)})"
        print(f"\n######## mask: {mask_bed} ({n} regions) -> {label} ########")
    else:
        mask, label, note = None, SAMPLE + TSS_TAG, ""
        print(f"\n######## mask: none -> {label} ########")
    note += END_NOTE                     # e.g. ' — GRO-seq TSS/TES' in every plot title
    # category mode in the name only when not the default (signal, 2x): _pk or _s3
    mode = "peaks" if peaks is not None else f"signal{CALL_FOLD:g}x"
    tag = "_pk" if peaks is not None else ("" if CALL_FOLD == 2 else f"_s{CALL_FOLD:g}")
    label_cat = f"{label}{tag}"

    print("[2] Signal arrays")
    arrays = build_signal(args.bam, chrom_sizes, mask)
    bg = genome_background(arrays)

    print(f"[3] Per-gene windows and categories ({'peak overlap' if peaks is not None else f'>= {CALL_FOLD:g}x background'})")
    table, counts = score_genes(genes, arrays, chrom_sizes, bg, peaks)
    tpath = f"{OUTDIR}/{label_cat}_genes.tsv"
    table.to_csv(tpath, sep="\t", index=False)
    print(f"    Saved: {tpath}")

    # ---- Category chart: pie (default) or bar (--cat-plot bar, Ascaris 03D_02b style)
    if CAT_PLOT == "pie":
        nz = counts[counts > 0]                       # empty categories left out of the pie
        pct = 100 * nz / nz.sum()
        fig, ax = plt.subplots(figsize=(9, 6))
        wedges, _, autotexts = ax.pie(
            nz.values, colors=[CAT_COLORS[c] for c in nz.index], startangle=90,
            counterclock=False, wedgeprops=dict(edgecolor="white", linewidth=1),
            autopct=lambda p: f"{p:.1f}%" if p >= 3 else "", pctdistance=0.75)
        for t in autotexts:
            t.set_fontsize(9)
        # legend carries every category with counts, so small slices stay readable
        ax.legend(wedges, [f"{c} — {n:,d} ({p:.1f}%)" for c, n, p in zip(nz.index, nz.values, pct)],
                  frameon=False, fontsize=9, loc="center left", bbox_to_anchor=(1.0, 0.5))
        ax.set_aspect("equal")
        ax.set_title(f"C. elegans genes by R-loop category (n = {counts.sum():,d}; {mode}){note}",
                     fontsize=11)
    else:
        fig, ax = plt.subplots(figsize=(8, 5.5))
        ax.bar(CATEGORIES, counts.values, color=[CAT_COLORS[c] for c in CATEGORIES])
        for i, v in enumerate(counts.values):
            ax.text(i, v, f"{v:,d}\n({100 * v / counts.sum():.1f}%)", ha="center", va="bottom", fontsize=9)
        ax.set_ylabel("Number of genes")
        ax.set_title(f"C. elegans genes by R-loop category ({mode}){note}", fontsize=11)
        ax.tick_params(axis="x", rotation=45)
    save(fig, f"{label_cat}_categories")

    cats_all = table["category"].to_numpy()

    print("[4] Metagene profile (2 kb | scaled body | 2 kb)")
    sel, M = metagene_matrix(table, arrays)
    print(f"    {len(sel):,d} genes >= {MIN_GENE_LEN} bp in metagene")
    nb = 2 * META_FLANK_BINS + META_BODY_BINS
    x = np.arange(nb)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    prof = plot_profiles(ax, x, M, sel["category"].to_numpy(),
                         f"C. elegans embryo R-loop metagene{note}",
                         [0, META_FLANK_BINS, META_FLANK_BINS + META_BODY_BINS, nb - 1],
                         [f"-{META_FLANK // 1000} kb", "TSS", "TES", f"+{META_FLANK // 1000} kb"])
    for b in (META_FLANK_BINS, META_FLANK_BINS + META_BODY_BINS):
        ax.axvline(b, color="grey", lw=0.8, ls="--")
    ax.set_xlabel("Position (flanks 100 bp bins; gene body scaled to 100 bins)")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    save(fig, f"{label_cat}_meta{HIDE_TAG}")
    prof.to_csv(f"{OUTDIR}/{label_cat}_meta.tsv", sep="\t", index=False)

    print("[5] TSS- and TES-centred profiles (+/- 3 kb)")
    nbc = 2 * CENTER_FLANK // CENTER_BIN
    xc = (np.arange(nbc) + 0.5) * CENTER_BIN - CENTER_FLANK
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
    outs = []
    for ax, anchor, show in zip(axes, ["TSS", "TES"], [set(TSS_GROUPS), set(TES_GROUPS)]):
        Mc = centred_matrix(table, arrays, anchor)
        p = plot_profiles(ax, xc, Mc, cats_all, f"Centred on {anchor}{note}",
                          [-CENTER_FLANK, -CENTER_FLANK // 2, 0, CENTER_FLANK // 2, CENTER_FLANK],
                          [f"{-CENTER_FLANK // 1000} kb", f"{-CENTER_FLANK / 2000:g} kb", anchor,
                           f"+{CENTER_FLANK / 2000:g} kb", f"+{CENTER_FLANK // 1000} kb"],
                          show=show)
        ax.axvline(0, color="grey", lw=0.8, ls="--")
        ax.set_xlabel(f"Distance from {anchor} (bp, strand-aware; {CENTER_BIN} bp bins)")
        p.insert(0, "anchor", anchor)
        outs.append(p)
    axes[1].set_ylabel("")
    for ax in axes:
        if ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=8)
    # non-default panel lines -> short codes, e.g. _P-A_T-A
    sel_tag = ("" if (TSS_GROUPS, TES_GROUPS) == (["promoter"], ["terminal"]) else
               "_" + "-".join(CODES[g] for g in TSS_GROUPS) +
               "_" + "-".join(CODES[g] for g in TES_GROUPS))
    save(fig, f"{label_cat}_tsstes{sel_tag}")
    pd.concat(outs).to_csv(f"{OUTDIR}/{label_cat}_tsstes.tsv", sep="\t", index=False)

    if GROUPS is not None:
        expression_profiles(table, arrays, label_cat, note)


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="R-loop signal across C. elegans genes")
    ap.add_argument("--genes", default=GENE_FILE,
                    help="Gene annotation: BED6+ (e.g. ce11genes.sorted.bed), GTF / GTF.gz, or refGene bigBed")
    ap.add_argument("--bam", default=BAM, help="DRIP (untreated) BAM")
    ap.add_argument("--mask-level", default="none",
                    help="none | 5 | none,5,10 -> MASK_DIR/rnaseh_artifacts_<level>x.bed; "
                         "10ext3 -> rnaseh_artifacts_10x_ext3x.bed (two-threshold mask, label m10ext3)")
    ap.add_argument("--mask-dir", default=MASK_DIR)
    ap.add_argument("--peaks", default=None,
                    help="Peak file (BED/broadPeak) -> peak-based categories instead of signal-based")
    ap.add_argument("--call-fold", type=float, default=CALL_FOLD,
                    help="Signal-based call: window >= this x genome background (default 2)")
    ap.add_argument("--formats", default="png,svg",
                    help="png | png,svg (default) | all (png always saved)")
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--hide", default="",
                    help="Lines to leave off the metagene/TSS-TES plots, comma-separated: "
                         "all, promoter_terminal, promoter, terminal, gene_body, "
                         "extended_promoter, extended_terminal, none (default: show all)")
    ap.add_argument("--tss", choices=["annot", "janes", "groseq"], default=TSS_MODE,
                    help="Gene ends: 'annot' (gene file, default), 'janes' = Jänes et al. 2018 TSS "
                         "(--tss-file; names get _jtss) or 'groseq' = GRO-seq-optimised TSS AND TES "
                         "from rloop_gene_rank.py (--ends-file; names get _gends)")
    ap.add_argument("--ends-file", default=ENDS_FILE,
                    help="With --tss groseq: <label>_genes_all.tsv (or _genes_optimised.bed) "
                         "from rloop_gene_rank.py")
    ap.add_argument("--ends-require", choices=["none", "tss", "tes", "both"], default=ENDS_REQUIRE,
                    help="With --tss groseq: keep only genes whose TSS / TES / both ends were set by "
                         "GRO-seq (default none = all genes)")
    ap.add_argument("--tss-file", default=TSS_FILE, help="Jänes et al. 2018 Figure 2—source data 1")
    ap.add_argument("--tss-missing", choices=["drop", "keep"], default="drop",
                    help="With --tss janes: drop genes without a Jänes TSS (default) or keep "
                         "their annotated 5' end")
    ap.add_argument("--cat-plot", choices=["pie", "bar"], default=CAT_PLOT,
                    help="Category chart style (default pie)")
    ap.add_argument("--tss-groups", default=",".join(TSS_GROUPS),
                    help="Lines in the TSS-centred panel (default: promoter). "
                         "e.g. promoter,promoter_terminal,all,none")
    ap.add_argument("--tes-groups", default=",".join(TES_GROUPS),
                    help="Lines in the TES-centred panel (default: terminal). "
                         "e.g. terminal,promoter_terminal,all,none")
    ap.add_argument("--exclude", default=",".join(EXCLUDE_PATTERNS),
                    help="Comma-separated gene-name patterns (regex) to remove, e.g. "
                         "'^21ur-' (default) or '^21ur-,^mir-'; 'none' keeps all genes")
    ap.add_argument("--expr-groups", default="silent,low,medium,high",
                    help="GRO-seq groups drawn in the _gro_meta and _gro_tsstes plots, e.g. 'high' or "
                         "'silent,high' (default: all four; TSVs always hold all groups)")
    ap.add_argument("--top-n", type=int, default=0,
                    help="Extra TSS/TES plot for only the N most transcribed genes (GRO-seq mean RPKM); "
                         "needs --groups-from. 0 = off")
    ap.add_argument("--top-min-length", type=int, default=0,
                    help="With --top-n: rank only genes >= this length in bp (RPKM favours short genes)")
    ap.add_argument("--groups-from", default=None,
                    help="TSV with 'gene' and 'group' columns (silent/low/medium/high), e.g. "
                         "groseq/groseq_embryo_groups.tsv -> extra *_gro_* plots by transcription level")
    args = ap.parse_args()

    OUTDIR, CALL_FOLD = args.outdir, args.call_fold
    valid = {"all"} | set(CATEGORIES)
    HIDE = {h.strip().lower() for h in args.hide.split(",") if h.strip()}
    # --- Validation: catch typos, and don't allow hiding every line
    assert HIDE <= valid, f"--hide: unknown {sorted(HIDE - valid)}; choose from {sorted(valid)}"
    assert HIDE != valid, "--hide: that hides every line — nothing would be plotted"
    # hidden plots get a suffix so they don't overwrite the full plots
    HIDE_TAG = ("_no" + "-".join(CODES[h] for h in sorted(HIDE, key=list(CODES).index))) if HIDE else ""
    print(f"[Check] lines hidden in plots: {sorted(HIDE) if HIDE else 'none'}")
    CAT_PLOT = args.cat_plot
    TSS_MODE = args.tss
    ENDS_REQUIRE = args.ends_require
    # file-name tag: _gends = GRO-seq ends; + _req<tss|tes|both> when filtered
    TSS_TAG = {"annot": "", "janes": "_jtss", "groseq": "_gends"}[TSS_MODE] + \
        (f"_req{ENDS_REQUIRE}" if TSS_MODE == "groseq" and ENDS_REQUIRE != "none" else "")
    if TSS_MODE == "groseq":
        assert os.path.exists(args.ends_file), (f"--ends-file not found: {args.ends_file} — "
                                                "run: sbatch rloop_gene_rank.sh")
        END_NOTE = " — GRO-seq TSS/TES" + (f" ({ENDS_REQUIRE} from GRO-seq)" if ENDS_REQUIRE != "none" else "")
    else:
        assert ENDS_REQUIRE == "none", "--ends-require only works with --tss groseq"
    if TSS_MODE == "janes":
        assert os.path.exists(args.tss_file), f"--tss-file not found: {args.tss_file}"
    TSS_GROUPS = [g.strip().lower() for g in args.tss_groups.split(",") if g.strip()]
    TES_GROUPS = [g.strip().lower() for g in args.tes_groups.split(",") if g.strip()]
    for nm, gl in (("--tss-groups", TSS_GROUPS), ("--tes-groups", TES_GROUPS)):
        # --- Validation: known names, at least one line per panel
        assert gl and set(gl) <= valid, f"{nm}: use names from {sorted(valid)} (got {gl})"
    print(f"[Check] TSS panel lines: {TSS_GROUPS} | TES panel lines: {TES_GROUPS}")
    EXCLUDE_PATTERNS = [] if args.exclude.lower() == "none" else \
        [p.strip() for p in args.exclude.split(",") if p.strip()]
    t = args.formats.lower().replace(" ", "")
    items = ["png", "svg", "pdf"] if t == "all" else t.split(",")
    assert set(items) <= {"png", "svg", "pdf"}, f"--formats: unknown {items}"
    FORMATS = ["png"] + [x for x in ("svg", "pdf") if x in items]
    assert CALL_FOLD > 1, "--call-fold must be > 1"
    assert "EDIT_ME" not in args.genes, ("Set GENE_FILE at the top of gene_profile.py "
                                         "(or --genes) to the full path of the gene file")
    assert os.path.exists(args.genes), f"Gene annotation not found: {args.genes}"
    os.makedirs(OUTDIR, exist_ok=True)
    if args.groups_from:
        assert os.path.exists(args.groups_from), f"--groups-from not found: {args.groups_from}"
        GROUPS = load_groups(args.groups_from)
    EXPR_SHOW = [g.strip().lower() for g in args.expr_groups.split(",") if g.strip()]
    # --- Validation: known group names, at least one
    assert EXPR_SHOW and set(EXPR_SHOW) <= set(EXPR_ORDER), \
        f"--expr-groups: choose from {EXPR_ORDER} (got {EXPR_SHOW})"
    EXPR_TAG = "" if set(EXPR_SHOW) == set(EXPR_ORDER) else "_" + "-".join(
        g for g in EXPR_ORDER if g in EXPR_SHOW)           # e.g. _high, _silent-high
    if GROUPS is not None:
        print(f"[Check] GRO-seq groups drawn: {EXPR_SHOW}")
    TOP_N, TOP_MIN_LEN = args.top_n, args.top_min_length
    # --- Validation: --top-n needs GRO-seq ranks
    assert TOP_N >= 0 and TOP_MIN_LEN >= 0, "--top-n / --top-min-length must be >= 0"
    assert not TOP_N or GROUPS is not None, "--top-n needs --groups-from (GRO-seq groups file)"
    if TOP_N:
        print(f"[Check] top-n: {TOP_N:,d} most transcribed genes"
              f"{f' (>= {TOP_MIN_LEN:,d} bp)' if TOP_MIN_LEN else ''}")

    # mask runs: (BED or None, label tag); plain (10) and extended (10ext3) masks
    runs = [parse_mask_level(item, args.mask_dir)
            for item in args.mask_level.lower().replace(" ", "").split(",")]
    runs = list(dict.fromkeys(runs))         # drop duplicates, keep order

    peaks = None
    if args.peaks:
        assert os.path.exists(args.peaks), f"--peaks file not found: {args.peaks}"
        peaks, n = load_intervals(args.peaks)
        print(f"[Check] peaks: {args.peaks} ({n:,d} peaks) -> peak-based categories")

    print(f"[Check] BAM: {args.bam}\n[Check] genes: {args.genes}")
    print(f"[Check] mask runs: {[(os.path.basename(r) if r else 'none') + (f' -> {t}' if t else '') for r, t in runs]} | "
          f"formats {FORMATS} | call: {'peaks' if peaks else f'>= {CALL_FOLD:g}x background'}")

    chrom_sizes = read_chrom_sizes(GENOME, NUCLEAR)
    print("[1] Genes")
    genes = load_genes(args.genes, chrom_sizes)
    if TSS_MODE == "janes":
        print("[1b] Experimental TSSs (Jänes et al. 2018)")
        genes = apply_janes_tss(genes, load_janes_tss(args.tss_file), args.tss_missing)
        genes[["chrom", "TSS", "strand", "gene", "TSS_annot", "janes_tss_embryo"]].to_csv(
            f"{OUTDIR}/{SAMPLE}{TSS_TAG}_tss_used.tsv", sep="\t", index=False)
        print(f"    Saved: {OUTDIR}/{SAMPLE}{TSS_TAG}_tss_used.tsv")
    elif TSS_MODE == "groseq":
        print(f"[1b] GRO-seq-optimised TSS and TES (rloop_gene_rank.py): {args.ends_file}")
        genes = apply_optimised_ends(genes, load_optimised_ends(args.ends_file), ENDS_REQUIRE)
        used = f"{OUTDIR}/{SAMPLE}{TSS_TAG}_ends_used.tsv"
        genes[["gene", "chrom", "strand", "TSS_annot", "TSS", "TES_annot", "TES",
               "tss_source", "tes_source", "length"]].to_csv(used, sep="\t", index=False)
        print(f"    Saved: {used}")
    for r, mtag in runs:
        run(r, mtag, args, chrom_sizes, genes, peaks)
    print("\nDone.")
#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
plot_all_genes_expression.py — R-loop signal at the TSS and TES of ALL genes,
split by transcription level (no selection by R-loop signal)

Genes   : optimised genes (<out>.tsv from optimise_genes.py: TSS, TES, gro_reads)
Groups  : GRO-seq sense reads per kb of annotated gene (embryo GRO-seq)
            silent = < 10 reads;  Q1 (lowest) .. Q4 (highest) = quartiles of the rest
Signal  : read midpoints, MAPQ >= 10, mask removed, reads per kb per 10M nuclear reads,
          divided by the library's own genome background (median 1 kb tile)
          -> log2(fold over background); 0 = a typical background region
Window  : TSS / TES +/- 3 kb, 50 bp bins, strand-aware (5' -> 3' left to right)
Outputs : <out>_profile.png/.svg/.tsv  2 x 2 metaplots (rows: untreated, RNase H-treated;
                                       columns: TSS, TES), one line per group
                                       --groups Q4 (or e.g. silent,Q4) draws only those groups;
                                       the plots then get a tag, e.g. <out>_profile_Q4.png,
                                       so the all-groups plot is not overwritten. The .tsv
                                       always holds every group.
          <out>_heatmap.png/.svg       untreated TSS and TES, genes sorted by transcription
                                       (highest at top), each row = mean of 50 genes.
                                       --groups also picks the heatmap genes
                                       (--groups Q4 -> <out>_heatmap_Q4.png = Q4 genes only);
                                       --block N = genes per row (1 = one row per gene;
                                       a non-default N adds _b<N>, e.g. _heatmap_Q4_b1.png)
          <out>_spearman.tsv           per-gene signal (TSS / TES +/- 1 kb) vs transcription
Length  : --min-length N (bp) keeps only genes whose TSS-to-TES length is >= N, e.g. 5000.
          Why: in short genes the +/- 3 kb TSS window also contains the TES (and the TES
          window the TSS), so promoter and termination R-loops overlap and blur the profile.
          Long genes (e.g. otub-2, 15 kb) show the two peaks separately.
          The quartiles (Q1-Q4) are made from ALL genes FIRST, then the length filter is
          applied, so a gene keeps the same group as without the filter (and as in
          export_gene_groups.py). All outputs get a tag, e.g. <out>_min5kb_profile.png,
          so the unfiltered results are not overwritten.
Layout follows Sanz et al. 2016 (Mol Cell), where DRIP signal is shown for genes
binned by nascent transcription.

HOW TO RUN
==========
Step 1. Make the inputs first (once; skip if the files already exist):
          sbatch signal_filter.sh --fold 10 --extend-fold 3   -> rnaseh_artifacts_10x_ext3x.bed (--mask)
          sbatch groseq_process.sh --step all                  -> GRO-seq BAM (SRR639126.bam)
          sbatch optimise_genes.sh                             -> celegans_embryo_genes_opt.tsv (--genes)
Step 2. Update the server copy of the scripts (inside .../analysis_script/newscripts):
          git pull --ff-only
Step 3. Submit the job from the figure4 folder (the wrapper fills in all paths):
          sbatch plot_all_genes_expression.sh                     # all groups: silent, Q1-Q4
          sbatch plot_all_genes_expression.sh --groups Q4         # only the most transcribed quartile
          sbatch plot_all_genes_expression.sh --groups silent,Q4  # any subset, comma-separated
          sbatch plot_all_genes_expression.sh --groups Q4 --block 1  # Q4 heatmap, one row per gene
          sbatch plot_all_genes_expression.sh --min-length 5000      # only genes >= 5 kb
          sbatch plot_all_genes_expression.sh --min-length 5000 --groups Q3,Q4
        Or run Python directly (e.g. for a test):
          python plot_all_genes_expression.py --untreated U.bam --treated T.bam \
              --mask mask.bed --genes genes_opt.tsv --out OUTDIR/prefix --groups Q4
Step 4. Check the log: C.elegans/Error/allgenes_expr_<jobid>.out / .error
          [0] which groups are drawn        [1] genes per group (silent, Q1-Q4)
          [2] reads + background per library [4] groups written to the TSV
          [6] Spearman table                 'Done.' = finished without errors
Step 5. Outputs: analysis_output/allgenes_expression/celegans_embryo_m10ext3_allgenes_*

READING THE PROFILE FIGURE
==========================
  x-axis : distance from the TSS (left column) or TES (right column) in bp, -3 kb to +3 kb,
           linear, 50 bp bins; strand-aware, so left = upstream (5'), right = downstream (3')
  y-axis : log2(mean fold over genome background), linear; shared by all 4 panels.
           0 = a typical background 1 kb tile of THAT library, 1 = 2x background.
           Each row is scaled to its own library, so rows compare SHAPE, not amount.
  shading: 95% confidence interval across genes (mean +/- 1.96 x SEM)
  rows   : top = untreated DRIP, bottom = RNase H-treated (true R-loops should drop)

TO CHANGE SETTINGS
==================
  Window size / bin size  -> FLANK and PBIN below (constants)
  'silent' read cut-off   -> MIN_READS below
  Line colours            -> COLORS below
  Input files / output    -> the paths in plot_all_genes_expression.sh (EDIT HERE section)
"""
import argparse
import warnings
import numpy as np
import pandas as pd
import pysam
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]   # Arial if installed
plt.rcParams["svg.fonttype"] = "none"                                              # editable SVG text
warnings.filterwarnings("ignore", message="Mean of empty slice")
warnings.filterwarnings("ignore", category=RuntimeWarning, message="Degrees of freedom")

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
BIN, FLANK, PBIN = 10, 3000, 50     # signal bin, plot window, plot bin (bp)
MIN_READS = 10                      # fewer GRO-seq reads in the gene = silent
GROUPS = ["silent", "Q1", "Q2", "Q3", "Q4"]
COLORS = {"silent": "#bdbdbd", "Q1": "#c6dbef", "Q2": "#6baed6", "Q3": "#2171b5", "Q4": "#08306b"}


def signal(bam_path, mask, name):
    """Per chromosome: fold over genome background in 10 bp bins; masked bins = NaN."""
    sig, total = {}, 0
    with pysam.AlignmentFile(bam_path) as bam:
        for c in CHROMS:
            nb = bam.get_reference_length(c) // BIN + 1
            mids = [(r.reference_start + r.reference_end) // 2 // BIN for r in bam.fetch(c)
                    if not (r.is_unmapped or r.is_secondary or r.is_duplicate or r.is_qcfail)
                    and r.mapping_quality >= 10]
            cnt = np.bincount(mids, minlength=nb).astype(float)
            for s, e in mask.get(c, []):
                cnt[s // BIN: e // BIN + 1] = np.nan
            total += np.nansum(cnt)
            sig[c] = cnt
    tiles = []
    for c in sig:
        sig[c] *= 1e7 / total * (1000 / BIN)                   # reads per kb per 10M
        t = sig[c][: len(sig[c]) // 100 * 100].reshape(-1, 100)
        tiles.append(np.nanmean(t[np.isfinite(t).mean(1) >= 0.5], axis=1))
    bg = float(np.median(np.concatenate(tiles)))
    for c in sig:
        sig[c] /= bg                                           # fold over background
    print(f"    {name}: {int(total):,d} reads | background {bg:.2f} reads per kb per 10M")
    assert total > 100_000 and bg > 0, f"{name}: too few reads"
    return sig


def matrix(sig, genes, anchor):
    """Genes x 50 bp bins around the anchor (TSS or TES), strand-aware (5' -> 3')."""
    nb, k = 2 * FLANK // PBIN, PBIN // BIN
    M = np.full((len(genes), nb), np.nan)
    for i, g in enumerate(genes.itertuples()):
        x = int(getattr(g, anchor))
        lo, hi = (x - FLANK) // BIN, (x + FLANK) // BIN
        if lo < 0 or hi > len(sig[g.chrom]):
            continue                                           # too close to a chromosome end
        row = np.nanmean(sig[g.chrom][lo:hi].reshape(nb, k), axis=1)
        M[i] = row[::-1] if g.strand == "-" else row
    return M


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--untreated", required=True)
    ap.add_argument("--treated", required=True)
    ap.add_argument("--mask", required=True)
    ap.add_argument("--genes", required=True, help="optimise_genes.py <out>.tsv")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--groups", default="all",
                    help="GRO-seq groups drawn in the metaplots, comma-separated from "
                         "silent,Q1,Q2,Q3,Q4 (case-insensitive), e.g. 'Q4' or 'silent,Q4'; "
                         "default 'all'. Applies to the _profile plots AND the heatmap; "
                         "the _profile.tsv and Spearman table always use every gene.")
    ap.add_argument("--block", type=int, default=50,
                    help="heatmap: genes averaged per row (default 50; 1 = one row per gene)")
    ap.add_argument("--min-length", type=int, default=0,
                    help="keep only genes with TSS-to-TES length >= this many bp (default 0 = all)")
    a = ap.parse_args()
    # --- Validation: length cut-off is not negative
    assert a.min_length >= 0, f"--min-length {a.min_length}: must be >= 0"
    # Output tag for the length filter, e.g. 5000 -> '_min5kb', 2500 -> '_min2.5kb'
    # (added to the prefix, so EVERY output file of a filtered run has its own name)
    if a.min_length > 0:
        a.out = f"{a.out}_min{a.min_length / 1000:g}kb"
        print(f"[0] length filter: genes >= {a.min_length:,d} bp | output prefix {a.out}")
    # --- Validation: at least one gene per heatmap row
    assert a.block >= 1, f"--block {a.block}: must be >= 1 (genes per heatmap row)"

    # ---- --groups: which GRO-seq groups to DRAW in the profile figure -------------------
    # Turns what you typed into two things:
    #   show : list of groups to draw, always in the order silent, Q1, Q2, Q3, Q4
    #   tag  : text added to the figure file name ('' when all groups are drawn)
    # Examples:   --groups all         -> show = all 5 groups,   tag = ''
    #             --groups Q4          -> show = ['Q4'],          tag = '_Q4'
    #             --groups q4,silent   -> show = ['silent','Q4'], tag = '_silent-Q4'
    # To add a new option value, it must be one of the names in GROUPS (top of the script).
    canon = {grp.lower(): grp for grp in GROUPS}                 # 'q4' -> 'Q4' (case-insensitive)
    if a.groups.strip().lower() == "all":
        show = list(GROUPS)
    else:
        # split 'silent, Q4' into ['silent', 'q4'] (spaces removed, lower case)
        asked = [x.strip().lower() for x in a.groups.split(",") if x.strip()]
        # --- Validation: every name is a real group, and at least one was given
        bad = [x for x in asked if x not in canon]
        assert asked and not bad, f"--groups: unknown {bad or a.groups!r}; choose from {GROUPS} or 'all'"
        # walk GROUPS in its fixed order, so 'Q4,silent' and 'silent,Q4' give the same plot
        show = [grp for grp in GROUPS if grp.lower() in asked]
    # tag only when a subset is drawn, so the default output names stay the same as before
    tag = "" if show == GROUPS else "_" + "-".join(show)       # e.g. _Q4 or _silent-Q4
    print(f"[0] groups drawn in the metaplots: {show}" + (f" (file tag {tag})" if tag else ""))

    # [1] genes and transcription groups
    g = pd.read_csv(a.genes, sep="\t")
    need = {"chrom", "strand", "TSS", "TES", "TSS_annot", "TES_annot", "gro_reads"}
    assert need <= set(g.columns), f"missing columns {sorted(need - set(g.columns))}"
    g = g[g.chrom.isin(CHROMS)].reset_index(drop=True)
    g["gro_per_kb"] = g.gro_reads / ((g.TES_annot - g.TSS_annot).abs() / 1000)
    expressed = g.gro_reads >= MIN_READS
    g["group"] = "silent"
    g.loc[expressed, "group"] = pd.qcut(g.loc[expressed, "gro_per_kb"], 4, labels=GROUPS[1:]).astype(str)
    print(f"[1] genes: {len(g):,d}")
    print(g.groupby("group").gro_per_kb.agg(["size", "min", "median", "max"]).reindex(GROUPS).round(1).to_string())
    assert (g.group.value_counts().reindex(GROUPS[1:]) > 0).all(), "a quartile is empty"

    # [1b] length filter (AFTER the quartiles, so each gene keeps its group)
    #      Length = distance between the TSS and TES the profiles are centred on.
    if a.min_length > 0:
        g["length_used"] = (g.TES - g.TSS).abs()
        before = g.group.value_counts().reindex(GROUPS).fillna(0).astype(int)
        g = g[g.length_used >= a.min_length].reset_index(drop=True)
        after = g.group.value_counts().reindex(GROUPS).fillna(0).astype(int)
        # --- Checkpoint: genes kept per group (shows how much each group shrinks)
        print(f"[1b] genes kept with TSS-TES length >= {a.min_length:,d} bp: {len(g):,d}")
        print(pd.DataFrame({"before": before, "kept": after,
                            "kept_%": (100 * after / before.clip(lower=1)).round(1)}).to_string())
        # --- Validation: enough genes left to draw the requested groups (>= 20 each)
        few = [grp for grp in show if after[grp] < 20]
        assert len(few) < len(show), (f"--min-length {a.min_length}: fewer than 20 genes left in "
                                      f"every requested group {show}; use a smaller cut-off")
        if few:
            print(f"    WARNING: < 20 genes in {few} -> not drawn")
        expressed = g.gro_reads >= MIN_READS          # recomputed for the filtered table

    # [2] signal
    print("[2] signal")
    m = pd.read_csv(a.mask, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    mask = {c: list(zip(d.s, d.e)) for c, d in m.groupby("c")}
    libs = {"untreated": signal(a.untreated, mask, "untreated"),
            "RNase H-treated": signal(a.treated, mask, "treated")}

    # [3] matrices (genes x bins) for each library and anchor
    print("[3] matrices")
    # fold over background (NOT log): average first, log2 of the average afterwards,
    # so bins with 0 reads count as 0, not as log2(0) = -infinity
    M = {(lib, anc): matrix(sig, g, anc) for lib, sig in libs.items() for anc in ("TSS", "TES")}
    x = np.arange(-FLANK, FLANK, PBIN) + PBIN / 2
    ticks, labels = [-3000, -1500, 0, 1500, 3000], ["-3 kb", "-1.5 kb", "{}", "+1.5 kb", "+3 kb"]

    # [4] metaplots: rows = library, columns = TSS / TES, one line per group
    print("[4] metaplots")
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5), sharey=True)
    rows = []
    for i, lib in enumerate(libs):
        for j, anc in enumerate(("TSS", "TES")):
            ax = axes[i, j]
            n_drawn = 0                                               # lines drawn in this panel
            for grp in GROUPS:
                X = M[(lib, anc)][(g.group == grp).to_numpy()]
                if len(X) < 20:                                  # too few genes for a stable mean
                    continue
                mean = np.nanmean(X, 0)                               # mean fold per bin
                se = np.nanstd(X, 0) / np.sqrt(np.isfinite(X).sum(0))
                lg = lambda v: np.log2(np.clip(v, 1e-3, None))
                # The mean/CI of EVERY group is computed (for the TSV); only groups chosen
                # with --groups are drawn. To change line width or shading, edit here.
                if grp in show:                                       # --groups: draw only these
                    ax.plot(x, lg(mean), color=COLORS[grp], lw=1.8, label=f"{grp} (n={len(X):,d})")
                    ax.fill_between(x, lg(mean - 1.96 * se), lg(mean + 1.96 * se), color=COLORS[grp],
                                    alpha=0.15, lw=0)
                    n_drawn += 1
                # every group goes to the TSV, drawn or not
                rows.append(pd.DataFrame({"library": lib, "anchor": anc, "group": grp, "x_bp": x,
                                          "mean_fold": mean, "log2_mean_fold": np.log2(mean), "se_fold": se}))
            # --- Validation: each panel shows at least one of the requested groups
            assert n_drawn > 0, (f"{lib} / {anc}: none of {show} has >= 20 genes — "
                                 "nothing to draw")
            ax.axvline(0, color="grey", lw=0.8, ls=":")
            ax.axhline(0, color="#bdbdbd", lw=0.8)
            ax.set_xlim(-FLANK, FLANK)
            ax.set_xticks(ticks)
            ax.set_xticklabels([t.format(anc) for t in labels])
            ax.set_title(f"{lib}, centred on {anc}")
            ax.spines[["top", "right"]].set_visible(False)
            if i == 1:
                ax.set_xlabel(f"Distance from {anc} (bp, strand-aware, {PBIN} bp bins)")
            if j == 0:
                ax.set_ylabel("R-loop signal, log2(fold over genome background)")
    axes[0, 0].legend(frameon=False, fontsize=8, title="GRO-seq level", title_fontsize=8)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_profile{tag}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    prof = pd.concat(rows)
    # --- Validation: the TSV holds every group with >= 20 genes, whatever was drawn
    print(f"    groups in the TSV: {list(prof['group'].unique())}")
    prof.to_csv(f"{a.out}_profile.tsv", sep="\t", index=False)
    print(f"    saved {a.out}_profile{tag}.png/.svg and {a.out}_profile.tsv")

    # [5] heatmaps (untreated): rows sorted by transcription, highest at top; silent at bottom
    #     WHICH genes : the groups chosen with --groups (default all; --groups Q4 = Q4 only)
    #     ROW SIZE    : --block genes averaged per row (default 50; 1 = one row per gene)
    print("[5] heatmaps")
    in_hm = g.group.isin(show).to_numpy()                       # True = gene is in the heatmap
    idx = np.flatnonzero(in_hm)                                 # row numbers of those genes in g
    # sort key = GRO-seq reads per kb; silent genes get -1, so they sort below every expressed gene
    key = g.gro_per_kb.where(expressed, -1).to_numpy()[idx]
    order = idx[np.argsort(-key, kind="stable")]                # highest transcription first
    BLOCK = a.block                                             # genes averaged per heatmap row
    n_rows = len(order) // BLOCK
    # --- Validation: enough genes for at least one row; report what is left out
    assert n_rows >= 1, f"heatmap: only {len(order)} genes in {show}, fewer than --block {BLOCK}"
    print(f"    heatmap genes: {len(order):,d} ({', '.join(show)}) -> {n_rows:,d} rows of {BLOCK} "
          f"gene(s); {len(order) - n_rows * BLOCK} lowest-ranked gene(s) left out to fill whole rows")
    def blocks(X):
        n = len(X) // BLOCK * BLOCK
        return np.log2(np.clip(np.nanmean(X[:n].reshape(-1, BLOCK, X.shape[1]), axis=1), 1e-3, None))
    fig, axes = plt.subplots(1, 2, figsize=(10, 9))
    cmap = plt.get_cmap("Reds").copy()
    cmap.set_bad("#d9d9d9")                                    # masked / no data
    n_expr = int((expressed.to_numpy() & in_hm).sum())          # expressed genes in the heatmap
    draw_line = 0 < n_expr < len(order)          # line only when silent AND expressed genes are shown
    for ax, anc in zip(axes, ("TSS", "TES")):
        H = blocks(M[("untreated", anc)][order])
        im = ax.imshow(H, aspect="auto", cmap=cmap, vmin=0, vmax=2, interpolation="nearest",
                       extent=[-FLANK, FLANK, len(H) * BLOCK, 0])
        ax.axvline(0, color="black", lw=0.6, ls=":")
        if draw_line:
            ax.axhline(n_expr, color="black", lw=0.8)             # expressed above, silent below
        ax.set_xticks(ticks)
        ax.set_xticklabels([t.format(anc) for t in labels])
        ax.set_xlabel(f"Distance from {anc} (bp, strand-aware)")
        ax.set_title(f"Untreated, centred on {anc}")
    who = "Genes" if not tag else f"{'+'.join(show)} genes (n={len(order):,d})"
    per_row = "1 gene per row" if BLOCK == 1 else f"{BLOCK} genes per row"
    axes[0].set_ylabel(f"{who} sorted by GRO-seq level, {per_row}\n(highest at top"
                       + (f"; below line = silent, n={len(order) - n_expr:,d})" if draw_line else ")"))
    fig.colorbar(im, ax=axes, shrink=0.6, label="R-loop signal, log2(fold over genome background)")
    if tag:                         # subset of groups: say which, once, above both panels
        fig.suptitle(f"GRO-seq groups shown: {', '.join(show)}", y=0.95)
    for ext in ("png", "svg"):
        # file name: same tag as the profile (e.g. _Q4), plus _b<N> when --block is not 50
        hm_tag = tag + ("" if BLOCK == 50 else f"_b{BLOCK}")
        fig.savefig(f"{a.out}_heatmap{hm_tag}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"    saved {a.out}_heatmap{hm_tag}.png/.svg")

    # [6] statistics: per gene mean signal in +/- 1 kb vs transcription (expressed genes)
    print("[6] Spearman correlation, signal at TSS / TES +/- 1 kb vs GRO-seq reads per kb (expressed genes)")
    near = np.abs(x) <= 1000
    stats = []
    for lib in libs:
        for anc in ("TSS", "TES"):
            v = np.log2(np.nanmean(M[(lib, anc)][:, near], axis=1) + 0.1)   # per-gene mean fold
            ok = expressed.to_numpy() & np.isfinite(v)
            rho, p = spearmanr(g.gro_per_kb[ok], v[ok])
            stats.append({"library": lib, "anchor": anc, "n_genes": int(ok.sum()), "spearman_rho": rho, "p": p,
                          **{f"median_{grp}": np.nanmedian(v[(g.group == grp).to_numpy()]) for grp in GROUPS}})
    st = pd.DataFrame(stats)
    st.to_csv(f"{a.out}_spearman.tsv", sep="\t", index=False)
    print(st.round(3).to_string(index=False))
    print("Done.")
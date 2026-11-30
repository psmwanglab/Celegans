#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
plot_tss_tes.py — R-loop profiles of TSS-only and TES-only genes

Left panel : tss_only genes, centred on their (optimised) TSS
Right panel: tes_only genes, centred on their (optimised) TES
Lines      : untreated signal of that class, split by transcription level
             (GRO-seq sense reads per kb in the annotated gene, from optimise_genes.py):
               silent = < 10 reads; low / medium / high = tertiles of the other genes
             (tertile cut-offs are computed over ALL genes, then applied to each class)
Signal     : read midpoints, MAPQ >= 10, mask removed, reads per kb per 10M nuclear reads,
             divided by the library's own genome background (median 1 kb tile)
             -> y = log2(fold over background); 0 = a typical background region
Window     : +/- 3 kb, 50 bp bins, strand-aware (5' -> 3' left to right)
Input      : <label>_genes_all.tsv from rloop_gene_rank.py (TSS, TES, tss_tes_class)
Output     : two figures, each as .png + .svg + .tsv (plotted numbers)
               <out>                 one line per panel (all TSS-only / TES-only genes)
               <out>_by_expression   the same genes split by GRO-seq level
               <out>_heatmap         one row per gene, sorted by where its signal peaks
                                     (top = peak furthest upstream); grey = masked
"""
import argparse
import warnings
import numpy as np
import pandas as pd
import pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]   # Arial if installed
plt.rcParams["svg.fonttype"] = "none"                                              # editable SVG text
warnings.filterwarnings("ignore", message="Mean of empty slice")                   # fully masked bins -> NaN
warnings.filterwarnings("ignore", category=RuntimeWarning, message="Degrees of freedom")

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
BIN = 10            # bp per signal bin
FLANK = 3000        # plot +/- 3 kb
PBIN = 50           # bp per plotted bin
MIN_READS = 10      # fewer GRO-seq reads in the gene = silent (same as optimise_genes.py)
GROUPS = ["silent", "low", "medium", "high"]
COLORS = {"silent": "#bdbdbd", "low": "#9ecae1", "medium": "#3182bd", "high": "#08306b"}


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
        row = sig[g.chrom][lo:hi].reshape(nb, k)
        row = np.nanmean(row, axis=1)
        M[i] = row[::-1] if g.strand == "-" else row           # 5' -> 3'
    return M


def profile(sig, genes, anchor):
    """Mean and 95% CI per 50 bp bin around the anchor."""
    M = matrix(sig, genes, anchor)
    with np.errstate(all="ignore"):
        mean = np.nanmean(M, 0)
        se = np.nanstd(M, 0) / np.sqrt(np.isfinite(M).sum(0))
    return mean, mean - 1.96 * se, mean + 1.96 * se


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--untreated", required=True)
    ap.add_argument("--mask", required=True)
    ap.add_argument("--genes", required=True, help="rloop_gene_rank.py <label>_genes_all.tsv")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    g = pd.read_csv(a.genes, sep="\t")
    need = {"chrom", "strand", "TSS", "TES", "TSS_annot", "TES_annot", "gro_reads", "tss_tes_class"}
    assert need <= set(g.columns), f"need rloop_gene_rank .tsv; missing {sorted(need - set(g.columns))}"
    g = g[g.chrom.isin(CHROMS)].copy()

    # expression groups: GRO-seq reads per kb of annotated gene; tertiles over all expressed genes
    g["gro_per_kb"] = g.gro_reads / ((g.TES_annot - g.TSS_annot).abs() / 1000)
    expressed = g.gro_reads >= MIN_READS
    cuts = g.loc[expressed, "gro_per_kb"].quantile([1 / 3, 2 / 3]).to_numpy()
    g["expr"] = "silent"
    g.loc[expressed, "expr"] = pd.cut(g.loc[expressed, "gro_per_kb"], [-np.inf, cuts[0], cuts[1], np.inf],
                                      labels=["low", "medium", "high"]).astype(str)
    print(f"[1b] expression groups (GRO-seq reads per kb): silent < {MIN_READS} reads; "
          f"low < {cuts[0]:.1f} <= medium < {cuts[1]:.1f} <= high")
    print(pd.crosstab(g.tss_tes_class, g.expr).reindex(columns=GROUPS, fill_value=0).to_string())
    n = g.tss_tes_class.value_counts()
    print(f"[1] genes: {len(g):,d} | tss_only {n.get('tss_only', 0):,d} | tes_only {n.get('tes_only', 0):,d}")
    assert n.get("tss_only", 0) > 0 and n.get("tes_only", 0) > 0, "no tss_only or tes_only genes"

    print("[2] signal")
    m = pd.read_csv(a.mask, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    mask = {c: list(zip(d.s, d.e)) for c, d in m.groupby("c")}
    U = signal(a.untreated, mask, "untreated")

    def figure(split, out):
        """split = False: one line per panel; True: one line per GRO-seq level."""
        x = np.arange(-FLANK, FLANK, PBIN) + PBIN / 2
        lg = lambda v: np.log2(np.clip(v, 1e-3, None))
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
        rows = []
        for ax, cls, anchor, col in [(axes[0], "tss_only", "TSS", "#1a9850"),
                                     (axes[1], "tes_only", "TES", "#4575b4")]:
            sel = g[g.tss_tes_class == cls]
            lines = ([(f"{grp} (n={(sel.expr == grp).sum():,d})", sel[sel.expr == grp], COLORS[grp])
                      for grp in GROUPS] if split else
                     [(f"{cls} (n={len(sel):,d})", sel, col)])
            for lab, genes, c in lines:
                if len(genes) < 20:                              # too few genes for a stable mean
                    print(f"    {cls} | {lab}: fewer than 20 genes, not plotted")
                    continue
                mean, lo, hi = profile(U, genes, anchor)
                ax.plot(x, lg(mean), color=c, lw=1.8, label=lab)
                ax.fill_between(x, lg(lo), lg(hi), color=c, alpha=0.15, lw=0)
                rows.append(pd.DataFrame({"panel": cls, "line": lab, "x_bp": x, "mean_fold": mean,
                                          "ci_low": lo, "ci_high": hi}))
                print(f"    {cls} | {lab}: fold at {anchor} = {mean[len(x) // 2]:.2f}")
            ax.axvline(0, color="grey", lw=0.8, ls=":")
            ax.axhline(0, color="#bdbdbd", lw=0.8)
            ax.set_xlim(-FLANK, FLANK)
            ax.set_xticks([-3000, -1500, 0, 1500, 3000])
            ax.set_xticklabels(["-3 kb", "-1.5 kb", anchor, "+1.5 kb", "+3 kb"])
            ax.set_xlabel(f"Distance from {anchor} (bp, strand-aware, {PBIN} bp bins)")
            ax.set_title(f"{anchor}-only R-loop genes, centred on {anchor}")
            ax.legend(frameon=False, fontsize=8, title="GRO-seq level" if split else None, title_fontsize=8)
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].set_ylabel("R-loop signal, log2(fold over genome background)")
        fig.tight_layout()
        for ext in ("png", "svg"):
            fig.savefig(f"{out}.{ext}", dpi=300, bbox_inches="tight")
        plt.close(fig)
        pd.concat(rows).to_csv(f"{out}.tsv", sep="\t", index=False)
        print(f"    saved {out}.png, .svg, .tsv")

    def heatmap(out):
        """One row per gene; rows sorted by the position of the (smoothed) maximum."""
        fig, axes = plt.subplots(1, 2, figsize=(10, 8))
        cmap = plt.get_cmap("Reds").copy()
        cmap.set_bad("#d9d9d9")                                   # masked / missing bins
        for ax, cls, anchor in [(axes[0], "tss_only", "TSS"), (axes[1], "tes_only", "TES")]:
            M = np.log2(np.clip(matrix(U, g[g.tss_tes_class == cls], anchor), 1e-3, None))
            M = M[np.isfinite(M).mean(1) > 0.5]                   # drop genes with mostly no data
            sm = np.apply_along_axis(lambda r: np.convolve(np.nan_to_num(r, nan=-10), np.ones(5) / 5,
                                                           mode="same"), 1, M)
            peak = (np.argmax(sm, axis=1) + 0.5) * PBIN - FLANK  # peak position (bp) per gene
            M = M[np.argsort(peak)]
            im = ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=3, interpolation="nearest",
                           extent=[-FLANK, FLANK, len(M), 0])
            ax.axvline(0, color="black", lw=0.6, ls=":")
            ax.set_xticks([-3000, -1500, 0, 1500, 3000])
            ax.set_xticklabels(["-3 kb", "-1.5 kb", anchor, "+1.5 kb", "+3 kb"])
            ax.set_xlabel(f"Distance from {anchor} (bp, strand-aware, {PBIN} bp bins)")
            ax.set_ylabel(f"{cls} genes (n={len(M):,d}), sorted by peak position")
            ax.set_title(f"{anchor}-only R-loop genes")
            q = np.percentile(peak, [25, 50, 75])
            print(f"    {cls}: peak position (bp from {anchor}) median {q[1]:+.0f}, "
                  f"IQR {q[0]:+.0f} to {q[2]:+.0f}; upstream of {anchor}: {100 * (peak < 0).mean():.0f}%")
        fig.colorbar(im, ax=axes, shrink=0.6, label="R-loop signal, log2(fold over genome background)")
        for ext in ("png", "svg"):
            fig.savefig(f"{out}.{ext}", dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"    saved {out}.png, .svg")

    print("[3] figure 1: all TSS-only / TES-only genes")
    figure(False, a.out)
    print("[4] figure 2: split by GRO-seq level")
    figure(True, f"{a.out}_by_expression")
    print("[5] figure 3: heatmap")
    heatmap(f"{a.out}_heatmap")
    print("Done.")
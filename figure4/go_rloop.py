#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
go_rloop.py — Gene Ontology (GO) and KEGG enrichment of R-loop genes (g:Profiler)
==================================================================================
Purpose : Which biological processes, functions, cell compartments and pathways are
          over-represented among the R-loop genes from rloop_gene_peaks.py?

Method  : 1. Gene sets from <out>_genes_all.tsv (column tss_tes_class):
               tss_only, tes_only, tss_tes_both, and all_rloop (= the three together).
          2. Background = every gene in that file (all genes, as chosen).
             NOTE: R-loop genes are mostly highly transcribed, so with an all-genes
             background some terms will reflect "highly expressed genes" rather than
             R-loops as such. To check, run again with --background expressed
             (genes with GRO-seq reads >= 10).
          3. g:Profiler (Kolberg et al. 2023, Nucleic Acids Res) tests each set against
             the background with a one-sided hypergeometric (Fisher) test per term, in
             GO:BP (biological process), GO:MF (molecular function), GO:CC (cellular
             component) and KEGG pathways. P-values are corrected per source with
             Benjamini-Hochberg false discovery rate (FDR); terms with FDR < 0.05 are kept.
          Needs internet (g:Profiler web service): run on the login node — it is light.

Inputs  : --genes  <out>_genes_all.tsv from rloop_gene_peaks.py (gene, tss_tes_class, gro_reads)
Outputs : <out>_<set>.tsv   significant terms per gene set (source, term, FDR, overlap, genes)
          <out>_all.tsv     all sets together
          <out>_dotplot.png / .svg   top terms per set (Arial)
          <out>_unmapped.txt  gene names g:Profiler did not recognise
Deps    : python3, pandas, numpy, matplotlib, gprofiler-official (pip install --user gprofiler-official)
Example : python3 go_rloop.py --genes X_genes_all.tsv --out X_GO
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gprofiler import GProfiler

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]   # Arial if installed
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42

ORGANISM = "celegans"
SOURCES = ["GO:BP", "GO:MF", "GO:CC", "KEGG"]
FDR = 0.05
CLASSES = ["tss_only", "tes_only", "tss_tes_both"]
MIN_READS = 10                 # GRO-seq: expressed = >= 10 reads (same as rloop_gene_peaks.py)
TOP_N = 10                     # terms per gene set in the dot plot
SOURCE_COLORS = {"GO:BP": "#1b9e77", "GO:MF": "#d95f02", "GO:CC": "#7570b3", "KEGG": "#e7298a"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True, help="_genes_all.tsv from rloop_gene_peaks.py")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--background", choices=["all", "expressed"], default="all",
                    help="all = every gene in the file (default); expressed = GRO-seq reads >= 10")
    a = ap.parse_args()

    # [1] gene sets and background
    g = pd.read_csv(a.genes, sep="\t")
    print(f"[1] {a.genes}: {g.shape[0]:,d} rows x {g.shape[1]} columns")
    # --- Validation: needed columns, no duplicate or empty gene names
    need = {"gene", "tss_tes_class", "gro_reads"}
    assert need <= set(g.columns), f"missing columns {need - set(g.columns)} — use rloop_gene_peaks.py output"
    assert g.gene.notna().all() and not g.gene.duplicated().any(), "empty or duplicated gene names"
    print(g[["gene", "tss_tes_class", "gro_reads"]].head(3).to_string(index=False))

    background = g if a.background == "all" else g[g.gro_reads >= MIN_READS]
    sets = {c: background.loc[background.tss_tes_class == c, "gene"].tolist() for c in CLASSES}
    sets["all_rloop"] = [x for c in CLASSES for x in sets[c]]
    bg = background.gene.tolist()
    print(f"    background ({a.background}): {len(bg):,d} genes")
    for k, v in sets.items():
        print(f"    {k}: {len(v):,d} genes ({len(v) / len(bg):.1%} of background)")
    assert all(len(v) > 0 for v in sets.values()), "a gene set is empty"

    gp = GProfiler(return_dataframe=True, user_agent="go_rloop.py")

    # [2] how many names does g:Profiler recognise? (names like otub-2 or R119.3)
    conv = gp.convert(organism=ORGANISM, query=bg, target_namespace="ENSG")
    unmapped = sorted(set(conv.loc[conv.converted.isin(["None", "N/A", None]), "incoming"]))
    print(f"[2] background names recognised: {len(bg) - len(unmapped):,d} / {len(bg):,d} "
          f"({1 - len(unmapped) / len(bg):.1%})")
    pd.Series(unmapped, dtype=str).to_csv(f"{a.out}_unmapped.txt", index=False, header=False)
    if len(unmapped) > 0.1 * len(bg):
        print("    WARNING: > 10% of gene names not recognised — check the name style in the gene file")

    # [3] enrichment, all sets in one request
    print(f"[3] g:Profiler {SOURCES}, Benjamini-Hochberg FDR < {FDR}, custom background")
    res = gp.profile(organism=ORGANISM, query=sets, sources=SOURCES, user_threshold=FDR,
                     significance_threshold_method="fdr", background=bg, domain_scope="custom",
                     no_evidences=False)
    if res.empty:
        print("    no significant terms in any set")
        res = pd.DataFrame(columns=["query", "source", "native", "name", "p_value", "term_size",
                                    "query_size", "intersection_size", "intersections"])
    res = res.rename(columns={"query": "gene_set", "native": "term_id", "name": "term",
                              "p_value": "fdr"})
    # fold enrichment = (overlap / set size) / (term size / background size)
    res["fold_enrichment"] = (res.intersection_size / res.query_size) / (
        res.term_size / res.effective_domain_size) if len(res) else []
    if "intersections" in res:
        res["genes"] = res.intersections.apply(lambda x: ",".join(x) if isinstance(x, list) else "")
    cols = ["gene_set", "source", "term_id", "term", "fdr", "fold_enrichment", "intersection_size",
            "query_size", "term_size", "effective_domain_size", "genes"]
    res = res[[c for c in cols if c in res.columns]].sort_values(["gene_set", "fdr"])
    # --- Validation: FDR in 0-1, overlap never larger than set or term
    assert res.fdr.between(0, 1).all(), "FDR outside 0-1"
    assert (res.intersection_size <= res.query_size).all() and (res.intersection_size <= res.term_size).all()
    res.to_csv(f"{a.out}_all.tsv", sep="\t", index=False)
    for k in sets:
        sub = res[res.gene_set == k]
        sub.to_csv(f"{a.out}_{k}.tsv", sep="\t", index=False)
        counts = sub.source.value_counts().reindex(SOURCES).fillna(0).astype(int)
        print(f"    {k}: {len(sub)} terms | " + ", ".join(f"{s} {n}" for s, n in counts.items()))
        print(sub.head(5)[["source", "term", "fdr", "fold_enrichment"]].to_string(index=False)
              if len(sub) else "      (none)")

    # [4] dot plot: top terms per gene set
    shown = [k for k in sets if (res.gene_set == k).any()]
    if not shown:
        print("[4] nothing significant to plot")
        return
    fig, axes = plt.subplots(len(shown), 1, figsize=(7.5, 2.2 + 0.32 * TOP_N * len(shown)), squeeze=False)
    for ax, k in zip(axes[:, 0], shown):
        top = res[res.gene_set == k].nsmallest(TOP_N, "fdr").iloc[::-1]      # best at the top
        y = np.arange(len(top))
        ax.scatter(-np.log10(top.fdr.clip(lower=1e-300)), y, s=20 + 4 * top.intersection_size.clip(upper=100),
                   c=[SOURCE_COLORS.get(s, "grey") for s in top.source], edgecolor="black", lw=0.4)
        ax.set_yticks(y)
        ax.set_yticklabels([t if len(t) <= 55 else t[:52] + "..." for t in top.term], fontsize=8)
        ax.axvline(-np.log10(FDR), color="grey", lw=0.8, ls=":")
        ax.set_title(f"{k} (n = {len(sets[k]):,d} genes)", fontsize=10, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1, 0].set_xlabel("-log10(FDR), linear scale (dotted line = FDR 0.05)")
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=s) for s, c in SOURCE_COLORS.items()]
    axes[0, 0].legend(handles=handles, fontsize=7, frameon=False, loc="lower right",
                      title="source (dot size = genes in term)", title_fontsize=7)
    fig.suptitle(f"GO / KEGG enrichment of R-loop genes (background: {a.background} genes)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.985))          # leave room for the title
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}_dotplot.{ext}", dpi=300, bbox_inches="tight")
    print(f"[4] saved {a.out}_dotplot.png/.svg and tables {a.out}_<set>.tsv")


if __name__ == "__main__":
    main()

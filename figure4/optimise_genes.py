#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
optimise_genes.py — gene locations with experimental TSS and GRO-seq TES (C. elegans)

For each gene in the annotated gene BED (chrI-V/X; 21ur- and mir- loci removed):
  TSS = 1. Jänes et al. 2018 (eLife 7:e37344) coding-promoter TSS (short-cap RNA;
           promoters active in any stage preferred)                   -> tss_source janes
        2. else: GRO-seq — walk upstream from the annotated 5' end while
           sense GRO-seq signal stays >= 20% of the gene-body level   -> groseq
           (if the walk runs into the previous same-strand gene, the gene is
           probably a downstream operon gene: annotated end kept)     -> annot_operon
        3. else: annotated 5' end                                     -> annot
  TES = GRO-seq — walk downstream from the annotated 3' end the same way -> groseq
        else annotated 3' end                                          -> annot
GRO-seq signal = 5' ends of reads (engaged Pol II), sense strand only.

Usage:
  python optimise_genes.py --genes ce11genes.sorted.bed --janes elife-37344-fig2-data1-v2.txt \
         --groseq SRR639126.bam --out celegans_embryo_genes_opt
Outputs: <out>.tsv (all columns) and <out>.bed (BED6, optimised start/end)
"""
import argparse
import numpy as np
import pandas as pd
import pysam

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
STEP = 100          # walk in 100 bp bins
MAX_EXT = 3000      # an end may move at most 3 kb
GAP = 100           # stop 100 bp before a neighbouring gene on the same strand
FRAC = 0.2          # keep walking while signal >= 20% of the gene-body density
MIN_READS = 10      # fewer sense GRO-seq reads in the gene -> no GRO-seq call
JANES_MAX = 20000   # a Jänes TSS must be within 20 kb of the annotated 5' end


# ---------------------------------------------------------------------------
# 1. Annotated genes
# ---------------------------------------------------------------------------
def load_genes(path):
    g = pd.read_csv(path, sep="\t", header=None, usecols=range(6),
                    names=["chrom", "start", "end", "gene", "score", "strand"])
    n0 = len(g)
    g = g[g.chrom.isin(CHROMS) & g.strand.isin(["+", "-"])]          # no chrM / contigs
    g = g[~g.gene.str.match(r"^(21ur|mir)-")]                         # no 21U-RNA or microRNA loci
    g = g.assign(length=g.end - g.start).sort_values("length", ascending=False)
    g = g.drop_duplicates("gene").sort_values(["chrom", "start"]).reset_index(drop=True)
    g["TSS_annot"] = np.where(g.strand == "+", g.start, g.end)
    g["TES_annot"] = np.where(g.strand == "+", g.end, g.start)
    print(f"[1] genes: {n0:,d} BED lines -> {len(g):,d} genes (chrI-V/X, no 21ur-/mir-, one per name)")
    assert len(g) > 0 and (g.end > g.start).all()
    assert not g.gene.str.match(r"^(21ur|mir)-").any(), "21ur-/mir- genes still present"
    return g


# ---------------------------------------------------------------------------
# 2. Jänes TSS (one per gene)
# ---------------------------------------------------------------------------
def janes_tss(g, path):
    d = pd.read_csv(path, sep="\t", low_memory=False)
    rows = []
    for s, strand in (("fwd", "+"), ("rev", "-")):
        m = d[f"annot_{s}"] == "coding_promoter"
        # active = transcription elongates from this promoter in ANY sample
        # (long cap RNA-seq 'jump' or 'incr' test passed in any stage / ageing time point)
        tests = [c for c in d.columns if c.startswith("lcap_") and c.endswith(
                 (f"_{s}_passed_jump", f"_{s}_passed_incr"))]
        assert tests, f"no lcap_*_{s}_passed_jump/incr columns in {path}"
        active = d[tests].fillna(False).astype(bool).any(axis=1)
        for name_col in (f"promoter_locus_id_{s}", f"promoter_gene_id_{s}"):  # match either name
            rows.append(pd.DataFrame({"gene": d.loc[m, name_col], "chrom": d.loc[m, "chrom_ce11"],
                                      "strand": strand, "jtss": d.loc[m, f"tss_{s}_ce11"],
                                      "active": active[m]}))
    j = pd.concat(rows).dropna(subset=["gene", "jtss"])
    j = j.merge(g[["gene", "chrom", "strand", "TSS_annot"]], on=["gene", "chrom", "strand"])
    j["dist"] = (j.jtss - j.TSS_annot).abs()
    j = j[j.dist <= JANES_MAX]
    # several promoters per gene: active (any stage) first, then closest to the annotated 5' end
    j = j.sort_values(["gene", "active", "dist"], ascending=[True, False, True]).drop_duplicates("gene")
    print(f"[2] Jänes TSS found for {len(j):,d} / {len(g):,d} genes "
          f"({int(j.active.sum()):,d} with a promoter active in at least one stage)")
    return j.set_index("gene")["jtss"].astype(int)


# ---------------------------------------------------------------------------
# 3. GRO-seq walk
# ---------------------------------------------------------------------------
def gro_cumsum(bams, chrom, L, flip):
    """Cumulative counts of GRO-seq read 5' ends per strand: cs[x] = reads in [0, x)."""
    pos = {"+": [], "-": []}
    for b in bams:
        with pysam.AlignmentFile(b) as f:
            for r in f.fetch(chrom):
                if r.is_unmapped or r.is_secondary or r.mapping_quality < 10:
                    continue
                st = "-" if r.is_reverse else "+"
                if flip:
                    st = "+" if st == "-" else "-"
                pos[st].append(r.reference_end - 1 if r.is_reverse else r.reference_start)
    return {st: np.concatenate([[0], np.cumsum(np.bincount(np.array(p, dtype=int), minlength=L))])
            for st, p in pos.items()}


def reads(cs, a, b):
    a, b = max(a, 0), min(b, len(cs) - 1)
    return int(cs[b] - cs[a]) if b > a else 0


def walk(cs, pos, d, limit, thr):
    """Move pos by STEP in direction d (-1 left, +1 right) while the 3-bin mean
    around the next bin is >= thr. Never past limit. Returns the new position."""
    while True:
        nxt = pos + d * STEP
        if (d < 0 and nxt < limit) or (d > 0 and nxt > limit):
            return pos
        lo, hi = sorted((pos, nxt))
        if reads(cs, lo - STEP, hi + STEP) / (3 * STEP) < thr:
            return pos
        pos = nxt


def strand_check(bams, g):
    """GRO-seq reads should be sense to genes; True = library reverse-stranded."""
    sense = anti = 0
    with pysam.AlignmentFile(bams[0]) as f:
        for r in g[g.chrom == "chrI"].head(2000).itertuples():
            for a in f.fetch(r.chrom, r.start, r.end):
                same = ("-" if a.is_reverse else "+") == r.strand
                sense += same; anti += not same
    frac = sense / max(sense + anti, 1)
    print(f"[3] GRO-seq strand check: {100 * frac:.0f}% sense -> "
          f"{'reverse-stranded, flipped' if frac < 0.5 else 'forward'}")
    assert sense + anti > 0, "no GRO-seq reads in chrI genes"
    return frac < 0.5


def groseq_ends(g, bams):
    flip = strand_check(bams, g)
    out = {k: np.full(len(g), np.nan) for k in ("tss", "tes", "reads")}
    operon = np.zeros(len(g), bool)
    for c in CHROMS:
        idx = np.flatnonzero(g.chrom.to_numpy() == c)
        with pysam.AlignmentFile(bams[0]) as f:
            L = f.get_reference_length(c)
        cs = gro_cumsum(bams, c, L, flip)
        sub = g.iloc[idx]
        ends = {st: sub.end[sub.strand == st].to_numpy() for st in "+-"}
        starts = {st: sub.start[sub.strand == st].to_numpy() for st in "+-"}
        for k, r in zip(idx, sub.itertuples()):
            s = cs[r.strand]
            n = reads(s, r.start, r.end)
            out["reads"][k] = n
            if n < MIN_READS:
                continue                                   # silent: keep annotation
            thr = FRAC * n / (r.end - r.start)
            # nearest same-strand neighbours on each side (NaN if none)
            e = ends[r.strand][ends[r.strand] <= r.start]
            b = starts[r.strand][starts[r.strand] >= r.end]
            left_nb = e.max() if len(e) else np.nan
            right_nb = b.min() if len(b) else np.nan
            left = max(r.start - MAX_EXT, 0, (left_nb + GAP) if pd.notna(left_nb) else 0)
            right = min(r.end + MAX_EXT, L, (right_nb - GAP) if pd.notna(right_nb) else L)
            new_left = walk(s, r.start, -1, left, thr)
            new_right = walk(s, r.end, +1, right, thr)
            # 5' end hit the neighbouring gene -> read-through from it (operon-like)
            if r.strand == "+":
                hit_nb = pd.notna(left_nb) and new_left - STEP < left_nb + GAP
                out["tss"][k], out["tes"][k] = (np.nan if hit_nb else new_left), new_right
            else:
                hit_nb = pd.notna(right_nb) and new_right + STEP > right_nb - GAP
                out["tss"][k], out["tes"][k] = (np.nan if hit_nb else new_right), new_left
            operon[k] = hit_nb
        print(f"    {c}: done ({len(idx):,d} genes)")
    return out, operon


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True, help="annotated gene BED6")
    ap.add_argument("--janes", required=True, help="Jänes 2018 Figure 2-source data 1")
    ap.add_argument("--groseq", nargs="+", required=True, help="GRO-seq BAM(s)")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    g = load_genes(a.genes)
    jt = janes_tss(g, a.janes)
    gro, operon = groseq_ends(g, a.groseq)

    # ---- choose the ends
    j = g.gene.map(jt).to_numpy(dtype=float)
    g["TSS"] = np.where(~np.isnan(j), j, np.where(~np.isnan(gro["tss"]), gro["tss"], g.TSS_annot)).astype(int)
    g["tss_source"] = np.where(~np.isnan(j), "janes", np.where(~np.isnan(gro["tss"]), "groseq",
                                                                np.where(operon, "annot_operon", "annot")))
    g["TES"] = np.where(~np.isnan(gro["tes"]), gro["tes"], g.TES_annot).astype(int)
    g["tes_source"] = np.where(~np.isnan(gro["tes"]), "groseq", "annot")
    g["gro_reads"] = gro["reads"].astype(int)

    # TES must stay 3' of the TSS (a far-upstream Jänes TSS cannot cause this, a
    # Jänes TSS inside the gene can): otherwise keep the annotated TES
    bad = np.where(g.strand == "+", g.TES <= g.TSS, g.TES >= g.TSS)
    g.loc[bad, "TES"] = g.loc[bad, "TES_annot"]
    g.loc[bad, "tes_source"] = "annot"
    bad = np.where(g.strand == "+", g.TES <= g.TSS, g.TES >= g.TSS)
    print(f"[4] dropped {int(bad.sum()):,d} genes whose TSS lies past the 3' end")
    g = g[~bad].copy()

    g["start"] = np.minimum(g.TSS, g.TES)
    g["end"] = np.maximum(g.TSS, g.TES)
    g["tss_shift_bp"] = np.where(g.strand == "+", g.TSS_annot - g.TSS, g.TSS - g.TSS_annot)  # + = upstream
    g["tes_shift_bp"] = np.where(g.strand == "+", g.TES - g.TES_annot, g.TES_annot - g.TES)  # + = downstream

    # ---- checks
    assert (g.end > g.start).all()
    print("[4] TSS sources: " + ", ".join(f"{k} {v:,d}" for k, v in g.tss_source.value_counts().items()))
    print("    TES sources: " + ", ".join(f"{k} {v:,d}" for k, v in g.tes_source.value_counts().items()))
    for col, src in (("tss_shift_bp", "janes"), ("tss_shift_bp", "groseq"), ("tes_shift_bp", "groseq")):
        v = g.loc[g[col.split("_")[0] + "_source"] == src, col]
        if len(v):
            print(f"    {col} ({src}): median {v.median():,.0f} bp, IQR {v.quantile(.25):,.0f} "
                  f"to {v.quantile(.75):,.0f} bp")

    # ---- outputs
    cols = ["chrom", "start", "end", "gene", "strand", "TSS", "TES", "TSS_annot", "TES_annot",
            "tss_source", "tes_source", "tss_shift_bp", "tes_shift_bp", "gro_reads"]
    g[cols].to_csv(f"{a.out}.tsv", sep="\t", index=False)
    g.assign(score=0)[["chrom", "start", "end", "gene", "score", "strand"]].sort_values(
        ["chrom", "start"]).to_csv(f"{a.out}.bed", sep="\t", index=False, header=False)
    print(f"[5] saved {a.out}.tsv and {a.out}.bed ({len(g):,d} genes)")

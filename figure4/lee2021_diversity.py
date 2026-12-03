#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
lee2021_diversity.py — published C. elegans diversity (Lee et al. 2021) -> bedGraphs
=====================================================================================
Purpose : Lee et al. 2021 (Nat Ecol Evol 5:794) calculated Watterson's theta, pi and
          Tajima's D in 1 kb windows from 328 wild isotypes (scikit-allel, biallelic SNVs;
          their Extended Data Fig. 2). Their table is in their GitHub repo
          (AndersenLab/ce-328pop-div, Processed_Data/Ce_Genome-wide_Neutrality_stats.Rda).
          This script turns it into ce11-style bedGraphs that snp_density.py and UCSC can use.

What it does:
  1. Reads the table neutrality_df (CHROM startWindow endWindow statistic value).
     .Rda is R's own format -> read with pyreadr (Python). A .tsv export also works.
  2. Fixes the format: 'I' -> 'chrI'; their windows start at 1 (1-based, 1-1000), BED /
     bedGraph start at 0 -> start - 1 (so 1-1000 becomes 0-1000).
  3. Writes one bedGraph per statistic:
       theta and pi: value is PER BP in their table (e.g. pi 0.0009 = 0.9 differences per
         kb). snp_density.py adds window values and divides by bp, so we store the
         window TOTAL = value x window length (bp). For a 1 kb window that is also the
         value per kb. snp_density.py --per 1000 then gives "per kb" again.
       Tajima's D: not additive (it is a ratio), stored as is, for the browser only;
         windows without a value (too few SNPs) are left out.

Inputs  : --rda    Ce_Genome-wide_Neutrality_stats.Rda (or a .tsv with the same columns)
Outputs : <out>_theta_1kb.bedgraph, <out>_pi_1kb.bedgraph, <out>_tajimaD_1kb.bedgraph
Deps    : python3, pandas, numpy, pyreadr (only for .Rda)
Example : python lee2021_diversity.py --rda Ce_Genome-wide_Neutrality_stats.Rda --out OUT/Lee2021
"""
import argparse

import numpy as np
import pandas as pd

CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
# their statistic name -> our file tag; 'total' = store value x window bp (additive measures)
STATS = {"theta_Watterson": ("theta", True), "Pi": ("pi", True), "Tajima.D": ("tajimaD", False)}


def read_table(path):
    """Read neutrality_df from .Rda (R format, via pyreadr) or from a .tsv export."""
    if path.endswith((".Rda", ".rda", ".RData", ".rdata")):
        import pyreadr                                   # only needed for .Rda
        objects = pyreadr.read_r(path)                   # dict: {R object name: DataFrame}
        print(f"    objects in the file: {list(objects)}")
        assert "neutrality_df" in objects, "no 'neutrality_df' in the file — wrong .Rda?"
        return objects["neutrality_df"]
    return pd.read_csv(path, sep="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rda", required=True, help="Ce_Genome-wide_Neutrality_stats.Rda (or .tsv)")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    # [1] read
    d = read_table(a.rda)
    print(f"[1] {a.rda}: {d.shape[0]:,d} rows x {d.shape[1]} columns")
    print(d.head(3).to_string(index=False))
    # --- Validation: columns and statistics as expected
    need = {"CHROM", "startWindow", "endWindow", "statistic", "value"}
    assert need <= set(d.columns), f"missing columns {need - set(d.columns)}"
    print(f"    statistics: {d.statistic.value_counts().to_dict()}")
    assert set(STATS) <= set(d.statistic), f"missing statistics {set(STATS) - set(d.statistic)}"

    # [2] format: chr names, 0-based start
    d["chrom"] = np.where(d.CHROM.astype(str).str.startswith("chr"), d.CHROM.astype(str), "chr" + d.CHROM.astype(str))
    d = d[d.chrom.isin(CHROMS)].copy()
    d["start"] = d.startWindow.astype(int) - 1          # 1-based -> 0-based
    d["end"] = d.endWindow.astype(int)
    # --- Validation: coordinates
    bad = (d.start < 0) | (d.end <= d.start)
    print(f"[2] chromosomes {sorted(d.chrom.unique())} | windows with bad coordinates: {int(bad.sum())}")
    assert not bad.any(), "start < 0 or end <= start after conversion"
    width = (d.end - d.start)
    print(f"    window sizes (bp): {width.value_counts().head(3).to_dict()}  (expected mostly 1000)")

    # [3] one bedGraph per statistic
    for stat, (tag, total) in STATS.items():
        s = d[d.statistic == stat].dropna(subset=["value"]).sort_values(["chrom", "start"])
        n_missing = int((d.statistic == stat).sum() - len(s))
        val = s.value * (s.end - s.start) if total else s.value
        # --- Validation: ranges (diversity per bp is 0-1; Tajima's D roughly -3..+6)
        if total:
            assert s.value.between(0, 1).all(), f"{stat} per bp outside 0-1"
        print(f"[3] {stat}: {len(s):,d} windows (no value: {n_missing:,d}) | per-window value "
              f"median {val.median():.3g}, max {val.max():.3g}"
              + (" (= per kb for 1 kb windows)" if total else ""))
        path = f"{a.out}_{tag}_1kb.bedgraph"
        with open(path, "w") as fh:
            fh.write(f'track type=bedGraph name="Lee2021_{tag}" description="Lee et al. 2021, '
                     f'{stat}, 1 kb windows{", per kb" if total else ""}"\n')
            pd.DataFrame({"c": s.chrom, "s": s.start, "e": s.end, "v": val.round(6)}).to_csv(
                fh, sep="\t", header=False, index=False)
        print(f"    wrote {path}")


if __name__ == "__main__":
    main()

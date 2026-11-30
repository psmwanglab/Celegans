#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J rloop_gene_rank
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/rloop_gene_rank_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/rloop_gene_rank_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00

# rloop_gene_rank.sh — R-loop ranking at TSS and TES of the optimised genes
# Run optimise_genes.sh first. Outputs in analysis_output/rloop_gene_rank/:
#   <label>_genes_all.tsv, _rank_tss.tsv, _rank_tes.tsv
#   <label>_{tss_only,tes_only,tss_tes_both}.bed and .bb (bigBed)
set -euo pipefail

CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/rloop_gene_rank.py
UNTREATED=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
TREATED=$CE/bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv
OUT=$CE/analysis_output/rloop_gene_rank/celegans_embryo_m10ext3
CHROM_SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
UCSC=/nfs/home/pmaharj1/UTK0146/Prabal/bin   # folder with bedToBigBed (downloaded here if missing)

# conda env bin/ first on PATH so samtools is found (same setup as the other wrappers)
module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH (looked in $(dirname "$PYTHON"))" >&2; exit 1; }

# ---------- checks BEFORE running (the job stops here if anything is wrong) ----------
# 1. every input file exists and is not empty; python is there
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPT" "$UNTREATED" "$TREATED" "$MASK" "$GENES" "$CHROM_SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
# 1b. the script must be the RANKING script (it takes --treated). In the repo, rloop_gene_rank.py
#     was once overwritten by an old copy of plot_tss_tes.py, which has no --treated option.
grep -q -- '"--treated"' "$SCRIPT" || { echo "ERROR: $SCRIPT is not the R-loop ranking script (no --treated option;" \
    "it looks like a copy of plot_tss_tes.py) — put the real rloop_gene_rank.py there" >&2; exit 1; }
# 2. the optimised-genes table has the columns the script needs
for COL in chrom gene strand TSS TES; do
    head -1 "$GENES" | tr '\t' '\n' | grep -qx "$COL" || { echo "ERROR: column $COL missing in $GENES (run optimise_genes.sh)" >&2; exit 1; }
done
# 3. BAMs are indexed and contain chrI-V and chrX (same chromosome names as the genes)
for B in "$UNTREATED" "$TREATED"; do
    [[ -f "$B.bai" ]] || samtools index "$B"
    for C in chrI chrII chrIII chrIV chrV chrX; do
        samtools idxstats "$B" | cut -f1 | grep -qx "$C" || { echo "ERROR: $C not in $B (wrong genome or names?)" >&2; exit 1; }
    done
done
# 4. mask chromosomes use the same names as the genome (e.g. chrI, not I)
BAD=$(cut -f1 "$MASK" | sort -u | grep -vxF -f <(cut -f1 "$CHROM_SIZES") | head -3 || true)
[[ -z "$BAD" ]] || { echo "ERROR: mask chromosomes not in $CHROM_SIZES: $BAD" >&2; exit 1; }
# 5. bedToBigBed is available (checked now, not after the long scoring step)
export PATH="$UCSC:$PATH"
if ! command -v bedToBigBed >/dev/null; then
    mkdir -p "$UCSC"
    wget -q -O "$UCSC/bedToBigBed" https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedToBigBed \
        && chmod +x "$UCSC/bedToBigBed" \
        || { echo "ERROR: no bedToBigBed (no internet here?). Download it on a login node into $UCSC" >&2; exit 1; }
fi
mkdir -p "$(dirname "$OUT")"
echo "[Check] all inputs OK — genes: $(( $(wc -l < "$GENES") - 1 )) | bedToBigBed: $(command -v bedToBigBed)" >&2

# 1. scores, ranks, classes
"$PYTHON" "$SCRIPT" --untreated "$UNTREATED" --treated "$TREATED" --mask "$MASK" \
    --genes "$GENES" --out "$OUT"

# 2. class BEDs -> bigBed
cut -f1,2 "$CHROM_SIZES" | LC_ALL=C sort -k1,1 > "$OUT.chrom.sizes"
for C in tss_only tes_only tss_tes_both; do
    BED="${OUT}_$C.bed"
    [[ -s "$BED" ]] || { echo "skip $C (0 genes)" >&2; continue; }
    LC_ALL=C sort -k1,1 -k2,2n "$BED" -o "$BED"
    bedToBigBed -type=bed6 "$BED" "$OUT.chrom.sizes" "${OUT}_$C.bb"
    echo "[Check] $C: $(wc -l < "$BED") genes -> ${OUT}_$C.bb" >&2
done
rm "$OUT.chrom.sizes"
echo "Done: $(dirname "$OUT")" >&2
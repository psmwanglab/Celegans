#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J plot_tss_tes
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/plot_tss_tes_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/plot_tss_tes_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00

# plot_tss_tes.sh — R-loop profiles of TSS-only genes (at TSS) and TES-only genes (at TES),
#                   split by GRO-seq transcription level (silent / low / medium / high)
# Run rloop_gene_rank.sh first. Outputs: <OUT>.png/.svg/.tsv (all genes of each class)
#                                 <OUT>_by_expression.png/.svg/.tsv (split by GRO-seq level)
#                                 <OUT>_heatmap.png/.svg (one row per gene, sorted by peak position)
set -euo pipefail

CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/plot_tss_tes.py
UNTREATED=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed
GENES=$CE/analysis_output/rloop_gene_rank/celegans_embryo_m10ext3_genes_all.tsv
OUT=$CE/analysis_output/rloop_gene_rank/celegans_embryo_m10ext3_tss_tes_profile

# conda env bin/ first on PATH so samtools is found (same setup as the other wrappers)
module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH (looked in $(dirname "$PYTHON"))" >&2; exit 1; }

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPT" "$UNTREATED" "$MASK" "$GENES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
for COL in chrom strand TSS TES TSS_annot TES_annot gro_reads tss_tes_class; do
    head -1 "$GENES" | tr '\t' '\n' | grep -qx "$COL" || { echo "ERROR: column $COL missing in $GENES (run rloop_gene_rank.sh)" >&2; exit 1; }
done
[[ -f "$UNTREATED.bai" ]] || samtools index "$UNTREATED"
echo "[Check] inputs OK" >&2

"$PYTHON" "$SCRIPT" --untreated "$UNTREATED" --mask "$MASK" --genes "$GENES" --out "$OUT"

for F in "$OUT.png" "$OUT.svg" "$OUT.tsv" "${OUT}_by_expression.png" "${OUT}_by_expression.svg" \
         "${OUT}_by_expression.tsv" "${OUT}_heatmap.png" "${OUT}_heatmap.svg"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $OUT (+ _by_expression, _heatmap)" >&2
#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J rloop_gene_peaks
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/rloop_gene_peaks_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/rloop_gene_peaks_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
# Resources: same as rloop_gene_rank.sh (two BAMs read once into 10 bp bins, ~10M bins
# each as float64 ~ 1.6 GB per library); 16G leaves room for pandas.

# =============================================================================
# rloop_gene_peaks.sh — R-loop genes from called peaks + matched control genes
# Run optimise_genes.sh first. Outputs in analysis_output/rloop_gene_peaks/
# Usage:
#   sbatch rloop_gene_peaks.sh
#   sbatch rloop_gene_peaks.sh --promoter -500,1500 --terminal -1000,2000   # other regions (bp)
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE; same inputs as rloop_gene_rank.sh) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/rloop_gene_peaks.py
UNTREATED=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
TREATED=$CE/bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv
OUT=$CE/analysis_output/rloop_gene_peaks/celegans_embryo_m10ext3

# ---------- arguments ----------
PROMOTER="-1000,2000"
TERMINAL="-2000,2000"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --promoter) PROMOTER="${2:?--promoter needs up,down in bp}"; shift 2 ;;
        --terminal) TERMINAL="${2:?--terminal needs up,down in bp}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --promoter, --terminal)" >&2; exit 1 ;;
    esac
done
for R in "$PROMOTER" "$TERMINAL"; do
    [[ "$R" =~ ^-?[0-9]+,-?[0-9]+$ ]] || { echo "ERROR: region '$R' must look like -1000,2000" >&2; exit 1; }
done

module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPT" "$UNTREATED" "$TREATED" "$MASK" "$GENES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
for COL in chrom gene strand TSS TES TSS_annot TES_annot gro_reads; do
    head -1 "$GENES" | tr '\t' '\n' | grep -qx "$COL" || { echo "ERROR: column $COL missing in $GENES (run optimise_genes.sh)" >&2; exit 1; }
done
for B in "$UNTREATED" "$TREATED"; do
    [[ -f "$B.bai" ]] || samtools index "$B"
done
mkdir -p "$(dirname "$OUT")"
echo "[Check] inputs OK | promoter $PROMOTER | terminal $TERMINAL | output $OUT" >&2

# ---------- run ----------
"$PYTHON" "$SCRIPT" --untreated "$UNTREATED" --treated "$TREATED" --mask "$MASK" --genes "$GENES" \
    --out "$OUT" --promoter="$PROMOTER" --terminal="$TERMINAL"

# --- Validation: outputs exist
for F in "${OUT}_peaks.bed" "${OUT}_genes_all.tsv" "${OUT}_tss_only.bed" "${OUT}_tss_only_controls.bed" "${OUT}_summits.png"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(date)" >&2

#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J location_pie
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/location_pie_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/location_pie_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
# Resources: no BAM reading; ~100 Mb of per-bp mask flags + 100 bp label arrays < 2 GB,
# so 4G is safe. Runs in ~1-2 min; 30 min leaves plenty of margin.
# =============================================================================
# location_pie.sh — R-loop peaks: promoter / terminal / gene body / intergenic pie
#   Runs location_pie.py on a _peaks.bed already made by rloop_gene_peaks.sh.
#   Light (no BAM reading, ~1 min, < 2 GB).
# Usage:
#   sbatch location_pie.sh                                     # +/-500 bp windows, default peaks
#   sbatch location_pie.sh --promoter -1000,0 --terminal 0,1000
#   sbatch location_pie.sh --peaks <other>_peaks.bed
# Outputs: analysis_output/rloop_gene_peaks/<peaks name>_location_p<..>_t<..>.png/.svg/.tsv
# =============================================================================
set -euo pipefail

CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
SCRIPT_DIR=$CE/analysis_script/newscripts/figure4
PYTHON=python3
PEAKS=$CE/analysis_output/rloop_gene_peaks/celegans_embryo_m10ext3_s300_g1000_l500_sc1.5_d1_r2_opt_peaks.bed
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed
CHROM_SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
PROMOTER="-500,500"
TERMINAL="-500,500"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --peaks)    PEAKS="${2:?}"; shift 2 ;;
        --promoter) PROMOTER="${2:?}"; shift 2 ;;
        --terminal) TERMINAL="${2:?}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --peaks --promoter --terminal)" >&2; exit 1 ;;
    esac
done

# --- Validation: inputs exist and are non-empty
for F in "$PEAKS" "$GENES" "$MASK" "$CHROM_SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: missing or empty: $F" >&2; exit 1; }
done
echo "[$(date +%H:%M:%S)] $($PYTHON --version 2>&1) | peaks: $(wc -l < "$PEAKS") lines" >&2

OUT=${PEAKS%_peaks.bed}_location_p${PROMOTER}_t${TERMINAL}
"$PYTHON" "$SCRIPT_DIR/location_pie.py" --peaks "$PEAKS" --genes "$GENES" --mask "$MASK" \
    --chrom-sizes "$CHROM_SIZES" --out "$OUT" --promoter="$PROMOTER" --terminal="$TERMINAL"

[[ -s "${OUT}.png" ]] || { echo "ERROR: ${OUT}.png not written" >&2; exit 1; }
echo "[$(date +%H:%M:%S)] Done: ${OUT}.png/.svg/.tsv" >&2

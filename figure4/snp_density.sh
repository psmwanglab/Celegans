#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J snp_density
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/snp_density_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/snp_density_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
# Resources: a ~10,000-line bedGraph; runs in seconds on 1 core. 'bash' is fine too.

# =============================================================================
# snp_density.sh — SNP density along the C. elegans chromosomes (whole + per bin)
# Usage:
#   bash   snp_density.sh               # 100 bins per chromosome (same bins as chrom_profile / gc_content)
#   sbatch snp_density.sh --bins 200
# Outputs (OUTDIR): <LABEL>_snp_per_chrom.tsv/.png/.svg, <LABEL>_snp_bins<N>.tsv/.png/.svg
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/snp_density.py
BEDGRAPH=$CE/analysis_script/oldscripts/snp_density_10kb_AB1.bedgraph
LABEL=AB1                                    # strain name, used in titles and file names
SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
OUT=$CE/analysis_output/snp_density/${LABEL}_snp

# ---------- arguments ----------
BINS=100
while [[ $# -gt 0 ]]; do
    case "$1" in
        --bins) BINS="${2:?--bins needs a number}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --bins)" >&2; exit 1 ;;
    esac
done
[[ "$BINS" =~ ^[0-9]+$ ]] || { echo "ERROR: --bins must be a whole number" >&2; exit 1; }

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPT" "$BEDGRAPH" "$SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
mkdir -p "$(dirname "$OUT")"
echo "[Check] bedGraph $BEDGRAPH ($(grep -vc '^track' "$BEDGRAPH") windows) | $BINS bins | output $OUT" >&2

# ---------- run ----------
"$PYTHON" "$SCRIPT" --bedgraph "$BEDGRAPH" --sizes "$SIZES" --out "$OUT" --label "$LABEL" --bins "$BINS"

# --- Validation: outputs exist
for F in "${OUT}_per_chrom.tsv" "${OUT}_bins${BINS}.tsv" "${OUT}_bins${BINS}.png" "${OUT}_per_chrom.png"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(date)" >&2

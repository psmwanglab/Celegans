#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J lee2021_diversity
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/lee2021_diversity_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/lee2021_diversity_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
# Resources: one 3 MB table (~300,000 rows) -> < 1 GB, ~1 min. 4G / 30 min is ample.
# =============================================================================
# lee2021_diversity.sh — published diversity (Lee et al. 2021, Ext. Data Fig. 2) as profiles
#   1. lee2021_diversity.py: Rda -> theta, pi (15 kb default) + Tajima's D (1 kb) bedGraphs
#   2. snp_density.py (x2): 100-bin profiles + plots for theta and pi, same bins as
#      chrom_profile / gc_content / snp_diversity, so they can be compared directly
# Usage:
#   sbatch lee2021_diversity.sh                               # 15 kb windows (default)
#   sbatch lee2021_diversity.sh --window 1000                 # their original 1 kb windows
#   sbatch lee2021_diversity.sh --rda /path/to/Ce_Genome-wide_Neutrality_stats.Rda
# Download (login node):
#   wget https://github.com/AndersenLab/ce-328pop-div/raw/master/Processed_Data/Ce_Genome-wide_Neutrality_stats.Rda
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPTS=$CE/analysis_script/newscripts/figure4
RDA=$CE/snp_data/Ce_Genome-wide_Neutrality_stats.Rda
SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
OUTDIR=$CE/analysis_output/snp_diversity
LABEL=Lee2021
WINDOW=15000                                # window size in bp (whole kb); their data are 1 kb

while [[ $# -gt 0 ]]; do
    case "$1" in
        --rda)    RDA="${2:?--rda needs the path to the .Rda file}"; shift 2 ;;
        --window) WINDOW="${2:?--window needs bp, e.g. 15000}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --rda --window)" >&2; exit 1 ;;
    esac
done

[[ "$WINDOW" =~ ^[0-9]+$ ]] && (( WINDOW >= 1000 && WINDOW % 1000 == 0 )) \
    || { echo "ERROR: --window must be whole kb in bp, e.g. 15000 (got '$WINDOW')" >&2; exit 1; }
WTAG=$((WINDOW / 1000))kb

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPTS/lee2021_diversity.py" "$SCRIPTS/snp_density.py" "$RDA" "$SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F (use --rda if the file is elsewhere)" >&2; exit 1; }
done
if [[ "$RDA" == *.Rda || "$RDA" == *.rda || "$RDA" == *.RData ]]; then
    "$PYTHON" -c "import pyreadr" 2>/dev/null || {
        echo "ERROR: pyreadr (reads R .Rda files) is not installed. Run: $PYTHON -m pip install pyreadr" >&2; exit 1; }
fi
echo "[Check] $($PYTHON --version 2>&1) | input: $RDA" >&2
mkdir -p "$OUTDIR"

# ---------- 1. bedGraphs ----------
echo "[1] lee2021_diversity.py ($(date +%H:%M:%S))" >&2
"$PYTHON" "$SCRIPTS/lee2021_diversity.py" --rda "$RDA" --out "$OUTDIR/$LABEL" --window "$WINDOW"

# ---------- 2. 100-bin profiles (theta and pi; Tajima's D is not additive -> browser only) ----------
echo "[2] 100-bin profiles ($(date +%H:%M:%S))" >&2
"$PYTHON" "$SCRIPTS/snp_density.py" --bedgraph "$OUTDIR/${LABEL}_theta_${WTAG}.bedgraph" --sizes "$SIZES" \
    --out "$OUTDIR/${LABEL}_theta_${WTAG}" --label "Watterson's theta, Lee et al. 2021 (328 isotypes)" \
    --measure "Watterson's theta" --per 1000
"$PYTHON" "$SCRIPTS/snp_density.py" --bedgraph "$OUTDIR/${LABEL}_pi_${WTAG}.bedgraph" --sizes "$SIZES" \
    --out "$OUTDIR/${LABEL}_pi_${WTAG}" --label "Nucleotide diversity (pi), Lee et al. 2021 (328 isotypes)" \
    --measure "Pairwise differences" --per 1000

# --- Validation: outputs exist
for F in "$OUTDIR/${LABEL}_theta_${WTAG}_bins100.png" "$OUTDIR/${LABEL}_pi_${WTAG}_bins100.png" \
         "$OUTDIR/${LABEL}_tajimaD_1kb.bedgraph"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(date) | outputs in $OUTDIR (${LABEL}_*)" >&2

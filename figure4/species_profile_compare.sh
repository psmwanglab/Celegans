#!/bin/bash

#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J species_compare
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/species_compare_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/species_compare_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00

# =============================================================================
# species_profile_compare.sh — SLURM wrapper for species_profile_compare.py
#
# Compares chromosome-scale R-loop profiles of C. elegans and Ascaris on one
# shared RELATIVE axis (100 equal-fraction bins per chromosome, autosomes only).
#
# Usage (all options optional):
#   sbatch species_profile_compare.sh                        # log2 over median bin
#   sbatch species_profile_compare.sh --scale zscore         # z-score (shape only)
#   sbatch species_profile_compare.sh --ce-file /path/100bin_coverage_celegans_embryo_maskRH10x.norm.tsv
#   sbatch species_profile_compare.sh --as-files "55hr=/path/a.norm.cov.bed,65hr=/path/b.norm.cov.bed"
#   sbatch species_profile_compare.sh --font-size 16
#   sbatch species_profile_compare.sh --chroms X              # sex chromosomes only
#   sbatch species_profile_compare.sh --chroms all            # autosomes + X
#   sbatch species_profile_compare.sh --error sem             # arm/center bars: sd (default) | sem | ci95
#
#   --chroms autosomes (default; C. elegans chrI-V, Ascaris chr1-19) | X | all
#            Non-default sets add _X / _all to every output name.
#
# Inputs (normalised coverage, 100 bins per chromosome; either format):
#   C. elegans : chrom_profile.py  <N>bin_coverage_<label>.norm.tsv   (header)
#                or a 6-column .norm.cov.bed like the Ascaris files
#   Ascaris    : 02BChromosome_Profiler  *.norm.cov.bed               (6 columns)
#
# Outputs: /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/species_compare/
#   species_profile_<scale>.png/.svg/.tsv, species_armcenter.png/.svg/.tsv,
#   species_compare_stats.tsv
# =============================================================================

set -euo pipefail
echo "Running script: species_profile_compare.sh" >&2
echo "Job started: $(date)" >&2

# ---------------------------- Paths -----------------------------------------
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts/figure4
SCRIPT=$SCRIPT_DIR/species_profile_compare.py

# ---------------------------- Arguments -------------------------------------
ARGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --scale)
            [[ "${2:?}" =~ ^(median|zscore)$ ]] || { echo "ERROR: --scale must be median or zscore" >&2; exit 1; }
            ARGS+=(--scale "$2"); shift 2 ;;
        --ce-file)
            [[ -s "${2:?}" ]] || { echo "ERROR: --ce-file not found/empty: $2" >&2; exit 1; }
            ARGS+=(--ce-file "$2"); shift 2 ;;
        --as-files)
            # every path in stage=path,stage=path must exist
            IFS=',' read -ra PAIRS <<< "${2:?}"
            for P in "${PAIRS[@]}"; do
                [[ "$P" == *=* ]] || { echo "ERROR: --as-files entry '$P' must be stage=path" >&2; exit 1; }
                [[ -s "${P#*=}" ]] || { echo "ERROR: Ascaris file not found/empty: ${P#*=}" >&2; exit 1; }
            done
            ARGS+=(--as-files "$2"); shift 2 ;;
        --chroms)
            [[ "${2:?}" =~ ^(autosomes|X|all)$ ]] || { echo "ERROR: --chroms must be autosomes, X or all" >&2; exit 1; }
            ARGS+=(--chroms "$2"); shift 2 ;;
        --error)
            [[ "${2:?}" =~ ^(sd|sem|ci95)$ ]] || { echo "ERROR: --error must be sd, sem or ci95" >&2; exit 1; }
            ARGS+=(--error "$2"); shift 2 ;;
        --font-size)
            [[ "${2:?}" =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: --font-size must be a number" >&2; exit 1; }
            ARGS+=(--font-size "$2"); shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --scale --chroms --error --ce-file --as-files --font-size)" >&2; exit 1 ;;
    esac
done

module load anaconda3/

# ---------------------------- Pre-flight checks -----------------------------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -f "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }
# guard against an old copy (the recurring stale-script problem)
grep -q "def mean_and_error" "$SCRIPT" || \
    { echo "ERROR: $SCRIPT is an old version — replace it with the latest copy" >&2; exit 1; }
echo "[Check] script last modified: $(date -r "$SCRIPT")" >&2
echo "[Check] options: ${ARGS[*]:-(defaults)}" >&2

# ---------------------------- Run -------------------------------------------
"$PYTHON" "$SCRIPT" ${ARGS[@]+"${ARGS[@]}"}

echo "Job finished: $(date)" >&2
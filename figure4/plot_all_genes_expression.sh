#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J allgenes_expr
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/allgenes_expr_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/allgenes_expr_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00

# plot_all_genes_expression.sh — R-loop signal at TSS / TES of ALL genes by GRO-seq level
# Run optimise_genes.sh first. Outputs in analysis_output/allgenes_expression/:
#   <OUT>_profile.png/.svg/.tsv, <OUT>_heatmap.png/.svg, <OUT>_spearman.tsv
#
# Usage:
#   sbatch plot_all_genes_expression.sh                    # all groups (silent, Q1-Q4)
#   sbatch plot_all_genes_expression.sh --groups Q4        # only the most transcribed quartile
#   sbatch plot_all_genes_expression.sh --groups silent,Q4 # any subset, comma-separated
#   With --groups the profile plots are named <OUT>_profile_<groups>.png/.svg (e.g. _profile_Q4),
#   so the all-groups plot is kept; _profile.tsv, heatmap and Spearman always use every gene.
set -euo pipefail

# ---------- arguments ----------
SHOW_GROUPS="all"          # NOTE: not 'GROUPS' — that is a built-in bash variable
while [[ $# -gt 0 ]]; do
    case "$1" in
        --groups) SHOW_GROUPS="${2:?--groups needs a value, e.g. Q4}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --groups)" >&2; exit 1 ;;
    esac
done
# --- Validation: known group names; build the same file tag as the Python script (fixed order)
TAG=""
if [[ "${SHOW_GROUPS,,}" != "all" ]]; then
    IFS=',' read -ra GL <<< "${SHOW_GROUPS,,}"
    for G in "${GL[@]}"; do
        [[ "$G" =~ ^(silent|q1|q2|q3|q4)$ ]] || { echo "ERROR: --groups '$G' unknown (use silent, Q1, Q2, Q3, Q4 or all)" >&2; exit 1; }
    done
    for G in silent Q1 Q2 Q3 Q4; do
        [[ ",${SHOW_GROUPS,,}," == *",${G,,},"* ]] && TAG+="-$G"
    done
    TAG="_${TAG#-}"                                    # e.g. _Q4 or _silent-Q4
fi

CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/plot_all_genes_expression.py
UNTREATED=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
TREATED=$CE/bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv
OUT=$CE/analysis_output/allgenes_expression/celegans_embryo_m10ext3_allgenes

# conda env bin/ first on PATH so samtools is found (same setup as the other wrappers)
module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH (looked in $(dirname "$PYTHON"))" >&2; exit 1; }

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPT" "$UNTREATED" "$TREATED" "$MASK" "$GENES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
for COL in chrom strand TSS TES TSS_annot TES_annot gro_reads; do
    head -1 "$GENES" | tr '\t' '\n' | grep -qx "$COL" || { echo "ERROR: column $COL missing in $GENES (run optimise_genes.sh)" >&2; exit 1; }
done
for B in "$UNTREATED" "$TREATED"; do [[ -f "$B.bai" ]] || samtools index "$B"; done
mkdir -p "$(dirname "$OUT")"
echo "[Check] inputs OK | groups drawn: $SHOW_GROUPS${TAG:+ (file tag $TAG)}" >&2

"$PYTHON" "$SCRIPT" --untreated "$UNTREATED" --treated "$TREATED" --mask "$MASK" --genes "$GENES" \
    --out "$OUT" --groups "$SHOW_GROUPS"

for F in "${OUT}_profile${TAG}.png" "${OUT}_profile${TAG}.svg" "${OUT}_profile.tsv" \
         "${OUT}_heatmap.png" "${OUT}_heatmap.svg" "${OUT}_spearman.tsv"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(dirname "$OUT")" >&2

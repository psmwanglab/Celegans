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
#   sbatch plot_all_genes_expression.sh --groups Q4 --block 1   # Q4 heatmap, one row per gene
#   sbatch plot_all_genes_expression.sh --min-length 5000  # only genes >= 5 kb (TSS to TES)
#   sbatch plot_all_genes_expression.sh --min-length 5000 --groups Q3,Q4
#   --min-length N keeps genes with TSS-TES length >= N bp (groups are made from all genes
#   first, so each gene keeps its group); all outputs get _min<N>kb in the name.
#   --groups picks the lines in the profile AND the genes in the heatmap; outputs get a tag,
#   e.g. <OUT>_profile_Q4.png and <OUT>_heatmap_Q4.png, so the all-groups plots are kept.
#   --block N = genes averaged per heatmap row (default 50); a non-default N adds _b<N>
#   (e.g. <OUT>_heatmap_Q4_b1.png). _profile.tsv and Spearman always use every gene.
#
# Before you submit (checklist):
#   1. Inputs exist: the mask BED (signal_filter.sh --fold 10 --extend-fold 3) and the genes
#      table (optimise_genes.sh). The script stops with an ERROR naming any missing file.
#   2. Scripts are up to date:  cd .../analysis_script/newscripts && git pull --ff-only
#   3. The log folder exists (SLURM does not create it):
#        mkdir -p /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error
#   4. Submit from .../newscripts/figure4, then follow the log:
#        tail -f .../C.elegans/Error/allgenes_expr_<jobid>.error
#   5. To use other BAMs, mask or genes, edit the paths in the 'EDIT HERE' section below.
set -euo pipefail

# ---------- arguments (read what was typed after 'sbatch plot_all_genes_expression.sh') ----------
SHOW_GROUPS="all"          # NOTE: not 'GROUPS' — that is a built-in bash variable
BLOCK="50"                 # genes averaged per heatmap row
MINLEN="0"                 # --min-length: shortest gene kept, in bp (0 = all genes)
while [[ $# -gt 0 ]]; do
    case "$1" in
        --groups) SHOW_GROUPS="${2:?--groups needs a value, e.g. Q4}"; shift 2 ;;
        --block)  BLOCK="${2:?--block needs a number, e.g. 1}";       shift 2 ;;
        --min-length) MINLEN="${2:?--min-length needs a number of bp, e.g. 5000}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --groups, --block, --min-length)" >&2; exit 1 ;;
    esac
done
# --- Validation: --block is a whole number >= 1
[[ "$BLOCK" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: --block must be a whole number >= 1 (got '$BLOCK')" >&2; exit 1; }
# --- Validation: --min-length is a whole number of bp
[[ "$MINLEN" =~ ^[0-9]+$ ]] || { echo "ERROR: --min-length must be a whole number of bp (got '$MINLEN')" >&2; exit 1; }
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
HTAG="$TAG"; [[ "$BLOCK" == "50" ]] || HTAG="${TAG}_b${BLOCK}"   # heatmap name, e.g. _Q4_b1

# ---------- paths (EDIT HERE to use other files) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans     # project folder
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/plot_all_genes_expression.py
UNTREATED=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam         # DRIP library (top row)
TREATED=$CE/bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam      # RNase H control (bottom row)
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed       # artifact regions removed
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv  # TSS/TES + GRO-seq reads
# output PREFIX: files are <OUT>_profile*.png, <OUT>_heatmap.png, ... (change the name if you
# change the mask, e.g. ..._m10_allgenes, so results from different masks don't overwrite)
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
echo "[Check] inputs OK | groups drawn: $SHOW_GROUPS${TAG:+ (file tag $TAG)} | heatmap: $BLOCK gene(s) per row | min length: $MINLEN bp" >&2

"$PYTHON" "$SCRIPT" --untreated "$UNTREATED" --treated "$TREATED" --mask "$MASK" --genes "$GENES" \
    --out "$OUT" --groups "$SHOW_GROUPS" --block "$BLOCK" --min-length "$MINLEN"

# the Python script adds _min<N>kb to the prefix when --min-length > 0; match it for the checks
if [[ "$MINLEN" != "0" ]]; then
    OUT="${OUT}_min$(awk -v n="$MINLEN" 'BEGIN{printf "%g", n/1000}')kb"
fi

for F in "${OUT}_profile${TAG}.png" "${OUT}_profile${TAG}.svg" "${OUT}_profile.tsv" \
         "${OUT}_heatmap${HTAG}.png" "${OUT}_heatmap${HTAG}.svg" "${OUT}_spearman.tsv"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(dirname "$OUT")" >&2

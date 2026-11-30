#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J gene_groups
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/gene_groups_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/gene_groups_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00

# export_gene_groups.sh — save the GRO-seq groups (silent, Q1-Q4) of plot_all_genes_expression
#                         as gene lists (same genes as the figure's groups)
# Run optimise_genes.sh first. No BAMs needed: it takes seconds, so 'bash' on a login node is fine.
#
# Usage:
#   sbatch export_gene_groups.sh                  # all-genes table + one file per group
#   sbatch export_gene_groups.sh --groups Q4      # all-genes table + Q4 files only
#   bash   export_gene_groups.sh --groups silent,Q4
# Outputs (OUT prefix below):
#   <OUT>_genes.tsv          every gene: rank_all, rank_in_group, group, gro_reads, gro_per_kb, ...
#   <OUT>_genes_Q4.tsv/.bed/.bb  genes of one group (TSV table + BED6 + bigBed for the browser)
#   <OUT>_genes_groups.bed/.bb   all genes in one track, coloured by group
#   --no-bigbed                  BED files only (no bedToBigBed needed)
set -euo pipefail

# ---------- arguments ----------
SHOW_GROUPS="all"          # NOTE: not 'GROUPS' — that is a built-in bash variable
BB_ARGS=()                 # --no-bigbed -> BED only
while [[ $# -gt 0 ]]; do
    case "$1" in
        --groups) SHOW_GROUPS="${2:?--groups needs a value, e.g. Q4}"; shift 2 ;;
        --no-bigbed) BB_ARGS=(--no-bigbed); shift 1 ;;
        *) echo "ERROR: unknown option '$1' (use --groups, --no-bigbed)" >&2; exit 1 ;;
    esac
done

# ---------- paths (EDIT HERE to use other files) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/export_gene_groups.py
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv   # optimise_genes.sh output
OUT=$CE/analysis_output/allgenes_expression/celegans_embryo_gro            # output prefix
CHROM_SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
# bedToBigBed: same folder as the other figure4 scripts (optimise_genes.sh, signal_filter.sh)
UCSC=/nfs/home/pmaharj1/UTK0146/Prabal/bin
export PATH="$UCSC:$PATH"

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPT" "$GENES" "$CHROM_SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
mkdir -p "$(dirname "$OUT")"
# bedToBigBed: download once if missing (needs internet: works on a login node with 'bash')
if [[ ${#BB_ARGS[@]} -eq 0 ]] && ! command -v bedToBigBed >/dev/null; then
    mkdir -p "$UCSC"
    wget -q -O "$UCSC/bedToBigBed" https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedToBigBed \
        && chmod +x "$UCSC/bedToBigBed" \
        || { rm -f "$UCSC/bedToBigBed"; echo "ERROR: no bedToBigBed (no internet on compute nodes?)." \
             "Run once on a login node: bash export_gene_groups.sh   (or add --no-bigbed)" >&2; exit 1; }
fi

"$PYTHON" "$SCRIPT" --genes "$GENES" --out "$OUT" --groups "$SHOW_GROUPS" \
    --chrom-sizes "$CHROM_SIZES" --bedtobigbed "$UCSC/bedToBigBed" ${BB_ARGS[@]+"${BB_ARGS[@]}"}

# --- Validation: the all-genes table was written
[[ -s "${OUT}_genes.tsv" ]] || { echo "ERROR: ${OUT}_genes.tsv not written" >&2; exit 1; }
echo "Done: ${OUT}_genes*.tsv / .bed${BB_ARGS[*]:+ (no bigBed)}$([[ ${#BB_ARGS[@]} -eq 0 ]] && echo ' / .bb')" >&2

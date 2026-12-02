#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J go_rloop
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/go_rloop_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/go_rloop_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
# Resources: a few web requests + a small table and plot (< 1 GB, ~1-2 min); 4G / 30 min is ample.
# =============================================================================
# go_rloop.sh — GO / KEGG enrichment of R-loop genes (g:Profiler web service)
#   Needs INTERNET (g:Profiler web service). If the job stops with "cannot reach g:Profiler",
#   the compute node has no internet: run the same command with bash on the login node.
# Usage:
#   sbatch go_rloop.sh                                # all genes as background (default)
#   sbatch go_rloop.sh --background expressed         # expressed genes (GRO-seq >= 10 reads)
#   sbatch go_rloop.sh --genes <other>_genes_all.tsv
# Python: conda env "project" (set in PYTHON below; no need to activate it)
# Outputs: analysis_output/rloop_gene_peaks/GO/<run name>_GO_<background>_*.tsv / _dotplot.png/.svg
# =============================================================================
set -euo pipefail

CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
SCRIPT_DIR=$CE/analysis_script/newscripts/figure4
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python   # conda env "project" (has gprofiler-official)
GENES=$CE/analysis_output/rloop_gene_peaks/celegans_embryo_m10ext3_s300_g1000_l500_sc1.5_d1_r2_opt_genes_all.tsv
OUTDIR=$CE/analysis_output/rloop_gene_peaks/GO
BACKGROUND=all

while [[ $# -gt 0 ]]; do
    case "$1" in
        --genes)      GENES="${2:?}"; shift 2 ;;
        --background) BACKGROUND="${2:?all or expressed}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --genes --background)" >&2; exit 1 ;;
    esac
done

# --- Validation: input, python package, internet
[[ -s "$GENES" ]] || { echo "ERROR: missing or empty: $GENES (run rloop_gene_peaks.sh first)" >&2; exit 1; }
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
"$PYTHON" -c "import gprofiler" 2>/dev/null || {
    echo "ERROR: gprofiler-official not in $PYTHON's env. Run: $PYTHON -m pip install gprofiler-official" >&2; exit 1; }
curl -s --max-time 10 -o /dev/null https://biit.cs.ut.ee/gprofiler/ || {
    echo "ERROR: cannot reach g:Profiler — this node has no internet; run: bash go_rloop.sh on the login node" >&2; exit 1; }
echo "[$(date +%H:%M:%S)] $($PYTHON --version 2>&1) | gprofiler-official $($PYTHON -c 'import importlib.metadata as m; print(m.version("gprofiler-official"))')" >&2

mkdir -p "$OUTDIR"
NAME=$(basename "${GENES%_genes_all.tsv}")
OUT=$OUTDIR/${NAME}_GO_${BACKGROUND}
"$PYTHON" "$SCRIPT_DIR/go_rloop.py" --genes "$GENES" --out "$OUT" --background "$BACKGROUND"

[[ -s "${OUT}_all.tsv" ]] || { echo "ERROR: ${OUT}_all.tsv not written" >&2; exit 1; }
echo "[$(date +%H:%M:%S)] Done: ${OUT}_*" >&2

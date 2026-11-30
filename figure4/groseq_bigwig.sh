#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J groseq_bw
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/groseq_bw_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/groseq_bw_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
# Resources: one pass over a single-end BAM, 1 core is enough; ~100 Mb genome in
# 50 bp bins = 2M bins x 2 strands (well under 1 GB), so 8G leaves plenty of room.

# =============================================================================
# groseq_bigwig.sh — GRO-seq BAM -> strand-specific RPKM bigWigs for IGV / UCSC
#   Values = reads per kb per million nuclear reads, so they read well on a 0-100 scale.
# Run groseq_process.sh --step process first (makes groseq/bam/<sample>.bam).
#
# Usage:
#   sbatch groseq_bigwig.sh                 # every BAM in groseq/bam/, 50 bp bins
#   sbatch groseq_bigwig.sh --bin 10        # finer resolution (noisier, same RPKM scale)
#   sbatch groseq_bigwig.sh --negative-minus   # - strand stored as negative values
# Outputs (OUTDIR): <sample>_plus.bw   (+ strand, RPKM)
#                   <sample>_minus.bw  (- strand, RPKM; positive unless --negative-minus)
#                   <sample>_tracks.txt  UCSC track lines (0-100 scale etc.) to paste
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/groseq_bigwig.py
BAMDIR=$CE/groseq/bam                        # groseq_process.sh output
GENES=$CE/misc_files/ce11genes.sorted.bed    # for the strand check
OUTDIR=$CE/groseq/bigwig
URL=https://YOUR_WEB_FOLDER                  # where the .bw files are served (for _tracks.txt)

# ---------- arguments ----------
BIN=50
EXTRA=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --bin) BIN="${2:?--bin needs a number}"; shift 2 ;;
        --negative-minus) EXTRA=(--negative-minus); shift 1 ;;
        *) echo "ERROR: unknown option '$1' (use --bin, --negative-minus)" >&2; exit 1 ;;
    esac
done

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -s "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }
[[ -s "$GENES" ]]  || { echo "ERROR: gene BED not found: $GENES" >&2; exit 1; }
shopt -s nullglob
BAMS=("$BAMDIR"/*.bam)
[[ ${#BAMS[@]} -gt 0 ]] || { echo "ERROR: no BAMs in $BAMDIR (run groseq_process.sh --step process)" >&2; exit 1; }
for B in "${BAMS[@]}"; do
    [[ -f "$B.bai" ]] || { echo "ERROR: no index for $B (samtools index $B)" >&2; exit 1; }
done
mkdir -p "$OUTDIR"
echo "[Check] ${#BAMS[@]} BAM(s), bin ${BIN} bp, output $OUTDIR" >&2
"$PYTHON" -c "import pysam, pyBigWig; print('[Check] pysam', pysam.__version__)" >&2

# ---------- run ----------
for B in "${BAMS[@]}"; do
    NAME=$(basename "$B" .bam)
    echo "" >&2; echo "== $NAME  ($(date +%H:%M:%S))" >&2
    "$PYTHON" "$SCRIPT" --bam "$B" --out "$OUTDIR/$NAME" --genes "$GENES" --bin "$BIN" \
        --url "$URL" ${EXTRA[@]+"${EXTRA[@]}"}
    # --- Validation: both strand files exist and are not empty
    for S in plus minus; do
        [[ -s "$OUTDIR/${NAME}_$S.bw" ]] || { echo "ERROR: $OUTDIR/${NAME}_$S.bw not written" >&2; exit 1; }
    done
done
echo "" >&2; ls -lh "$OUTDIR"/*.bw "$OUTDIR"/*_tracks.txt >&2
echo "Done: $(date)" >&2

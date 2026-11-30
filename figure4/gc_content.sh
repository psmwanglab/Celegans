#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J gc_content
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/gc_content_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/gc_content_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
# Resources: reads the 100 Mb ce11 genome once (one chromosome, ~21 Mb, in memory at
# a time); takes about a minute on 1 core. Small enough to run with 'bash' too.

# =============================================================================
# gc_content.sh — GC content of the C. elegans chromosomes (whole + per bin)
# Usage:
#   sbatch gc_content.sh               # 100 bins per chromosome (same bins as chrom_profile)
#   sbatch gc_content.sh --bins 200
#   bash   gc_content.sh               # fine on a login node: no BAMs, ~1 min
# Outputs (OUTDIR): ce11_gc_per_chrom.tsv/.png/.svg, ce11_gc_bins<N>.tsv/.png/.svg
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/gc_content.py
GENOME_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans
FASTA=""                                     # leave empty to find the one FASTA in GENOME_DIR
OUT=$CE/analysis_output/gc_content/ce11_gc

# ---------- arguments ----------
BINS=100
while [[ $# -gt 0 ]]; do
    case "$1" in
        --bins) BINS="${2:?--bins needs a number}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --bins)" >&2; exit 1 ;;
    esac
done
[[ "$BINS" =~ ^[0-9]+$ ]] || { echo "ERROR: --bins must be a whole number" >&2; exit 1; }

# ---------- find the genome FASTA ----------
if [[ -z "$FASTA" ]]; then
    mapfile -t FA < <(find "$GENOME_DIR" -maxdepth 2 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fa.gz" -o -name "*.fasta.gz" \) | sort)
    if [[ ${#FA[@]} -ne 1 ]]; then
        echo "ERROR: found ${#FA[@]} FASTA files in $GENOME_DIR (need exactly 1):" >&2
        printf '         %s\n' "${FA[@]}" >&2
        echo "       Set FASTA=/path/to/ce11.fa in the paths section." >&2
        exit 1
    fi
    FASTA="${FA[0]}"
fi

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -s "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }
[[ -s "$FASTA" ]]  || { echo "ERROR: FASTA not found or empty: $FASTA" >&2; exit 1; }
if [[ "$FASTA" == *.gz ]]; then
    # pysam reads bgzip-compressed FASTA, but not plain gzip
    # (wrapped in '|| true': 'head' closes the pipe early, which 'set -o pipefail' would treat as an error)
    { gzip -dc "$FASTA" | head -c 1 >/dev/null; } || true
    echo "[Note] $FASTA is gzipped: if pysam fails, it is plain gzip, not bgzip — use the uncompressed .fa" >&2
fi
mkdir -p "$(dirname "$OUT")"
echo "[Check] FASTA $FASTA | $BINS bins per chromosome | output $OUT" >&2

# ---------- run ----------
"$PYTHON" "$SCRIPT" --fasta "$FASTA" --out "$OUT" --bins "$BINS"

# --- Validation: outputs exist
for F in "${OUT}_per_chrom.tsv" "${OUT}_bins${BINS}.tsv" "${OUT}_bins${BINS}.png" "${OUT}_per_chrom.png"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(date)" >&2

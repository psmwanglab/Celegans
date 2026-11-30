#!/bin/bash

#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J signal_filter
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/signal_filter_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/signal_filter_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00

# =============================================================================
# signal_filter.sh — SLURM wrapper for signal_filter.py (C. elegans DRIP-seq)
#
# Finds RNase H-resistant artifact regions (spikes still present after RNase H),
# writes them as BED + bigBed, and writes a bigWig of the DRIP signal with those
# regions removed.
#
# Usage (all options optional, any order):
#   sbatch signal_filter.sh                         # defaults
#   sbatch signal_filter.sh --fold 10               # stricter: only >10x spikes masked
#   sbatch signal_filter.sh --fold 10 --extend-fold 3   # 10x cores, masked out to 3x edges
#   sbatch signal_filter.sh --bigwig-bin 100bp      # bigWig resolution (or none)
#   sbatch signal_filter.sh --treated /path/T.bam --sample /path/U.bam
#
#   --treated  path | auto   RNase H-treated BAM (default: TREATED_BAM set in the
#                            Paths section below). 'auto' searches BAMDIR for the one
#                            *Embryo*RNase*H*treated*(.filter).bam that is not input.
#   --sample   path          DRIP BAM for the bigWig (default: SAMPLE_BAM in Paths)
#   --fold     N             flag treated windows > N x median (default 5)
#   --extend-fold N          two-threshold mode: extend each >fold block into
#                            neighbouring windows still > N x median (default none).
#                            Must be > 1 and < --fold. Outputs get an _ext<N>x tag.
#   --win      1kb           window used to find spikes (default 1kb)
#   --pad      1kb           extra masked on each side (default 1kb)
#   --bigwig-bin 50bp        bigWig resolution, or none (default 50bp)
#
# Outputs (in OUTDIR), TAG = <fold>x  or  <fold>x_ext<N>x:
#   rnaseh_artifacts_<TAG>.bed / .bb         masked regions
#   <sample>_maskRH<TAG>_<bin>bp.bw          DRIP signal without masked regions
# Use the BED in chrom_profile.sh with:  --mask-level 10ext3  (or --mask /path/to.bed)
#
# NOTE: SLURM does not create the Error/ folder. Create it once:
#   mkdir -p /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error
# =============================================================================

set -euo pipefail

echo "Running script: signal_filter.sh" >&2
echo "Job started: $(date)" >&2

# ---------------------------- Paths -----------------------------------------
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts/figure4
SCRIPT=$SCRIPT_DIR/signal_filter.py
BAMDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles
GENOME=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
OUTDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/misfiles
# UCSC bedToBigBed program (needed for the .bb file). No conda needed — download
# the ready-made program ONCE on the login node (compute nodes may lack internet):
#   mkdir -p /nfs/home/pmaharj1/UTK0146/Prabal/bin && cd /nfs/home/pmaharj1/UTK0146/Prabal/bin
#   wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedToBigBed
#   chmod +x bedToBigBed && ./bedToBigBed 2>&1 | head -2     # prints usage = works
BEDTOBIGBED=/nfs/home/pmaharj1/UTK0146/Prabal/bin/bedToBigBed

# ---- Sample files: EDIT THESE to point at the BAMs you want ----
# RNase H-treated library (used to find the artifact regions)
TREATED_BAM=$BAMDIR/Celegans_Embryo_RNaseH_treated_S65.filter.bam
# DRIP (untreated) library (used for the masked bigWig)
SAMPLE_BAM=$BAMDIR/Celegans_Embryo_Untreated_S66.filter.bam

# ---------------------------- Arguments (defaults) --------------------------
TREATED="$TREATED_BAM"     # from the Paths section; --treated overrides, --treated auto searches
SAMPLE="$SAMPLE_BAM"
FOLD="5"
EXTFOLD="none"
WIN="1kb"
PAD="1kb"
BWBIN="50bp"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --treated)     TREATED="${2:?}"; shift 2 ;;
        --sample)      SAMPLE="${2:?}";  shift 2 ;;
        --fold)        FOLD="${2:?}";    shift 2 ;;
        --extend-fold) EXTFOLD="${2:?}"; shift 2 ;;
        --win)         WIN="${2:?}";     shift 2 ;;
        --pad)         PAD="${2:?}";     shift 2 ;;
        --bigwig-bin)  BWBIN="${2:?}";   shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --treated --sample --fold --extend-fold --win --pad --bigwig-bin)" >&2; exit 1 ;;
    esac
done

module load anaconda3/
# conda env bin first on PATH (samtools); bedToBigBed's folder added too
export PATH="$(dirname "$PYTHON"):$PATH"
[[ -x "$BEDTOBIGBED" ]] && export PATH="$(dirname "$BEDTOBIGBED"):$PATH"

# ---------------------------- Pre-flight checks -----------------------------
[[ "$FOLD" =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: --fold must be a number" >&2; exit 1; }
if [[ "${EXTFOLD,,}" != "none" ]]; then
    [[ "$EXTFOLD" =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: --extend-fold must be a number or none" >&2; exit 1; }
    # extension threshold must sit between 1x and the core threshold
    awk -v e="$EXTFOLD" -v f="$FOLD" 'BEGIN{exit !(e > 1 && e < f)}' || \
        { echo "ERROR: --extend-fold ($EXTFOLD) must be > 1 and < --fold ($FOLD)" >&2; exit 1; }
fi
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -f "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }
[[ -f "$GENOME" ]] || { echo "ERROR: chrom.sizes not found: $GENOME" >&2; exit 1; }

# Find the RNase H-treated BAM (embryo, not input) if not given
if [[ "${TREATED,,}" == "auto" ]]; then
    # Prefer filtered BAMs (*.filter.bam, like the untreated sample); if none
    # exist, fall back to plain *.bam (e.g. Celegans_Embryo_RNaseH_treated_S65.bam).
    PATTERN="$BAMDIR/*Embryo*[Rr][Nn][Aa][Ss][Ee]*[Hh]*treated*"
    mapfile -t CAND < <(ls $PATTERN.filter.bam 2>/dev/null | grep -vi "input")
    if [[ ${#CAND[@]} -eq 0 ]]; then
        mapfile -t CAND < <(ls $PATTERN.bam 2>/dev/null | grep -vi "input")
    fi
    if [[ ${#CAND[@]} -ne 1 ]]; then
        echo "ERROR: --treated auto found ${#CAND[@]} RNase H-treated embryo BAMs in $BAMDIR:" >&2
        printf '         %s\n' "${CAND[@]}" >&2
        echo "       Give one explicitly: --treated /path/to/treated.filter.bam" >&2
        exit 1
    fi
    TREATED="${CAND[0]}"
    [[ "$TREATED" == *.filter.bam ]] || \
        echo "[Note] treated BAM is not a .filter.bam — make sure it was filtered (MAPQ/duplicates) the same way as the untreated sample" >&2
fi

# Both BAMs must exist and be indexed (pysam needs the .bai)
for B in "$TREATED" "$SAMPLE"; do
    [[ -f "$B" ]] || { echo "ERROR: BAM not found: $B" >&2; exit 1; }
    if [[ ! -f "$B.bai" && ! -f "${B%.bam}.bai" ]]; then
        echo "[Info] indexing $(basename "$B")" >&2
        samtools index "$B"
    fi
done

if command -v bedToBigBed >/dev/null; then
    echo "[Check] bedToBigBed: $(command -v bedToBigBed)" >&2
else
    echo "[WARNING] bedToBigBed not found (looked for $BEDTOBIGBED and on PATH)." >&2
    echo "          The .bb file will NOT be made. Download it once — see BEDTOBIGBED in the Paths section." >&2
fi

mkdir -p "$OUTDIR"
echo "[Check] treated: $TREATED" >&2
echo "[Check] sample:  $SAMPLE" >&2
echo "[Check] fold=$FOLD  extend-fold=$EXTFOLD  win=$WIN  pad=$PAD  bigwig-bin=$BWBIN" >&2
echo "[Check] script last modified: $(date -r "$SCRIPT")" >&2

# ---------------------------- Run -------------------------------------------
"$PYTHON" "$SCRIPT" --treated "$TREATED" --sample "$SAMPLE" --genome "$GENOME" \
    --outdir "$OUTDIR" --fold "$FOLD" --extend-fold "$EXTFOLD" \
    --win "$WIN" --pad "$PAD" --bigwig-bin "$BWBIN"

# ---------------------------- Output summary --------------------------------
# Same tag the Python script uses: 10x  or  10x_ext3x
# (printf %g drops trailing zeros, matching Python's :g format, e.g. 10.0 -> 10)
TAG="$(printf '%g' "$FOLD")x"
[[ "${EXTFOLD,,}" != "none" ]] && TAG="${TAG}_ext$(printf '%g' "$EXTFOLD")x"
echo "[Check] outputs (tag $TAG):" >&2
ls -lh "$OUTDIR"/rnaseh_artifacts_"$TAG".* "$OUTDIR"/*_maskRH"$TAG"_*.bw 2>/dev/null >&2 || \
    echo "[WARNING] no outputs found with tag $TAG" >&2
echo "Job finished: $(date)" >&2
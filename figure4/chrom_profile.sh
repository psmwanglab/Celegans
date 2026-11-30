#!/bin/bash

#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J chrom_profile
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/chrom_profile_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/chrom_profile_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00

# =============================================================================
# chrom_profile.sh — SLURM wrapper for chrom_profile.py (C. elegans DRIP-seq)
#
# Usage (all options are optional, any order):
#   sbatch chrom_profile.sh                                  # everything, 20 kb track
#   sbatch chrom_profile.sh --window 50kb                    # change window size
#   sbatch chrom_profile.sh --window 10kb,20kb,100kb         # several sizes in one run
#   sbatch chrom_profile.sh --step plot --window 1mb         # replot; counts 1 Mb if new
#   sbatch chrom_profile.sh --bins 200                       # scaled profile, 200 bins/chromosome
#   sbatch chrom_profile.sh --bins 50,100,200 --window none  # several bin counts, no fixed track
#   sbatch chrom_profile.sh --agg log2mean                   # how bins are combined across chroms
#   sbatch chrom_profile.sh --mask-level 10,10ext3           # plain vs two-threshold mask
#   sbatch chrom_profile.sh --step plot --font-size 16       # bigger text, replot only
#
#   --step   all | analysis | plot          (default: all)
#   --bins   bins per chromosome, list ok   (default: 100;  range 10-10000; 'none' = skip)
#   --window size(s) with bp/kb/mb units    (default: 20kb; range 1kb-1mb;  'none' = skip)
#   --agg    mean | median | log2mean       (default: mean; scaled-bin profile only)
#   --formats png | png,svg | png,pdf | png,svg,pdf | all   (default: png,svg)
#   --font-size N   base font size in pt for all figure text (default: 12;
#            titles +1/+2 pt, tick numbers/legend -2 pt; range 6-30)
#   --mask-level none,5,10   masking level(s) = signal_filter --fold value(s).
#            10ext3 = two-threshold mask (signal_filter --fold 10 --extend-fold 3),
#            i.e. $OUTDIR/rnaseh_artifacts_10x_ext3x.bed
#            Uses $OUTDIR/rnaseh_artifacts_<level>x.bed for each level ('none' =
#            unmasked), runs the analysis once per level and adds an overlay plot
#            comparing the levels. Make each BED first: sbatch signal_filter.sh --fold N
#            Overrides --mask when given.
#   --mask   none | auto | /path/to/regions.bed   (default: none = no masking)
#            Regions to exclude, made by signal_filter.sh (run that first).
#            auto = $OUTDIR/rnaseh_artifacts_5x.bed if it exists, otherwise no mask.
#
#   With --step plot, any bin count / window size not yet counted is counted
#   automatically, so you never need to re-run the whole analysis for a new size.
#
# NOTE: SLURM does not create the Error/ folder for -e/-o. Create it once:
#   mkdir -p /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error
# =============================================================================

set -euo pipefail          # stop on any error, unset variable, or failed pipe

echo "Running script: chrom_profile.sh" >&2
echo "Job started: $(date)" >&2

# ---------------------------- Arguments -------------------------------------
STEP="all"                 # defaults
AGG="mean"
BINS="100"
WINDOW="20kb"
FORMATS="png,svg"          # project rule: every plot as PNG + SVG
FONTSIZE="12"              # base font size (pt)
MASK="none"                # default: no masking; use --mask /path/to.bed or --mask auto
MASK_LEVEL=""              # e.g. 5  or  none,5,10  or 10,10ext3 (empty = use --mask)

while [[ $# -gt 0 ]]; do
    case "$1" in
        --step)   STEP="${2:?--step needs a value}";   shift 2 ;;
        --agg)    AGG="${2:?--agg needs a value}";     shift 2 ;;
        --bins)   BINS="${2:?--bins needs a value}";   shift 2 ;;
        --window) WINDOW="${2:?--window needs a value}"; shift 2 ;;
        --formats) FORMATS="${2:?--formats needs a value}"; shift 2 ;;
        --font-size) FONTSIZE="${2:?--font-size needs a value}"; shift 2 ;;
        --mask)    MASK="${2:?--mask needs a value}";       shift 2 ;;
        --mask-level) MASK_LEVEL="${2:?--mask-level needs a value}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --step, --bins, --window, --agg, --formats, --font-size, --mask, --mask-level)" >&2; exit 1 ;;
    esac
done

# ---------------------------- Paths -----------------------------------------
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts/figure4
SCRIPT=$SCRIPT_DIR/chrom_profile.py
BAM=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
OUTDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/misfiles
PLOTDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/plot

module load anaconda3/

# The conda env's bin/ goes first on PATH so samtools is found (for indexing)
export PATH="$(dirname "$PYTHON"):$PATH"

# ---------------------------- Pre-flight checks -----------------------------
echo "[Check] step=$STEP  bins=$BINS  window=$WINDOW  agg=$AGG  formats=$FORMATS  font-size=$FONTSIZE" >&2


[[ "$STEP" =~ ^(analysis|plot|all)$ ]] || { echo "ERROR: step must be analysis|plot|all" >&2; exit 1; }
[[ "$AGG"  =~ ^(mean|median|log2mean)$ ]] || { echo "ERROR: agg must be mean|median|log2mean" >&2; exit 1; }
[[ "$FONTSIZE" =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: --font-size must be a number (pt)" >&2; exit 1; }
# e.g. 20kb  |  10kb,20kb,1mb  |  20000  (python does the detailed range check)
[[ "${FORMATS,,}" == "all" || "${FORMATS,,}" =~ ^(png|svg|pdf)(,(png|svg|pdf))*$ ]] || \
    { echo "ERROR: --formats '$FORMATS' not understood (e.g. png or png,svg)" >&2; exit 1; }
[[ "${BINS,,}" == "none" || "${BINS,,}" =~ ^[0-9]+(bins?)?(,[0-9]+(bins?)?)*$ ]] || \
    { echo "ERROR: --bins '$BINS' not understood (e.g. 100 or 50,100,200)" >&2; exit 1; }
[[ "${WINDOW,,}" == "none" || "${WINDOW,,}" =~ ^[0-9.]+(bp|kb|k|mb|m)?(,[0-9.]+(bp|kb|k|mb|m)?)*$ ]] || \
    { echo "ERROR: --window '$WINDOW' not understood (e.g. 20kb or 10kb,50kb)" >&2; exit 1; }

# --- Mask BED (from signal_filter.sh) ---
if [[ "${MASK,,}" == "auto" ]]; then
    if [[ -f "$OUTDIR/rnaseh_artifacts_5x.bed" ]]; then
        MASK="$OUTDIR/rnaseh_artifacts_5x.bed"
    else
        echo "[Check] no rnaseh_artifacts_5x.bed found — running WITHOUT mask (run signal_filter.sh first to mask)" >&2
        MASK="none"
    fi
fi
if [[ "${MASK,,}" != "none" ]]; then
    [[ -f "$MASK" ]] || { echo "ERROR: mask BED not found: $MASK" >&2; exit 1; }
    [[ "$MASK" == *.bed ]] || { echo "ERROR: --mask must be a .bed file (from signal_filter.sh)" >&2; exit 1; }
fi
echo "[Check] mask=$MASK" >&2

# --- Mask levels: check format and that every level's BED exists before starting ---
LEVEL_ARGS=()
if [[ -n "$MASK_LEVEL" ]]; then
    IFS=',' read -ra LV <<< "${MASK_LEVEL,,}"
    for L in "${LV[@]}"; do
        [[ "$L" == "none" ]] && continue
        # Accepted: 10 | 10x | 10ext3 | 10x_ext3x   (same rule as chrom_profile.py)
        if [[ "$L" =~ ^([0-9]+(\.[0-9]+)?)x?(_?ext([0-9]+(\.[0-9]+)?)x?)?$ ]]; then
            F=$(printf '%g' "${BASH_REMATCH[1]}")          # %g = Python's :g (10.0 -> 10)
            E="${BASH_REMATCH[4]}"
        else
            echo "ERROR: --mask-level '$L' not understood (e.g. 5, none,5,10 or 10ext3)" >&2; exit 1
        fi
        TAG="${F}x"; MAKE="sbatch signal_filter.sh --fold $F"
        if [[ -n "$E" ]]; then
            E=$(printf '%g' "$E")
            TAG="${TAG}_ext${E}x"; MAKE="$MAKE --extend-fold $E"
        fi
        BED="$OUTDIR/rnaseh_artifacts_${TAG}.bed"
        [[ -f "$BED" ]] || { echo "ERROR: mask $TAG needs $BED — run: $MAKE" >&2; exit 1; }
        echo "[Check] mask level $TAG: $BED" >&2
    done
    LEVEL_ARGS=(--mask-level "$MASK_LEVEL" --mask-dir "$OUTDIR")
fi

[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -f "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }

# Guard against running a stale copy: the current version uses pysam bin
# counting (read_chrom_sizes) and no longer imports pybedtools.
if ! grep -q "def set_font_size" "$SCRIPT" || grep -q "import pybedtools" "$SCRIPT"; then
    echo "ERROR: $SCRIPT is an OLD version (no --font-size support, or still uses pybedtools)." >&2
    echo "       Replace it with the latest chrom_profile.py and resubmit." >&2
    exit 1
fi

# BAM is checked for every step: --step plot may count a new window size
if true; then
    [[ -f "$BAM" ]] || { echo "ERROR: BAM not found: $BAM" >&2; exit 1; }
    # pysam's bam.count() needs an index; build it if missing
    if [[ ! -f "$BAM.bai" && ! -f "${BAM%.bam}.bai" ]]; then
        echo "[Info] No BAM index found — running samtools index" >&2
        command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH" >&2; exit 1; }
        samtools index "$BAM"
    fi
fi

mkdir -p "$OUTDIR" "$PLOTDIR"

# Show which file is actually being run (guards against stale HPC copies)
echo "[Check] script last modified: $(date -r "$SCRIPT")" >&2
echo "[Check] python: $("$PYTHON" --version 2>&1)" >&2

# ---------------------------- Run -------------------------------------------
"$PYTHON" "$SCRIPT" --step "$STEP" --bins "$BINS" --window "$WINDOW" --agg "$AGG" --formats "$FORMATS" \
    --font-size "$FONTSIZE" \
    --mask "$MASK" ${LEVEL_ARGS[@]+"${LEVEL_ARGS[@]}"}   # safe with set -u when empty

# ---------------------------- Output summary --------------------------------
if [[ "$STEP" != "analysis" ]]; then
    echo "[Check] plots written:" >&2
    ls -lh "$PLOTDIR"/chrom_profile_celegans_embryo_* >&2
fi

echo "Job finished: $(date)" >&2
#!/bin/bash

#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J validation_scatter
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/validation_scatter_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/validation_scatter_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00

# =============================================================================
# validation_scatter.sh — SLURM wrapper for validation_scatter.py
# Scatterplot: C. elegans embryo DRIP untreated (x) vs RNase H-treated (y).
#
# Usage (all options optional, any order):
#   sbatch validation_scatter.sh                          # DEFAULT: call peaks on the untreated sample
#                                                     #   (MACS3), count reads in those peaks for
#                                                     #   untreated + treated, scatterplot per peak
#   --peak-control rnaseh|none   control for peak calling: RNase H-treated BAM (default, as in the
#                                Ascaris script) or none. NOTE: with the RNase H control, peaks are
#                                selected for untreated > treated, so the scatter will lean that way
#                                by design; 'none' avoids this (peaks = enriched over background).
#   --peak-mode broad|narrow     MACS3 --broad (default, as Ascaris) or narrow peaks
#   --qvalue 0.05                MACS3 q-value cut-off (default 0.05)
#   --recall                     redo peak calling even if the peak file already exists
#   sbatch validation_scatter.sh --unit bins              # 1 kb genome-wide bins instead
#   sbatch validation_scatter.sh --bin 5kb                # other bin size (bp / kb / mb)
#   sbatch validation_scatter.sh --unit genes             # one point per gene body
#   sbatch validation_scatter.sh --unit both              # bins and genes
#   sbatch validation_scatter.sh --peaks /path/peaks.broadPeak
#                                                     # use an existing peak file (no peak calling)
#   --unit bins,genes,peaks                           # any combination
#   --norm rpk10m|cpm      rpk10m = reads per kb per 10M (default); cpm = reads per million per unit
#   --axes linear|log2     raw normalized values on linear axes (DEFAULT) or log2(value + 1) axes
#   --x untreated|treated  sample on the x-axis (DEFAULT untreated, as in the Ascaris plot;
#                          RNase H-sensitive units then fall BELOW the diagonal)
#   --style density|auto|hexbin|points
#                          density (DEFAULT) = every unit a point, coloured by local point density
#                          auto = points if <= 20,000 units, otherwise density hexagons
#   --hist                 add a log2(untreated/treated) histogram panel (default: scatter only;
#                          the numbers are always in the title and the log)
#   Ascaris-like look:  --unit peaks --peaks FILE --norm cpm --axes linear --x untreated --style points
#   --mask-level 10ext3 (DEFAULT) | 10 | 5 | none
#        reads inside misfiles/rnaseh_artifacts_<level>x.bed are removed from BOTH BAMs first
#        (10ext3 -> rnaseh_artifacts_10x_ext3x.bed, the two-threshold mask used by the other
#        figure-4 scripts). Masked BAMs saved in masked_bam/; peak calling AND read counting use
#        the masked BAMs. Outputs then go to the subfolder m<level>/ (e.g. m10ext3/). 'none' = original BAMs.
#   sbatch validation_scatter.sh --min-reads 20           # stricter noise filter (default 10)
#   sbatch validation_scatter.sh --formats all            # PNG + SVG + PDF (default PNG + SVG)
#   sbatch validation_scatter.sh --exclude '^21ur-,^mir-' # gene names removed (--unit genes)
#
# Outputs: analysis_output/validation_scatter/
#   m10ext3/masked_bam/<bam>_m10ext3.bam (+ .bai)  masked BAMs (reused if newer than BAM and mask)
#   m10ext3/peaks/celegans_embryo_untreated_m10ext3_rnasehctrl_broad_q0.05_peaks.broadPeak (+ MACS3 files, log)
#   celegans_embryo_validation_scatter_peaks_rnasehctrl_broad_q0.05_linear_xuntr.png / .tsv
#     (one row per peak; the tag changes with --peak-control / --peak-mode / --qvalue, so runs
#     don't overwrite, and a new --qvalue always calls new peaks)
#   celegans_embryo_validation_scatter_bins_1kb_linear_xuntr.png / .tsv
#   celegans_embryo_validation_scatter_genes_linear_xuntr.png / .tsv
#   File-name suffixes from the plot options: _cpm (--norm cpm), _linear (--axes linear, default),
#   _xuntr (--x untreated, default), _hist (--hist)
#   with --mask-level 10ext3 (default) everything is in the subfolder m10ext3/ (peaks in m10ext3/peaks/)
# =============================================================================

set -euo pipefail
echo "Running script: validation_scatter.sh" >&2
echo "Job started: $(date)" >&2

# ---------------------------- Paths (EDIT HERE) -----------------------------
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts/figure4
SCRIPT=$SCRIPT_DIR/validation_scatter.py
BAMDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/bamfiles
UNTREATED_BAM=$BAMDIR/Celegans_Embryo_Untreated_S66.filter.bam
TREATED_BAM=$BAMDIR/Celegans_Embryo_RNaseH_treated_S65.filter.bam
GENOME=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
MACS3=macs3                # MACS3 executable (name on PATH after the module load, or full path)
MACS3_MODULE=macs3/3.0.0a7         # module that provides macs3 ('module load $MACS3_MODULE'); "" = don't load
MACS_GSIZE=ce              # effective genome size: 'ce' = MACS preset for C. elegans (9e7)
GENE_FILE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/misc_files/ce11genes.sorted.bed
MASK_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/misfiles
OUTDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_output/validation_scatter

# ---------------------------- Arguments (defaults) --------------------------
UNIT="peaks"
BIN="1kb"
MASK_LEVEL="10ext3"        # artefact mask applied to the BAMs before peak calling ('none' = off);
                           # 10ext3 = rnaseh_artifacts_10x_ext3x.bed, the mask used by the other figure-4 scripts
MIN_READS="10"
FORMATS="png,svg"          # project rule: every plot as PNG + SVG
EXCLUDE='^21ur-'
PEAKS=""                   # existing peak file; empty = call peaks on the untreated BAM
PEAK_CONTROL="rnaseh"      # rnaseh | none
PEAK_MODE="broad"          # broad | narrow
QVALUE="0.05"
RECALL="no"
NORM="rpk10m"
AXES="linear"              # linear (default) | log2
XS="untreated"             # sample on the x-axis: untreated (default) | treated
STYLE="density"            # density | auto | hexbin | points
HIST_ARG=()                # --hist adds the log2-ratio histogram panel (default: scatter only)
while [[ $# -gt 0 ]]; do
    case "$1" in
        --unit)       UNIT="${2:?}";       shift 2 ;;
        --bin)        BIN="${2:?}";        shift 2 ;;
        --mask-level) MASK_LEVEL="${2:?}"; shift 2 ;;
        --min-reads)  MIN_READS="${2:?}";  shift 2 ;;
        --formats)    FORMATS="${2:?}";    shift 2 ;;
        --exclude)    EXCLUDE="${2:?}";    shift 2 ;;
        --peaks)      PEAKS="${2:?}";      shift 2 ;;
        --norm)       NORM="${2:?}";       shift 2 ;;
        --axes)       AXES="${2:?}";       shift 2 ;;
        --x)          XS="${2:?}";         shift 2 ;;
        --style)      STYLE="${2:?}";      shift 2 ;;
        --peak-control) PEAK_CONTROL="${2:?}"; shift 2 ;;
        --peak-mode)  PEAK_MODE="${2:?}";  shift 2 ;;
        --qvalue)     QVALUE="${2:?}";     shift 2 ;;
        --recall)     RECALL="yes";        shift 1 ;;
        --hist)       HIST_ARG=(--hist);   shift 1 ;;
        *) echo "ERROR: unknown option '$1' (use --unit --bin --peaks --peak-control --peak-mode --qvalue --recall --hist --norm --axes --x --style --mask-level --min-reads --formats --exclude)" >&2; exit 1 ;;
    esac
done

module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"

# ---------------------------- Pre-flight checks -----------------------------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -f "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }
grep -q "def point_density" "$SCRIPT" || \
    { echo "ERROR: $SCRIPT is an old version (no --style density) — replace it with the latest copy" >&2; exit 1; }
for F in "$UNTREATED_BAM" "$TREATED_BAM" "$GENOME"; do
    [[ -f "$F" ]] || { echo "ERROR: not found: $F" >&2; exit 1; }
done
for B in "$UNTREATED_BAM" "$TREATED_BAM"; do
    [[ -f "$B.bai" || -f "${B%.bam}.bai" ]] || { echo "[Info] indexing $B" >&2; samtools index "$B"; }
done
[[ "${UNIT,,}" == "both" || "${UNIT,,}" =~ ^(bins|genes|peaks)(,(bins|genes|peaks))*$ ]] || \
    { echo "ERROR: --unit: bins, genes, peaks (comma list) or both" >&2; exit 1; }
[[ "$NORM" =~ ^(rpk10m|cpm)$ ]]   || { echo "ERROR: --norm rpk10m|cpm" >&2; exit 1; }
[[ "$AXES" =~ ^(log2|linear)$ ]]  || { echo "ERROR: --axes log2|linear" >&2; exit 1; }
[[ "$XS" =~ ^(treated|untreated)$ ]] || { echo "ERROR: --x treated|untreated" >&2; exit 1; }
[[ "$STYLE" =~ ^(density|auto|hexbin|points)$ ]] || { echo "ERROR: --style density|auto|hexbin|points" >&2; exit 1; }
[[ "$PEAK_CONTROL" =~ ^(rnaseh|none)$ ]] || { echo "ERROR: --peak-control rnaseh|none" >&2; exit 1; }
[[ "$PEAK_MODE" =~ ^(broad|narrow)$ ]]    || { echo "ERROR: --peak-mode broad|narrow" >&2; exit 1; }
[[ "$QVALUE" =~ ^0?\.[0-9]+$ ]]           || { echo "ERROR: --qvalue must be like 0.05" >&2; exit 1; }
if [[ -n "$PEAKS" ]]; then
    [[ -f "$PEAKS" ]] || { echo "ERROR: peak file not found: $PEAKS" >&2; exit 1; }
fi
[[ "${BIN,,}" =~ ^[0-9]+(\.[0-9]+)?(bp|kb|mb)?$ ]] || { echo "ERROR: --bin '$BIN' not understood (e.g. 500bp, 1kb, 5kb)" >&2; exit 1; }
[[ "$MIN_READS" =~ ^[0-9]+$ ]] || { echo "ERROR: --min-reads must be a whole number" >&2; exit 1; }
[[ "${FORMATS,,}" == "all" || "${FORMATS,,}" =~ ^(png|svg|pdf)(,(png|svg|pdf))*$ ]] || \
    { echo "ERROR: --formats '$FORMATS' not understood" >&2; exit 1; }
if [[ "${UNIT,,}" == *genes* || "${UNIT,,}" == "both" ]]; then
    [[ -f "$GENE_FILE" ]] || { echo "ERROR: gene file not found: $GENE_FILE" >&2; exit 1; }
fi
MASK_BED=""
MTAG=""
if [[ "${MASK_LEVEL,,}" != "none" ]]; then
    # Accepted: 10 | 10x | 10ext3 | 10x_ext3x   (same rule as chrom_profile.sh / gene_profile.sh)
    if [[ "${MASK_LEVEL,,}" =~ ^([0-9]+(\.[0-9]+)?)x?(_?ext([0-9]+(\.[0-9]+)?)x?)?$ ]]; then
        F=$(printf '%g' "${BASH_REMATCH[1]}")          # %g = Python's :g (10.0 -> 10)
        E="${BASH_REMATCH[4]}"
    else
        echo "ERROR: --mask-level '$MASK_LEVEL' not understood (e.g. 10, 10ext3 or none)" >&2; exit 1
    fi
    TAG="${F}x"; LTAG="${F}"; MAKE="sbatch signal_filter.sh --fold $F"
    if [[ -n "$E" ]]; then
        E=$(printf '%g' "$E")
        TAG="${TAG}_ext${E}x"; LTAG="${LTAG}ext${E}"; MAKE="$MAKE --extend-fold $E"
    fi
    MASK_BED="$MASK_DIR/rnaseh_artifacts_${TAG}.bed"
    [[ -f "$MASK_BED" ]] || { echo "ERROR: $MASK_BED not found — run: $MAKE" >&2; exit 1; }
    echo "[Check] mask level $TAG: $MASK_BED" >&2
    MTAG="_m${LTAG}"            # e.g. _m10 or _m10ext3
    OUTDIR="$OUTDIR/m${LTAG}"   # masked results kept apart from unmasked ones
fi
mkdir -p "$OUTDIR"

# ---------------------------- 0. Mask the BAMs ------------------------------
# Keep only reads OUTSIDE the artefact regions: build the complement of the mask
# (genome minus masked intervals) and let samtools keep reads overlapping it.
if [[ -n "$MASK_BED" ]]; then
    MBAMDIR="$OUTDIR/masked_bam"; mkdir -p "$MBAMDIR"
    KEEP="$MBAMDIR/keep_outside_rnaseh_artifacts_${TAG}.bed"
    "$PYTHON" - "$MASK_BED" "$GENOME" "$KEEP" <<'PYEOF'
import sys, pandas as pd
mask, genome, out = sys.argv[1:]
sizes = pd.read_csv(genome, sep="\t", header=None, usecols=[0, 1], names=["c", "L"])
m = pd.read_csv(mask, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"], comment="#")
rows, masked = [], 0
for c, L in zip(sizes["c"], sizes["L"]):
    iv = m[m["c"] == c].sort_values("s")
    pos = 0
    for s, e in zip(iv["s"], iv["e"]):          # walk sorted intervals, emit the gaps between them
        s, e = max(int(s), 0), min(int(e), L)
        if s > pos:
            rows.append((c, pos, s))
        if e > pos:
            masked += e - max(s, pos); pos = e
    if pos < L:
        rows.append((c, pos, L))
pd.DataFrame(rows).to_csv(out, sep="\t", header=False, index=False)
tot = int(sizes["L"].sum())
print(f"[mask] {len(m):,d} masked regions = {masked:,d} bp ({100 * masked / tot:.2f}% of genome); "
      f"keep-BED: {len(rows):,d} intervals", file=sys.stderr)
PYEOF
    for V in UNTREATED_BAM TREATED_BAM; do
        IN="${!V}"; OUT="$MBAMDIR/$(basename "${IN%.bam}")${MTAG}.bam"
        if [[ -s "$OUT" && "$OUT" -nt "$MASK_BED" && "$OUT" -nt "$IN" ]]; then
            echo "[mask] using existing $OUT" >&2
        else
            samtools view -b -L "$KEEP" -o "$OUT" "$IN"
            samtools index "$OUT"
        fi
        # --- Validation: how many reads were removed
        N0=$(samtools idxstats "$IN" | awk '{s+=$3} END {print s}')
        N1=$(samtools idxstats "$OUT" | awk '{s+=$3} END {print s}')
        echo "[mask] $(basename "$IN"): $N0 -> $N1 mapped reads ($(awk -v a="$N0" -v b="$N1" 'BEGIN{printf "%.2f", 100*(a-b)/a}')% removed)" >&2
        printf -v "$V" '%s' "$OUT"           # use the masked BAM from here on
    done
fi
MASK_ARG="none"                    # masked BAMs already exclude the artefacts (no red overlay)

# ---------------------------- 1. Peak calling on the untreated sample --------
PEAK_ARGS=()
if [[ "${UNIT,,}" == *peaks* && -z "$PEAKS" ]]; then
    # run_macs3: load the module and run macs3 in the SAME subshell. A subshell keeps the
    # module's PATH/PYTHONPATH away from the conda Python used later in this script, and
    # 'module load' must not be piped (a pipe runs it in its own throw-away subshell).
    run_macs3 () {
        (
            set +eu                                   # module scripts can trip -e / -u
            if [[ -n "$MACS3_MODULE" ]]; then
                module load "$MACS3_MODULE" || { echo "ERROR: 'module load $MACS3_MODULE' failed" >&2; exit 1; }
            fi
            command -v "$MACS3" >/dev/null || { echo "ERROR: macs3 not on PATH after 'module load $MACS3_MODULE'" >&2; exit 1; }
            set -e
            "$MACS3" "$@"
        )
    }
    # --- Validation: macs3 starts (prints path + version)
    if ! MV=$(run_macs3 --version 2>&1); then
        echo "ERROR: could not run macs3:" >&2; echo "$MV" >&2
        echo "       Modules matching 'macs':" >&2
        (set +eu; module avail 2>&1 | grep -i macs >&2) || echo "       (none found)" >&2
        echo "       Set MACS3_MODULE= to the exact module name, MACS3= to a full path, or give --peaks FILE" >&2
        exit 1
    fi
    echo "[peaks] macs3 via module '$MACS3_MODULE': $MV" >&2
    PEAKDIR="$OUTDIR/peaks"
    mkdir -p "$PEAKDIR"
    PNAME="celegans_embryo_untreated${MTAG}_${PEAK_CONTROL}ctrl_${PEAK_MODE}_q${QVALUE}"
    EXT=$([[ "$PEAK_MODE" == broad ]] && echo broadPeak || echo narrowPeak)
    PEAKS="$PEAKDIR/${PNAME}_peaks.${EXT}"
    if [[ -s "$PEAKS" && "$RECALL" == "no" && "$PEAKS" -nt "$UNTREATED_BAM" ]]; then
        echo "[peaks] using existing $PEAKS (--recall to redo)" >&2
    else
        # single- or paired-end? (paired -> fragments from both mates, MACS3 -f BAMPE)
        NPAIR=$(samtools view -f 1 "$UNTREATED_BAM" 2>/dev/null | head -1000 | wc -l || true)
        FMT=$([[ "$NPAIR" -gt 0 ]] && echo BAMPE || echo BAM)
        CTRL=(); [[ "$PEAK_CONTROL" == "rnaseh" ]] && CTRL=(-c "$TREATED_BAM")
        BROAD=(); [[ "$PEAK_MODE" == "broad" ]] && BROAD=(--broad)
        echo "[peaks] MACS3: treatment=untreated control=$PEAK_CONTROL format=$FMT mode=$PEAK_MODE q=$QVALUE" >&2
        [[ "$PEAK_CONTROL" == "rnaseh" ]] && echo "[peaks] NOTE: RNase H control -> peaks are selected for untreated > treated" >&2
        run_macs3 callpeak -t "$UNTREATED_BAM" ${CTRL[@]+"${CTRL[@]}"} -f "$FMT" -g "$MACS_GSIZE" \
            -n "$PNAME" --outdir "$PEAKDIR" -q "$QVALUE" ${BROAD[@]+"${BROAD[@]}"} \
            2> "$PEAKDIR/${PNAME}_macs3.log" \
            || { echo "ERROR: MACS3 failed — see $PEAKDIR/${PNAME}_macs3.log" >&2; tail -20 "$PEAKDIR/${PNAME}_macs3.log" >&2; exit 1; }
    fi
    # --- Validation: peaks exist, report count and width
    [[ -s "$PEAKS" ]] || { echo "ERROR: no peaks written ($PEAKS) — try --qvalue 0.1 or --peak-control none" >&2; exit 1; }
    awk -v f="$PEAKS" '{n++; w+=$3-$2} END {printf "[peaks] %d peaks, mean width %.0f bp (%s)\n", n, w/n, f}' "$PEAKS" >&2
fi
if [[ -n "$PEAKS" ]]; then
    PEAK_ARGS=(--peaks "$PEAKS")
    # tag plot names with how the peaks were made (own file: its name without extension)
    if [[ -n "${PNAME:-}" ]]; then PEAK_ARGS+=(--peak-tag "${PEAK_CONTROL}ctrl_${PEAK_MODE}_q${QVALUE}")
    else PT=$(basename "$PEAKS"); PEAK_ARGS+=(--peak-tag "${PT%%.*}"); fi
fi

echo "[Check] untreated: $UNTREATED_BAM" >&2
echo "[Check] treated:   $TREATED_BAM" >&2
echo "[Check] peaks=${PEAKS:-none} (control for calling: $PEAK_CONTROL) norm=$NORM axes=$AXES x=$XS style=$STYLE" >&2
echo "[Check] unit=$UNIT bin=$BIN mask=$MASK_ARG min-reads=$MIN_READS formats=$FORMATS outdir=$OUTDIR" >&2
echo "[Check] script last modified: $(date -r "$SCRIPT")" >&2

# ---------------------------- Run -------------------------------------------
"$PYTHON" "$SCRIPT" --untreated "$UNTREATED_BAM" --treated "$TREATED_BAM" --genome "$GENOME" \
    --unit "$UNIT" --bin "$BIN" --genes "$GENE_FILE" --exclude "$EXCLUDE" \
    --min-reads "$MIN_READS" --mask "$MASK_ARG" --formats "$FORMATS" --outdir "$OUTDIR" \
    --norm "$NORM" --axes "$AXES" --x "$XS" --style "$STYLE" ${PEAK_ARGS[@]+"${PEAK_ARGS[@]}"} \
    ${HIST_ARG[@]+"${HIST_ARG[@]}"}

echo "[Check] outputs:" >&2
ls -lh "$OUTDIR" >&2
echo "Job finished: $(date)" >&2
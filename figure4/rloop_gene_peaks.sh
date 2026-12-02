#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J rloop_gene_peaks
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/rloop_gene_peaks_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/rloop_gene_peaks_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
# Resources: MACS3 on two C. elegans BAMs (~1 h at most on 1 core) + two BAMs read into
# 10 bp bins in Python (~1.6 GB per library); 16G leaves room for both.

# =============================================================================
# rloop_gene_peaks.sh — R-loop genes from MACS3 peaks + matched control genes
#   1. MACS3 callpeak: untreated DRIP = treatment (-t), RNase H-treated DRIP = control (-c),
#      so peaks are signal that RNase H removes. Broad mode by default (DRIP signal spans
#      kb-long restriction fragments); --narrow for narrow peaks with summits.
#   2. rloop_gene_peaks.py: mask filter, peaks -> genes, ranks, matched controls, figures.
# Run optimise_genes.sh first. Outputs in analysis_output/rloop_gene_peaks/
# Usage:
#   sbatch rloop_gene_peaks.sh                       # broad peaks, q < 0.05
#   sbatch rloop_gene_peaks.sh --narrow              # narrow peaks (with MACS3 summits)
#   sbatch rloop_gene_peaks.sh --q 0.01              # stricter q-value cut-off
#   sbatch rloop_gene_peaks.sh --extsize 1000        # single-end only: fragment length (bp)
#   sbatch rloop_gene_peaks.sh --caller threshold    # own caller (untreated vs RNase H, 500 bp
#                                                    # smoothing) for broad, low DRIP signal; no MACS3
#   sbatch rloop_gene_peaks.sh --ends annot          # annotated gene ends (default: opt = GRO-seq-optimised)
#   sbatch rloop_gene_peaks.sh --keep-dup all        # keep reads with identical starts
#   sbatch rloop_gene_peaks.sh --broad-cutoff 0.1    # broad mode: looser cut-off for extending
# For DRIP (restriction fragments, kb-long, many reads starting at the same cut site),
# broad, low enrichment is called better with e.g.:
#   sbatch rloop_gene_peaks.sh --extsize 1000 --keep-dup all --q 0.05 --broad-cutoff 0.1
# Every setting is in the output names, so runs with different settings do not overwrite.
#   sbatch rloop_gene_peaks.sh --promoter -500,1500 --terminal -1000,2000   # other regions (bp)
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE; same inputs as rloop_gene_rank.sh) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/rloop_gene_peaks.py
UNTREATED=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
TREATED=$CE/bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam
MASK=$CE/analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed
GENES=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv
OUT=$CE/analysis_output/rloop_gene_peaks/celegans_embryo_m10ext3
CHROM_SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
BEDTOBIGBED=/nfs/home/pmaharj1/UTK0146/Prabal/bin/bedToBigBed   # same copy as the other figure4 scripts

# ---------- arguments ----------
PROMOTER="-1000,2000"
TERMINAL="-2000,2000"
MODE=broad                                   # broad (default) or narrow
QVAL=0.05                                    # MACS3 q-value cut-off
EXTSIZE=250                                  # single-end: reads extended to this length (bp)
KEEPDUP=1                                    # 1 = one read per start position; all = keep all
BCUT=""                                      # broad-cutoff; empty = same as --q
ENDS=opt                                     # gene ends: opt (GRO-seq-optimised) or annot
CALLER=macs3                                 # peak caller: macs3 or threshold
while [[ $# -gt 0 ]]; do
    case "$1" in
        --promoter) PROMOTER="${2:?--promoter needs up,down in bp}"; shift 2 ;;
        --terminal) TERMINAL="${2:?--terminal needs up,down in bp}"; shift 2 ;;
        --narrow)   MODE=narrow; shift 1 ;;
        --q)        QVAL="${2:?--q needs a value, e.g. 0.01}"; shift 2 ;;
        --extsize)  EXTSIZE="${2:?--extsize needs bp, e.g. 250}"; shift 2 ;;
        --keep-dup) KEEPDUP="${2:?--keep-dup needs 1 or all}"; shift 2 ;;
        --broad-cutoff) BCUT="${2:?--broad-cutoff needs a value, e.g. 0.1}"; shift 2 ;;
        --ends)     ENDS="${2:?--ends needs opt or annot}"; shift 2 ;;
        --caller)   CALLER="${2:?--caller needs macs3 or threshold}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --promoter, --terminal, --narrow, --q, --extsize, --keep-dup, --broad-cutoff, --ends, --caller)" >&2; exit 1 ;;
    esac
done
[[ "$QVAL" =~ ^0?\.[0-9]+$ ]] || { echo "ERROR: --q must be a number below 1, e.g. 0.05 (got '$QVAL')" >&2; exit 1; }
[[ "$EXTSIZE" =~ ^[0-9]+$ ]] || { echo "ERROR: --extsize must be a whole number of bp" >&2; exit 1; }
[[ "$KEEPDUP" == 1 || "$KEEPDUP" == all ]] || { echo "ERROR: --keep-dup must be 1 or all" >&2; exit 1; }
[[ "$ENDS" == opt || "$ENDS" == annot ]] || { echo "ERROR: --ends must be opt or annot" >&2; exit 1; }
[[ "$CALLER" == macs3 || "$CALLER" == threshold ]] || { echo "ERROR: --caller must be macs3 or threshold" >&2; exit 1; }
BCUT=${BCUT:-$QVAL}
[[ "$BCUT" =~ ^0?\.[0-9]+$ ]] || { echo "ERROR: --broad-cutoff must be a number below 1" >&2; exit 1; }
for R in "$PROMOTER" "$TERMINAL"; do
    [[ "$R" =~ ^-?[0-9]+,-?[0-9]+$ ]] || { echo "ERROR: region '$R' must look like -1000,2000" >&2; exit 1; }
done

module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"
# MACS3 (only for --caller macs3): cluster module if there is one, else the conda env
if [[ "$CALLER" == macs3 ]]; then
    command -v macs3 >/dev/null || module load macs3 2>/dev/null || true
    command -v macs3 >/dev/null || { echo "ERROR: macs3 not found. Install it once into the env:" >&2
        echo "       $(dirname "$PYTHON")/pip install macs3" >&2; exit 1; }
    echo "[Check] $(macs3 --version 2>&1 | head -1)" >&2
fi

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -x "$BEDTOBIGBED" ]] || { echo "ERROR: bedToBigBed not found or not executable: $BEDTOBIGBED" >&2; exit 1; }
for F in "$SCRIPT" "$UNTREATED" "$TREATED" "$MASK" "$GENES" "$CHROM_SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
for COL in chrom gene strand TSS TES TSS_annot TES_annot gro_reads; do
    head -1 "$GENES" | tr '\t' '\n' | grep -qx "$COL" || { echo "ERROR: column $COL missing in $GENES (run optimise_genes.sh)" >&2; exit 1; }
done
for B in "$UNTREATED" "$TREATED"; do
    [[ -f "$B.bai" ]] || samtools index "$B"
done
mkdir -p "$(dirname "$OUT")"
# paired-end BAM? then MACS3 uses real fragment sizes (BAMPE); otherwise it models them (BAM)
if [[ $(samtools view -c -f 1 "$UNTREATED" chrI:1-2000000) -gt 0 ]]; then FMT=BAMPE; else FMT=BAM; fi
echo "[Check] inputs OK | MACS3 $MODE, q < $QVAL, format $FMT | promoter $PROMOTER | terminal $TERMINAL | output $OUT" >&2

# ---------- 1. MACS3 (skipped with --caller threshold) ----------
if [[ "$CALLER" == threshold ]]; then
    TAG=threshold
    PEAK_ARGS=(--caller threshold)
    echo "[1] --caller threshold: peaks are called inside rloop_gene_peaks.py (no MACS3)" >&2
else
# settings tag, e.g. broad_q0.05_b0.1_ext1000_dupall (used for the MACS3 folder and all outputs)
TAG=${MODE}_q${QVAL}
[[ "$MODE" == broad ]] && TAG+=_b${BCUT}
[[ "$FMT" == BAM ]] && TAG+=_ext${EXTSIZE}
TAG+=_dup${KEEPDUP}
MACSDIR=$(dirname "$OUT")/macs3_${TAG}
NAME=$(basename "$OUT")
EXTRA=()
[[ "$MODE" == broad ]] && EXTRA=(--broad --broad-cutoff "$BCUT")
# single-end: no fragment-size model. DRIP fragments come from restriction digestion, so
# the +/- strand shift MACS3 models for ChIP-seq is often absent and the model fails;
# reads are extended to a fixed length instead. Paired-end (BAMPE) uses real fragments.
[[ "$FMT" == BAM ]] && EXTRA+=(--nomodel --extsize "$EXTSIZE")
echo "[1] macs3 callpeak ($(date +%H:%M))" >&2
# -g ce : C. elegans effective genome size;  --keep-dup 1 : one read per position (PCR duplicates)
macs3 callpeak -t "$UNTREATED" -c "$TREATED" -f "$FMT" -g ce -n "$NAME" --outdir "$MACSDIR" \
    -q "$QVAL" --keep-dup "$KEEPDUP" ${EXTRA[@]+"${EXTRA[@]}"} 2> "$MACSDIR.log" || { echo "ERROR: macs3 failed — see $MACSDIR.log" >&2; tail -5 "$MACSDIR.log" >&2; exit 1; }
PEAKS=$MACSDIR/${NAME}_peaks.${MODE}Peak
# --- Validation: MACS3 wrote peaks
[[ -s "$PEAKS" ]] || { echo "ERROR: no peaks file $PEAKS (see $MACSDIR.log)" >&2; exit 1; }
echo "[Check] MACS3: $(wc -l < "$PEAKS") peaks in $PEAKS" >&2
grep -E "fragment size|tag size|total tags" "$MACSDIR.log" | head -6 >&2 || true
PEAK_ARGS=(--caller macs3 --peaks "$PEAKS")
fi

# ---------- 2. genes, ranks, controls, figures ----------
echo "[2] rloop_gene_peaks.py ($(date +%H:%M))" >&2
OUT=${OUT}_${TAG}_${ENDS}                     # outputs tagged by MACS3 settings + gene ends
"$PYTHON" "$SCRIPT" --untreated "$UNTREATED" --treated "$TREATED" --mask "$MASK" --genes "$GENES" \
    "${PEAK_ARGS[@]}" --out "$OUT" --promoter="$PROMOTER" --terminal="$TERMINAL" --ends "$ENDS"

# --- Validation: outputs exist
for F in "${OUT}_peaks.bed" "${OUT}_genes_all.tsv" "${OUT}_tss_only.bed" "${OUT}_tss_only_controls.bed" "${OUT}_summits.png"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done

# ---------- 3. peaks -> bigBed (genome browser track) ----------
# _peaks.bed columns: chrom start end name score . summit -log10q
#   score = MACS3 fold enrichment, or mean U'-T' (threshold caller; -log10q is '.')
# bigBed made as BED9 so the browser shows:
#   name   = peak name + fold enrichment + -log10 q   (seen when you click a peak)
#   score  = fold enrichment x 100, capped at 1000     (BED score must be a 0-1000 integer;
#            with useScore=1 stronger peaks are drawn darker)
#   thick  = summit +/- 50 bp                          (drawn as the thick part of the peak)
#   colour = teal
echo "[3] peaks -> bigBed ($(date +%H:%M))" >&2
BED9=$(mktemp)
trap 'rm -f "$BED9"' EXIT
LAB=FE; [[ "$CALLER" == threshold ]] && LAB=D     # label in the peak name: FE = fold enrichment, D = U'-T'
awk -F'\t' -v lab="$LAB" 'BEGIN{OFS="\t"} {
        sc = int($5 * 100); if (sc > 1000) sc = 1000
        ts = $7 - 50; if (ts < $2) ts = $2
        te = $7 + 50; if (te > $3) te = $3
        nm = $4 "_" lab sprintf("%.2f", $5); if ($8 != ".") nm = nm "_q" sprintf("%.1f", $8)
        print $1, $2, $3, nm, sc, ".", ts, te, "27,158,119"
    }' "${OUT}_peaks.bed" | LC_ALL=C sort -k1,1 -k2,2n > "$BED9"
# --- Validation: one BED9 line per peak, sorted
[[ $(wc -l < "$BED9") -eq $(wc -l < "${OUT}_peaks.bed") ]] || { echo "ERROR: line count changed making BED9" >&2; exit 1; }
SIZES=$(mktemp)
trap 'rm -f "$BED9" "$SIZES"' EXIT
cut -f1,2 "$CHROM_SIZES" | LC_ALL=C sort -k1,1 > "$SIZES"
"$BEDTOBIGBED" -type=bed9 "$BED9" "$SIZES" "${OUT}_peaks.bb"
[[ -s "${OUT}_peaks.bb" ]] || { echo "ERROR: ${OUT}_peaks.bb not written" >&2; exit 1; }
echo "[Check] ${OUT}_peaks.bb: $(wc -l < "$BED9") peaks ($(du -h "${OUT}_peaks.bb" | cut -f1))" >&2
echo "        UCSC track line: track type=bigBed name=\"Rloop_peaks_${TAG}\" itemRgb=on useScore=1 bigDataUrl=<URL>/$(basename "${OUT}_peaks.bb")" >&2
echo "Done: $(date)" >&2

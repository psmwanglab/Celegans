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
# Resources: two BAMs read into 10 bp bins in Python (~1.6 GB per library) plus 100 bp
# peak-calling bins; 16G leaves room. A --scan (81 settings) adds ~10-20 min.

# =============================================================================
# rloop_gene_peaks.sh — R-loop genes from peaks (untreated vs RNase H) + matched controls
#   Peaks are called inside rloop_gene_peaks.py with the threshold caller: untreated
#   signal must be >= 1 background unit above AND >= 2x the RNase H-treated signal,
#   after smoothing (see the .py header). Then: peaks -> genes, ranks, matched control
#   genes, summit histogram, TSS / TES profiles, and bigBeds of the peaks (_peaks.bb),
#   the selected R-loop genes coloured by class (_genes.bb) and their controls (_controls.bb).
# Run optimise_genes.sh first. Outputs in analysis_output/rloop_gene_peaks/
# Usage:
#   sbatch rloop_gene_peaks.sh --scan                # 1. try a grid of settings -> _scan.tsv
#   sbatch rloop_gene_peaks.sh                       # 2. run with the defaults ...
#   sbatch rloop_gene_peaks.sh --smooth 500 --gap 500 --min-len 500 --min-score 1.5   # ... or chosen settings
#   sbatch rloop_gene_peaks.sh --ends annot          # annotated gene ends (default: opt = GRO-seq-optimised)
#   sbatch rloop_gene_peaks.sh --promoter -500,1500 --terminal -1000,2000   # other gene regions (bp)
#   sbatch rloop_gene_peaks.sh --pie-promoter -1000,0 --pie-terminal 0,1000  # other location-pie windows
# Every setting is in the output names, so runs with different settings do not overwrite.
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE) ----------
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
REF_PEAKS=""   # optional BED of reference peaks for --scan (fraction recovered), e.g. an older peak set

# ---------- arguments (defaults = the .py defaults) ----------
PROMOTER="-1000,2000"
TERMINAL="-2000,2000"
PIE_PROMOTER="-500,500"                      # narrow windows for the location pie only
PIE_TERMINAL="-500,500"
ENDS=opt                                     # gene ends: opt (GRO-seq-optimised) or annot
SMOOTH=500                                   # bp averaged before testing (odd x 100)
GAP=500                                      # merge enriched stretches <= this far apart (bp)
MINLEN=500                                   # shortest peak kept (bp)
MINSCORE=1.5                                 # lowest mean U'-T' kept
MINDIFF=1                                    # bin rule: U'-T' >= this ...
MINRATIO=2                                   # ... and U' >= this x T'
SCAN=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --promoter)  PROMOTER="${2:?--promoter needs up,down in bp}"; shift 2 ;;
        --terminal)  TERMINAL="${2:?--terminal needs up,down in bp}"; shift 2 ;;
        --pie-promoter) PIE_PROMOTER="${2:?--pie-promoter needs up,down in bp}"; shift 2 ;;
        --pie-terminal) PIE_TERMINAL="${2:?--pie-terminal needs up,down in bp}"; shift 2 ;;
        --ends)      ENDS="${2:?--ends needs opt or annot}"; shift 2 ;;
        --smooth)    SMOOTH="${2:?--smooth needs bp}"; shift 2 ;;
        --gap)       GAP="${2:?--gap needs bp}"; shift 2 ;;
        --min-len)   MINLEN="${2:?--min-len needs bp}"; shift 2 ;;
        --min-score) MINSCORE="${2:?--min-score needs a number}"; shift 2 ;;
        --min-diff)  MINDIFF="${2:?--min-diff needs a number}"; shift 2 ;;
        --min-ratio) MINRATIO="${2:?--min-ratio needs a number}"; shift 2 ;;
        --scan)      SCAN=1; shift 1 ;;
        *) echo "ERROR: unknown option '$1' (use --promoter --terminal --pie-promoter --pie-terminal --ends --smooth --gap --min-len --min-score --min-diff --min-ratio --scan)" >&2; exit 1 ;;
    esac
done
# --- Validation: options have sensible forms (the .py checks the values again)
for R in "$PROMOTER" "$TERMINAL"; do
    [[ "$R" =~ ^-?[0-9]+,-?[0-9]+$ ]] || { echo "ERROR: region '$R' must look like -1000,2000" >&2; exit 1; }
done
[[ "$ENDS" == opt || "$ENDS" == annot ]] || { echo "ERROR: --ends must be opt or annot" >&2; exit 1; }
for V in "$SMOOTH" "$GAP" "$MINLEN"; do
    [[ "$V" =~ ^[0-9]+$ ]] || { echo "ERROR: --smooth / --gap / --min-len must be whole bp (got '$V')" >&2; exit 1; }
done
for V in "$MINSCORE" "$MINDIFF" "$MINRATIO"; do
    [[ "$V" =~ ^[0-9]*\.?[0-9]+$ ]] || { echo "ERROR: --min-score / --min-diff / --min-ratio must be numbers (got '$V')" >&2; exit 1; }
done

module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"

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

# settings tag in every output name, e.g. s500_g500_l500_sc1.5_d1_r2_opt
TAG=s${SMOOTH}_g${GAP}_l${MINLEN}_sc${MINSCORE}_d${MINDIFF}_r${MINRATIO}_${ENDS}
SETTINGS=(--smooth "$SMOOTH" --gap "$GAP" --min-len "$MINLEN" --min-score "$MINSCORE"
          --min-diff "$MINDIFF" --min-ratio "$MINRATIO")
COMMON=(--untreated "$UNTREATED" --treated "$TREATED" --mask "$MASK" --genes "$GENES"
        --promoter="$PROMOTER" --terminal="$TERMINAL" --ends "$ENDS"
        --pie-promoter="$PIE_PROMOTER" --pie-terminal="$PIE_TERMINAL")

# ---------- scan mode: try a grid of settings, then stop ----------
if [[ "$SCAN" == 1 ]]; then
    echo "[scan] grid of threshold settings ($(date +%H:%M)) -> ${OUT}_scan.tsv" >&2
    REF=()
    [[ -n "$REF_PEAKS" && -s "$REF_PEAKS" ]] && REF=(--ref-peaks "$REF_PEAKS")
    "$PYTHON" "$SCRIPT" "${COMMON[@]}" --out "$OUT" --scan ${REF[@]+"${REF[@]}"}
    [[ -s "${OUT}_scan.tsv" ]] || { echo "ERROR: ${OUT}_scan.tsv not written" >&2; exit 1; }
    echo "Done (scan): $(date)" >&2
    exit 0
fi

# ---------- 1. peaks, genes, ranks, controls, figures ----------
OUT=${OUT}_${TAG}
echo "[1] rloop_gene_peaks.py | $TAG ($(date +%H:%M))" >&2
"$PYTHON" "$SCRIPT" "${COMMON[@]}" "${SETTINGS[@]}" --out "$OUT"

# --- Validation: outputs exist
for F in "${OUT}_peaks.bed" "${OUT}_genes_all.tsv" "${OUT}_tss_only.bed" "${OUT}_tss_only_controls.bed" "${OUT}_summits.png"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done

# ---------- 2. peaks -> bigBed (genome browser track) ----------
# _peaks.bed columns: chrom start end name score(mean U'-T') . summit
# bigBed made as BED9 so the browser shows:
#   name   = peak name + D<mean U'-T'>                 (seen when you click a peak)
#   score  = mean U'-T' x 100, capped at 1000          (BED score must be a 0-1000 integer;
#            with useScore=1 stronger peaks are drawn darker)
#   thick  = summit +/- 50 bp                          (drawn as the thick part of the peak)
#   colour = teal
echo "[2] peaks -> bigBed ($(date +%H:%M))" >&2
BED9=$(mktemp); SIZES=$(mktemp)
trap 'rm -f "$BED9" "$SIZES"' EXIT
awk -F'\t' 'BEGIN{OFS="\t"} {
        sc = int($5 * 100); if (sc > 1000) sc = 1000
        ts = $7 - 50; if (ts < $2) ts = $2
        te = $7 + 50; if (te > $3) te = $3
        print $1, $2, $3, $4 "_D" sprintf("%.2f", $5), sc, ".", ts, te, "27,158,119"
    }' "${OUT}_peaks.bed" | LC_ALL=C sort -k1,1 -k2,2n > "$BED9"
# --- Validation: one BED9 line per peak
[[ $(wc -l < "$BED9") -eq $(wc -l < "${OUT}_peaks.bed") ]] || { echo "ERROR: line count changed making BED9" >&2; exit 1; }
cut -f1,2 "$CHROM_SIZES" | LC_ALL=C sort -k1,1 > "$SIZES"
"$BEDTOBIGBED" -type=bed9 "$BED9" "$SIZES" "${OUT}_peaks.bb"
[[ -s "${OUT}_peaks.bb" ]] || { echo "ERROR: ${OUT}_peaks.bb not written" >&2; exit 1; }
echo "[Check] ${OUT}_peaks.bb: $(wc -l < "$BED9") peaks ($(du -h "${OUT}_peaks.bb" | cut -f1))" >&2
echo "        UCSC track line: track type=bigBed name=\"Rloop_peaks_${TAG}\" itemRgb=on useScore=1 bigDataUrl=<URL>/$(basename "${OUT}_peaks.bb")" >&2

# ---------- 3. selected genes -> bigBed (genome browser tracks) ----------
# The Python step writes one BED6 per class (gene body TSS..TES, using the ends picked by --ends).
# Here they are joined into two BED9 tracks, coloured by class so one track shows them all:
#   <out>_genes.bb     R-loop genes:     tss_only = blue, tes_only = red, tss_tes_both = purple
#   <out>_controls.bb  matched controls: grey (a gene can be a control for more than one class,
#                                        so it can appear more than once)
#   name = gene|class (seen when you click a gene); thick part = whole gene; strand drawn as arrows
echo "[3] selected genes -> bigBed ($(date +%H:%M))" >&2
GENES9=$(mktemp); CTRL9=$(mktemp)
trap 'rm -f "$BED9" "$SIZES" "$GENES9" "$CTRL9"' EXIT

# to_bed9 <class> <colour> <BED6>: BED6 -> BED9; ends clipped to the chromosome size
# (bedToBigBed refuses features past a chromosome end)
to_bed9 () {
    awk -F'\t' -v cls="$1" -v rgb="$2" 'BEGIN{OFS="\t"}
        NR == FNR { size[$1] = $2; next }
        {
            s = $2; e = $3
            if (s < 0) s = 0
            if ($1 in size && e > size[$1]) e = size[$1]
            if (e > s) print $1, s, e, $4 "|" cls, 0, $6, s, e, rgb
        }' "$SIZES" "$3"
}
for CLS in tss_only tes_only tss_tes_both; do
    case $CLS in
        tss_only)     RGB="33,102,172"  ;;
        tes_only)     RGB="178,24,43"   ;;
        tss_tes_both) RGB="118,42,131"  ;;
    esac
    for F in "${OUT}_${CLS}.bed" "${OUT}_${CLS}_controls.bed"; do
        [[ -f "$F" ]] || { echo "ERROR: $F missing" >&2; exit 1; }
    done
    to_bed9 "$CLS" "$RGB"         "${OUT}_${CLS}.bed"          >> "$GENES9"
    to_bed9 "${CLS}_control" "150,150,150" "${OUT}_${CLS}_controls.bed" >> "$CTRL9"
    # --- Validation: per-class counts, and no genes lost to clipping
    N_IN=$(wc -l < "${OUT}_${CLS}.bed"); N_CTRL=$(wc -l < "${OUT}_${CLS}_controls.bed")
    echo "[Check] $CLS: $N_IN genes, $N_CTRL controls" >&2
done
for PAIR in "$GENES9:${OUT}_genes.bb" "$CTRL9:${OUT}_controls.bb"; do
    IN=${PAIR%%:*}; BB=${PAIR#*:}
    [[ -s "$IN" ]] || { echo "ERROR: no genes for $BB" >&2; exit 1; }
    LC_ALL=C sort -k1,1 -k2,2n -o "$IN" "$IN"
    "$BEDTOBIGBED" -type=bed9 "$IN" "$SIZES" "$BB"
    [[ -s "$BB" ]] || { echo "ERROR: $BB not written" >&2; exit 1; }
    echo "[Check] $BB: $(wc -l < "$IN") genes ($(du -h "$BB" | cut -f1))" >&2
    echo "        UCSC track line: track type=bigBed name=\"$(basename "$BB" .bb)\" itemRgb=on bigDataUrl=<URL>/$(basename "$BB")" >&2
done

echo "Done: $(date)" >&2

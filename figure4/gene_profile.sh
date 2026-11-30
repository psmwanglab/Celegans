#!/bin/bash

#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J gene_profile
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/gene_profile_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/gene_profile_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00

# =============================================================================
# gene_profile.sh — SLURM wrapper for gene_profile.py (R-loop signal across genes)
#
# Usage (all options optional, any order):
#   sbatch gene_profile.sh                           # unmasked, signal-based categories
#   sbatch gene_profile.sh --mask-level 5            # with rnaseh_artifacts_5x.bed
#   sbatch gene_profile.sh --mask-level none,5       # both, separate outputs
#   sbatch gene_profile.sh --mask-level 10ext3       # extended mask rnaseh_artifacts_10x_ext3x.bed
#                                                    #   (signal_filter.sh --fold 10 --extend-fold 3)
#   sbatch gene_profile.sh --mask-level 10,10ext3    # plain vs extended; labels _m10 / _m10ext3
#   sbatch gene_profile.sh --peaks /path/peaks.bed   # peak-based categories (like Ascaris)
#   sbatch gene_profile.sh --call-fold 3             # stricter signal-based call
#   sbatch gene_profile.sh --formats all             # PNG + SVG + PDF (default PNG + SVG)
#   sbatch gene_profile.sh --exclude '^21ur-,^mir-'  # gene names to remove (regex);
#                                                    # default '^21ur-' (21U-RNA/piRNA loci), 'none' = keep all
#   sbatch gene_profile.sh --hide all,promoter_terminal,extended_terminal,none
#        lines to leave off the metagene/TSS-TES plots (all, promoter_terminal, promoter,
#        terminal, gene_body, extended_promoter, extended_terminal, none); default shows all.
#        Plots get a _hide-... suffix; the profile TSVs still contain every group.
#        (--hide affects the metagene; the TSS/TES panels use the two options below)
#   --tss-groups promoter       lines in the TSS-centred panel (default: promoter)
#   --tes-groups terminal       lines in the TES-centred panel (default: terminal)
#        e.g. --tss-groups promoter,all,none --tes-groups terminal,all,none
#   --cat-plot pie|bar          category chart style (default: pie)
#
#   --tss annot|janes|groseq    gene ends:
#        annot  = gene file (default)
#        janes  = 5' end from Jänes et al. 2018 (TSS_FILE); outputs get _jtss
#        groseq = BOTH TSS and TES from rloop_gene_rank.sh (ENDS_FILE; ends from optimise_genes:
#                 TSS = Jänes where available, else GRO-seq; TES = GRO-seq);
#                 outputs get _gends. Promoter/terminal windows, metagene and TSS/TES
#                 profiles all use these ends, so they match the R-loop gene ranking.
#   --ends-file PATH            with --tss groseq: another <label>_genes_all.tsv
#                               (default ENDS_FILE below = the m10ext3 run)
#   --ends-require tss|tes|both with --tss groseq: only genes whose TSS / TES / both ends
#                               have source 'groseq' (default none = all genes); names get _req<x>.
#                               NOTE: Jänes-TSS genes have tss_source 'janes', so tss/both drop them
#   --tss-missing drop|keep     with --tss janes: drop (default) or keep genes lacking a Jänes TSS
#
#   --groups-from groseq        split genes by GRO-seq transcription level (silent/low/medium/high)
#                               from groseq_process.sh; 'groseq' = GROSEQ_GROUPS below, or give a path.
#                               Extra outputs: <label>_gro_meta, _gro_tsstes, _gro_box, _gro_cats
#                               + _gro_stats.tsv (Kruskal–Wallis across groups, Spearman vs RPKM)
#   --expr-groups high          GRO-seq groups drawn in _gro_meta / _gro_tsstes (default all four);
#                               e.g. high or silent,high; file names get _high / _silent-high.
#                               Turns on --groups-from groseq if not given. TSVs keep all groups.
#   --top-n 1000                TSS/TES plot of only the 1000 most transcribed genes (GRO-seq RPKM);
#                               turns on --groups-from groseq if not given.
#                               Outputs: <label>_gro_top1000_tsstes + _genes.tsv (ranked list)
#   --top-min-length 1000       with --top-n: rank only genes >= 1000 bp (file names get _min1kb)
#
# Outputs: analysis_output/gene_profile/  (every plot as PNG + SVG)
#   <label>_genes.tsv          one row per gene: window densities, folds, category
#   <label>_categories         genes per R-loop category (pie; --cat-plot bar for bars)
#   <label>_meta / .tsv        metagene: 2 kb | scaled gene body | 2 kb (+ plotted values)
#   <label>_tsstes / .tsv      +/-3 kb around TSS (promoter genes) and TES (terminal genes)
#   celegans_embryo_gends_ends_used.tsv   (--tss groseq) annotated vs GRO-seq ends per gene
#   <label> = celegans_embryo (no mask), celegans_embryo_m10 (mask level 10) or
#             celegans_embryo_m10ext3 (extended mask 10x_ext3x);
#             + _jtss / _gends (gene ends), + _pk (peaks) or _s3 (--call-fold 3)
#   Extra suffixes: _noA-PT-ET-N (lines hidden with --hide), _P-A_T-A (custom TSS/TES lines)
#   Codes: A all, PT promoter_terminal, P promoter, T terminal, B gene_body,
#          EP extended_promoter, ET extended_terminal, N none
# =============================================================================

set -euo pipefail
echo "Running script: gene_profile.sh" >&2
echo "Job started: $(date)" >&2

# ---------------------------- Paths (EDIT HERE) -----------------------------
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts/figure4
SCRIPT=$SCRIPT_DIR/gene_profile.py
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
BAM=$CE/bamfiles/Celegans_Embryo_Untreated_S66.filter.bam
# Gene locations (BED6+: chrom start end name score strand). A .gtf/.gtf.gz or
# refGene .bb also work, e.g. .../misc_files/ce11.refGene.gtf.gz
GENE_FILE="$CE/misc_files/ce11genes.sorted.bed"
# Experimental TSSs: Jänes et al. 2018 eLife, Figure 2—source data 1 (ce11 columns)
TSS_FILE=$CE/misc_files/elife-37344-fig2-data1-v2.txt
# GRO-seq-optimised TSS + TES per gene (rloop_gene_rank.sh output; --tss groseq)
ENDS_FILE=$CE/analysis_output/rloop_gene_rank/celegans_embryo_m10ext3_genes_all.tsv
MASK_DIR=$CE/analysis_output/misfiles
OUTDIR=$CE/analysis_output/gene_profile
GROSEQ_GROUPS=$CE/groseq/groseq_embryo_groups.tsv

# ---------------------------- Arguments (defaults) --------------------------
MASK_LEVEL="none"
PEAKS=""
CALL_FOLD="2"
FORMATS="png,svg"          # project rule: every plot as PNG + SVG
EXCLUDE='^21ur-'           # 21U-RNA (piRNA) loci removed by default
HIDE=""                    # e.g. all,promoter_terminal,extended_terminal,none
TSS_GROUPS="promoter"      # lines in the TSS-centred panel
TES_GROUPS="terminal"      # lines in the TES-centred panel
CAT_PLOT="pie"             # category chart: pie or bar
TSS="annot"                # annot | janes | groseq (GRO-seq TSS + TES from rloop_gene_rank)
TSS_MISSING="drop"         # with --tss janes: drop | keep genes without a Jänes TSS
ENDS_REQUIRE="none"        # with --tss groseq: none | tss | tes | both
GROUPS_FROM=""             # GRO-seq groups TSV (groseq_process.sh output); "" = off
EXPR_GROUPS="silent,low,medium,high"   # --expr-groups: GRO-seq groups drawn (e.g. high)
TOP_N="0"                  # --top-n N: TSS/TES plot of only the N most transcribed genes (0 = off)
TOP_MIN_LEN="0"            # --top-min-length bp: rank only genes at least this long

while [[ $# -gt 0 ]]; do
    case "$1" in
        --mask-level) MASK_LEVEL="${2:?}"; shift 2 ;;
        --peaks)      PEAKS="${2:?}";      shift 2 ;;
        --call-fold)  CALL_FOLD="${2:?}";  shift 2 ;;
        --formats)    FORMATS="${2:?}";    shift 2 ;;
        --exclude)    EXCLUDE="${2:?}";    shift 2 ;;
        --hide)       HIDE="${2:?}";       shift 2 ;;
        --tss-groups) TSS_GROUPS="${2:?}"; shift 2 ;;
        --tes-groups) TES_GROUPS="${2:?}"; shift 2 ;;
        --cat-plot)   CAT_PLOT="${2:?}";   shift 2 ;;
        --tss)        TSS="${2:?}";        shift 2 ;;
        --tss-missing) TSS_MISSING="${2:?}"; shift 2 ;;
        --ends-file)  ENDS_FILE="${2:?}";  shift 2 ;;
        --ends-require) ENDS_REQUIRE="${2:?}"; shift 2 ;;
        --groups-from) GROUPS_FROM="${2:?}"; shift 2 ;;
        --top-n)      TOP_N="${2:?}";      shift 2 ;;
        --expr-groups) EXPR_GROUPS="${2:?}"; shift 2 ;;
        --top-min-length) TOP_MIN_LEN="${2:?}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --mask-level --peaks --call-fold --formats --exclude --hide --tss-groups --tes-groups --cat-plot --tss --tss-missing --ends-file --ends-require --groups-from --expr-groups --top-n --top-min-length)" >&2; exit 1 ;;
    esac
done

module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"

# ---------------------------- Pre-flight checks -----------------------------
[[ -f "$GENE_FILE" ]] || { echo "ERROR: gene annotation not found: $GENE_FILE" >&2; exit 1; }
[[ "$TSS" =~ ^(annot|janes|groseq)$ ]] || { echo "ERROR: --tss must be annot, janes or groseq (grocap was removed)" >&2; exit 1; }
[[ "$TSS_MISSING" =~ ^(drop|keep)$ ]] || { echo "ERROR: --tss-missing must be drop or keep" >&2; exit 1; }
[[ "$ENDS_REQUIRE" =~ ^(none|tss|tes|both)$ ]] || { echo "ERROR: --ends-require must be none, tss, tes or both" >&2; exit 1; }
if [[ "$TSS" == "janes" ]]; then
    [[ -f "$TSS_FILE" ]] || { echo "ERROR: Jänes TSS file not found: $TSS_FILE" >&2; exit 1; }
fi
if [[ "$TSS" == "groseq" ]]; then
    [[ -s "$ENDS_FILE" ]] || { echo "ERROR: GRO-seq ends file not found: $ENDS_FILE — run: sbatch rloop_gene_rank.sh" >&2; exit 1; }
    echo "[Check] GRO-seq TSS/TES: $ENDS_FILE ($(date -r "$ENDS_FILE" '+%F %T'))" >&2
    # warn if the ends were made with a different mask than this run uses
    case "$ENDS_FILE" in *_m10ext3_*) [[ ",${MASK_LEVEL,,}," == *",10ext3,"* ]] || \
        echo "[Info] ENDS_FILE is from the m10ext3 run but --mask-level is '$MASK_LEVEL' (ends only depend on GRO-seq, so this is fine)" >&2 ;; esac
elif [[ "$ENDS_REQUIRE" != "none" ]]; then
    echo "ERROR: --ends-require only works with --tss groseq" >&2; exit 1
fi
[[ -x "$PYTHON" ]]  || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
[[ -f "$SCRIPT" ]]  || { echo "ERROR: script not found: $SCRIPT" >&2; exit 1; }
# stale-copy guard: the current script has the GRO-seq ends option
grep -q "def apply_optimised_ends" "$SCRIPT" || \
    { echo "ERROR: $SCRIPT is an old version (no --tss groseq) — replace it with the latest copy" >&2; exit 1; }
[[ -f "$BAM" ]]     || { echo "ERROR: BAM not found: $BAM" >&2; exit 1; }
[[ -f "$BAM.bai" || -f "${BAM%.bam}.bai" ]] || { echo "[Info] indexing BAM" >&2; samtools index "$BAM"; }
[[ "$CALL_FOLD" =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: --call-fold must be a number" >&2; exit 1; }
[[ "${FORMATS,,}" == "all" || "${FORMATS,,}" =~ ^(png|svg|pdf)(,(png|svg|pdf))*$ ]] || \
    { echo "ERROR: --formats '$FORMATS' not understood" >&2; exit 1; }
IFS=',' read -ra LV <<< "${MASK_LEVEL,,}"
for L in "${LV[@]}"; do
    [[ "$L" == "none" ]] && continue
    # Accepted: 10 | 10x | 10ext3 | 10x_ext3x   (same rule as gene_profile.py)
    if [[ "$L" =~ ^([0-9]+(\.[0-9]+)?)x?(_?ext([0-9]+(\.[0-9]+)?)x?)?$ ]]; then
        F=$(printf '%g' "${BASH_REMATCH[1]}"); E="${BASH_REMATCH[4]}"
    else
        echo "ERROR: --mask-level '$L' not understood (e.g. 5, none,5 or 10ext3)" >&2; exit 1
    fi
    TAG="${F}x"; MAKE="sbatch signal_filter.sh --fold $F"
    if [[ -n "$E" ]]; then E=$(printf '%g' "$E"); TAG="${TAG}_ext${E}x"; MAKE="$MAKE --extend-fold $E"; fi
    [[ -f "$MASK_DIR/rnaseh_artifacts_${TAG}.bed" ]] || \
        { echo "ERROR: mask $TAG needs $MASK_DIR/rnaseh_artifacts_${TAG}.bed — run: $MAKE" >&2; exit 1; }
    echo "[Check] mask $TAG: $MASK_DIR/rnaseh_artifacts_${TAG}.bed" >&2
done
[[ "$TOP_N" =~ ^[0-9]+$ ]] || { echo "ERROR: --top-n must be a whole number" >&2; exit 1; }
[[ "$TOP_MIN_LEN" =~ ^[0-9]+$ ]] || { echo "ERROR: --top-min-length must be a whole number (bp)" >&2; exit 1; }
# --top-n needs GRO-seq ranks: use the default groups file if none was given
if [[ "$TOP_N" -gt 0 && -z "$GROUPS_FROM" ]]; then
    GROUPS_FROM="groseq"
    echo "[Info] --top-n uses GRO-seq ranks -> --groups-from groseq" >&2
fi
if [[ "$EXPR_GROUPS" != "silent,low,medium,high" && -z "$GROUPS_FROM" ]]; then
    GROUPS_FROM="groseq"
    echo "[Info] --expr-groups needs GRO-seq groups -> --groups-from groseq" >&2
fi
GROUP_ARGS=()
if [[ -n "$GROUPS_FROM" ]]; then
    [[ "$GROUPS_FROM" == "groseq" ]] && GROUPS_FROM="$GROSEQ_GROUPS"     # shortcut
    [[ -f "$GROUPS_FROM" ]] || { echo "ERROR: --groups-from file not found: $GROUPS_FROM (run groseq_process.sh --step counts)" >&2; exit 1; }
    GROUP_ARGS=(--groups-from "$GROUPS_FROM" --expr-groups "$EXPR_GROUPS" --top-n "$TOP_N" --top-min-length "$TOP_MIN_LEN")
fi
PEAK_ARGS=()
if [[ -n "$PEAKS" ]]; then
    [[ -f "$PEAKS" ]] || { echo "ERROR: --peaks file not found: $PEAKS" >&2; exit 1; }
    PEAK_ARGS=(--peaks "$PEAKS")
fi
mkdir -p "$OUTDIR"

echo "[Check] genes: $GENE_FILE" >&2
echo "[Check] BAM:   $BAM" >&2
echo "[Check] mask-level=$MASK_LEVEL  peaks=${PEAKS:-none}  call-fold=$CALL_FOLD  formats=$FORMATS  exclude=$EXCLUDE  hide=${HIDE:-none}  tss-groups=$TSS_GROUPS  tes-groups=$TES_GROUPS  cat-plot=$CAT_PLOT  tss=$TSS (janes missing: $TSS_MISSING; groseq require: $ENDS_REQUIRE)  groups-from=${GROUPS_FROM:-none}  top-n=$TOP_N (min ${TOP_MIN_LEN} bp)" >&2
echo "[Check] script last modified: $(date -r "$SCRIPT")" >&2

# ---------------------------- Run -------------------------------------------
"$PYTHON" "$SCRIPT" --genes "$GENE_FILE" --bam "$BAM" --mask-level "$MASK_LEVEL" \
    --mask-dir "$MASK_DIR" --call-fold "$CALL_FOLD" --formats "$FORMATS" \
    --outdir "$OUTDIR" --exclude "$EXCLUDE" --hide "$HIDE" --tss-groups "$TSS_GROUPS" \
    --tes-groups "$TES_GROUPS" --cat-plot "$CAT_PLOT" --tss "$TSS" --tss-file "$TSS_FILE" \
    --tss-missing "$TSS_MISSING" --ends-file "$ENDS_FILE" --ends-require "$ENDS_REQUIRE" \
    ${PEAK_ARGS[@]+"${PEAK_ARGS[@]}"} ${GROUP_ARGS[@]+"${GROUP_ARGS[@]}"}

echo "[Check] outputs:" >&2
ls -lh "$OUTDIR" >&2
echo "Job finished: $(date)" >&2
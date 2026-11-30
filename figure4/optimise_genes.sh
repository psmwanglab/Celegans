#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J optimise_genes
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/optimise_genes_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/optimise_genes_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00

# optimise_genes.sh — gene locations with Jänes TSS (fallback GRO-seq) and GRO-seq TES
# Outputs (same gene set in all: chrI-V/X, no 21ur-/mir-, one per name):
#   <OUT>.tsv                    all columns (ends, sources, shifts, GRO-seq reads)
#   <OUT>.bed                    optimised genes (BED6)
#   <OUT>_annotated.bed / .bb    annotated gene ends
#   <OUT>_janes.bed / .bb        genes with a Jänes TSS: Jänes TSS -> annotated TES
#   <OUT>_optimised.bed / .bb    optimised: TSS (Jänes/GRO-seq/annot) -> TES (GRO-seq/annot)
set -euo pipefail

CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT=$CE/analysis_script/newscripts/figure4/optimise_genes.py
GENES=$CE/misc_files/ce11genes.sorted.bed
JANES=$CE/misc_files/elife-37344-fig2-data1-v2.txt
GROSEQ=$CE/groseq/bam/SRR639126.bam
OUT=$CE/analysis_output/optimised_genes/celegans_embryo_genes_opt
CHROM_SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
UCSC=/nfs/home/pmaharj1/UTK0146/Prabal/bin   # folder with bedToBigBed (downloaded here if missing)

# conda env bin/ first on PATH so samtools is found (same setup as the other wrappers)
module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH (looked in $(dirname "$PYTHON"))" >&2; exit 1; }

# check inputs exist before running
for F in "$SCRIPT" "$GENES" "$JANES" "$GROSEQ" "$CHROM_SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found: $F" >&2; exit 1; }
done
[[ -f "$GROSEQ.bai" ]] || samtools index "$GROSEQ"
mkdir -p "$(dirname "$OUT")"

# 1. .tsv + .bed (optimised genes)
"$PYTHON" "$SCRIPT" --genes "$GENES" --janes "$JANES" --groseq "$GROSEQ" --out "$OUT"

# 2. three BED6 files from the .tsv
#    .tsv columns: 1 chrom 2 start 3 end 4 gene 5 strand 6 TSS 7 TES 8 TSS_annot 9 TES_annot 10 tss_source
awk -F'\t' -v OFS='\t' -v out="$OUT" '
    NR == 1 { next }                                              # skip header
    function bed(file, a, b) {                                    # write one BED6 line (start < end)
        lo = (a < b) ? a : b; hi = (a < b) ? b : a
        if (hi > lo) print $1, lo, hi, $4, 0, $5 > file
    }
    {
        bed(out "_annotated.bed", $8, $9)                         # annotated TSS -> annotated TES
        if ($10 == "janes") bed(out "_janes.bed", $6, $9)         # Jänes TSS -> annotated TES
        bed(out "_optimised.bed", $6, $7)                         # optimised TSS -> optimised TES
    }' "$OUT.tsv"

# 3. BED -> bigBed
export PATH="$UCSC:$PATH"
if ! command -v bedToBigBed >/dev/null; then
    mkdir -p "$UCSC"
    wget -q -O "$UCSC/bedToBigBed" https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedToBigBed \
        && chmod +x "$UCSC/bedToBigBed" \
        || { echo "ERROR: no bedToBigBed (no internet here?). Download it on a login node into $UCSC" >&2; exit 1; }
fi
cut -f1,2 "$CHROM_SIZES" | LC_ALL=C sort -k1,1 > "$OUT.chrom.sizes"        # bedToBigBed needs it sorted
for T in annotated janes optimised; do
    BED="${OUT}_$T.bed"
    LC_ALL=C sort -k1,1 -k2,2n "$BED" -o "$BED"                              # ... and the BED sorted
    bedToBigBed -type=bed6 "$BED" "$OUT.chrom.sizes" "${OUT}_$T.bb"
    # check: bigBed written; report the number of genes
    [[ -s "${OUT}_$T.bb" ]] || { echo "ERROR: ${OUT}_$T.bb not written" >&2; exit 1; }
    echo "[Check] $T: $(wc -l < "$BED") genes -> ${OUT}_$T.bb" >&2
done
rm "$OUT.chrom.sizes"

# check: annotated and optimised tracks hold the same genes; Jänes is a subset
N_ANN=$(wc -l < "${OUT}_annotated.bed"); N_OPT=$(wc -l < "${OUT}_optimised.bed"); N_JAN=$(wc -l < "${OUT}_janes.bed")
[[ "$N_ANN" -eq "$N_OPT" ]] || echo "WARNING: annotated ($N_ANN) and optimised ($N_OPT) gene counts differ" >&2
[[ "$N_JAN" -le "$N_ANN" ]] || echo "WARNING: more Jänes genes ($N_JAN) than annotated ($N_ANN)" >&2
echo "Done: $(dirname "$OUT")" >&2

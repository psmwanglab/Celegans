#!/bin/bash
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J snp_diversity
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/snp_diversity_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/snp_diversity_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=8G
#SBATCH --time=03:00:00
# Resources: bcftools streams the multi-GB VCF once (4 threads for decompression);
# the SNP table (4 columns, a few million lines) needs < 2 GB in Python. 3 h is generous.

# =============================================================================
# snp_diversity.sh — species-wide SNP diversity of C. elegans (CaeNDR wild isolates)
#   1. bcftools: biallelic SNPs that PASS filters -> CHROM POS AC AN table
#   2. snp_diversity.py: segregating sites and pi in 10 kb windows (bedGraphs)
#   3. snp_density.py (x2): 100-bin profiles + plots, same bins as chrom_profile /
#      gc_content, for segregating sites (per 100 kb) and pi (per kb)
# Run on a COMPUTE node (sbatch); download the VCF first on a login node:
#   cd $CE/snp_data && wget <CaeNDR hard-filter isotype VCF URL> (see VCF below)
# Usage:
#   sbatch snp_diversity.sh                  # 15 kb windows (default)
#   sbatch snp_diversity.sh --window 10000   # other window size, in bp (whole kb)
# Window = the small fixed windows SNPs are counted in (bedGraph); the 100-bin
# chromosome profile is then built from these windows, as before.
# =============================================================================
set -euo pipefail
echo "Job started: $(date) | Node: $(hostname) | Job ID: ${SLURM_JOB_ID:-not_slurm}" >&2

# ---------- paths (EDIT HERE) ----------
CE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPTS=$CE/analysis_script/newscripts/figure4
VCF=$CE/snp_data/WI.20261101.hard-filter.isotype.vcf.gz     # CaeNDR release 20261101 (WS283)
SIZES=/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11.chrom.size
LABEL=WI_20261101                                           # all wild isotypes, CaeNDR release
OUTDIR=$CE/analysis_output/snp_diversity
THREADS=${SLURM_NTASKS_PER_NODE:-4}

# ---------- arguments ----------
WINDOW=15000                                # window size in bp
while [[ $# -gt 0 ]]; do
    case "$1" in
        --window) WINDOW="${2:?--window needs a number of bp, e.g. 15000}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --window)" >&2; exit 1 ;;
    esac
done
# --- Validation: whole kb between 1 and 1000 kb (file names use kb)
[[ "$WINDOW" =~ ^[0-9]+$ ]] && (( WINDOW >= 1000 && WINDOW <= 1000000 && WINDOW % 1000 == 0 )) \
    || { echo "ERROR: --window must be whole kb in bp, 1000-1000000 (got '$WINDOW')" >&2; exit 1; }
WTAG=$((WINDOW / 1000))kb                   # e.g. 15kb, used in file names

module load bcftools/1.19-gcc
echo "[Check] $(bcftools --version | head -1)" >&2

# ---------- checks before running ----------
[[ -x "$PYTHON" ]] || { echo "ERROR: python not found: $PYTHON" >&2; exit 1; }
for F in "$SCRIPTS/snp_diversity.py" "$SCRIPTS/snp_density.py" "$VCF" "$SIZES"; do
    [[ -s "$F" ]] || { echo "ERROR: not found or empty: $F" >&2; exit 1; }
done
# the VCF needs an index for bcftools to read it by region; make one if missing
[[ -f "$VCF.tbi" || -f "$VCF.csi" ]] || { echo "[Info] indexing $VCF" >&2; bcftools index -t "$VCF"; }
mkdir -p "$OUTDIR"
NSTRAINS=$(bcftools query -l "$VCF" | wc -l)
echo "[Check] VCF $VCF | $NSTRAINS strains | chromosomes: $(bcftools index -s "$VCF" | cut -f1 | tr '\n' ' ')" >&2

# ---------- 1. SNP table: CHROM POS AC AN ----------
# -v snps -m2 -M2 : SNPs with exactly two alleles;  -f PASS : sites that passed filters
# +fill-tags      : recompute AC and AN from the genotypes (missing calls not counted)
TABLE=$OUTDIR/${LABEL}_snps_AC_AN.tsv.gz
if [[ -s "$TABLE" ]]; then
    echo "[skip] $TABLE exists (delete it to remake)" >&2
else
    echo "[1] bcftools -> $TABLE ($(date +%H:%M))" >&2
    bcftools view --threads "$THREADS" -v snps -m2 -M2 -f PASS -Ou "$VCF" \
        | bcftools +fill-tags -Ou -- -t AC,AN \
        | bcftools query -f '%CHROM\t%POS\t%INFO/AC\t%INFO/AN\n' \
        | gzip > "$TABLE"
fi
# --- Validation: table is not empty; show the first lines and the size
# NOTE: 'zcat | head' stops zcat early (SIGPIPE); with 'set -o pipefail' that would end
# the job silently, so these preview pipes are wrapped in '|| true'.
N_SNPS=$(zcat "$TABLE" | wc -l)
[[ "$N_SNPS" -gt 0 ]] || { echo "ERROR: $TABLE is empty" >&2; exit 1; }
echo "[Check] $N_SNPS SNPs in the table; first lines:" >&2
{ zcat "$TABLE" | head -3 >&2; } || true

# ---------- 2. windows: segregating sites and pi ----------
echo "[2] snp_diversity.py ($(date +%H:%M))" >&2
"$PYTHON" "$SCRIPTS/snp_diversity.py" --table "$TABLE" --sizes "$SIZES" --out "$OUTDIR/$LABEL" --window "$WINDOW"

# ---------- 3. 100-bin profiles (same bins as chrom_profile / gc_content) ----------
echo "[3] 100-bin profiles ($(date +%H:%M))" >&2
"$PYTHON" "$SCRIPTS/snp_density.py" --bedgraph "$OUTDIR/${LABEL}_segsites_${WTAG}.bedgraph" --sizes "$SIZES" \
    --out "$OUTDIR/${LABEL}_segsites_${WTAG}" --label "Segregating sites, $NSTRAINS wild strains" \
    --measure "Segregating sites" --per 100000
"$PYTHON" "$SCRIPTS/snp_density.py" --bedgraph "$OUTDIR/${LABEL}_pi_${WTAG}.bedgraph" --sizes "$SIZES" \
    --out "$OUTDIR/${LABEL}_pi_${WTAG}" --label "Nucleotide diversity (pi), $NSTRAINS wild strains" \
    --measure "Pairwise differences" --per 1000

# --- Validation: outputs exist
for F in "$OUTDIR/${LABEL}_segsites_${WTAG}_bins100.png" "$OUTDIR/${LABEL}_pi_${WTAG}_bins100.png" \
         "$OUTDIR/${LABEL}_pi_${WTAG}_bins100.tsv"; do
    [[ -s "$F" ]] || { echo "ERROR: $F not written" >&2; exit 1; }
done
echo "Done: $(date)" >&2

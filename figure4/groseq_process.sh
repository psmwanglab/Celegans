#!/bin/bash

#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -J groseq
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/groseq_%j.error
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/Error/groseq_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00

# =============================================================================
# groseq_process.sh — C. elegans embryo GRO-seq (Kruesi et al. 2013, eLife 2:e00808)
#
# Steps (run in this order):
#   1. download : FASTQ from ENA (SRR IDs only; skip if RUNS is a folder) -> LOGIN NODE:
#                                                       bash groseq_process.sh --step download
#   2. process  : trim -> align to ce11 -> BAM       -> sbatch groseq_process.sh --step process
#   3. counts   : per-gene sense counts, RPKM, groups -> sbatch groseq_process.sh --step counts
#   (--step all = process + counts; download never runs in SLURM)
#   Gene TSSs/TESs are refined by optimise_genes.py (TSS: Jänes et al. 2018 first, else the
#   GRO-seq walk; TES: GRO-seq walk) using the BAM made here (no GRO-cap needed).
#
# Trimming follows the paper's Methods: adapters TGGAATTCTCGGGTGCCAAGG and poly-A,
# overlap >= 15, error 0.1, keep reads >= 30 nt, then trim to 30 nt. The paper
# aligned uniquely with bowtie to WS230; here reads are aligned to ce11 with
# bowtie2 and only MAPQ >= 10 (≈ unique) reads are counted (in groseq_counts.py).
#
# Outputs (OUTDIR):
#   fastq/<SRR>.fastq.gz (SRR inputs only), trimmed/<sample>.trim.fastq.gz, bam/<sample>.bam(.bai)
#   groseq_embryo_genes.tsv   per-gene sense/antisense counts, RPKM per replicate, group
#   groseq_embryo_groups.tsv  gene / group (silent, low, medium, high) / mean RPKM
# =============================================================================

set -euo pipefail
echo "Running script: groseq_process.sh" >&2
echo "Job started: $(date)" >&2

# ---------------------------- Paths / settings (EDIT HERE) -------------------
PYTHON=/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
SCRIPT_DIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts/figure4
COUNT_SCRIPT=$SCRIPT_DIR/groseq_counts.py
OUTDIR=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/groseq
GENE_FILE=/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/misc_files/ce11genes.sorted.bed

# N2 EMBRYO GRO-seq input — one replicate per FASTQ. Each entry can be:
#   a DIRECTORY  -> every *.fastq.gz / *.fq.gz / *.fastq / *.fq inside it is used
#   a FASTQ file -> used as is
#   an SRR ID    -> downloaded from ENA with --step download (wild-type N2 embryo only, GSE43084)
# Mixing is allowed. Sample names = file names without the .fastq(.gz) ending.
# Put ONLY the N2 embryo replicates in the folder (not sdc-2/RNAi, L1 or L3).
RUNS=(SRR639126)                       # e.g. RUNS=( /nfs/.../groseq/raw_fastq )  or  RUNS=( SRR639126 SRR6391xx )

# ce11 bowtie2 index. Either:
#   the index PREFIX (path + base name, without .1.bt2), e.g. /nfs/.../genome/C.elegans/ce11
#   or a FOLDER: the script then looks inside (2 levels deep) for one *.1.bt2(l) index;
#   if there is none but exactly one genome FASTA (*.fa, *.fasta, *.fa.gz, *.fasta.gz),
#   it builds an index from it into $OUTDIR/bt2_index/ (~10-20 min, done once).
BT2_INDEX="/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/ce11"

THREADS=${SLURM_NTASKS_PER_NODE:-8}

# ---------------------------- Arguments --------------------------------------
STEP="all"
EXCLUDE='^21ur-'
while [[ $# -gt 0 ]]; do
    case "$1" in
        --step)    STEP="${2:?}";    shift 2 ;;
        --exclude) EXCLUDE="${2:?}"; shift 2 ;;
        *) echo "ERROR: unknown option '$1' (use --step download|process|counts|all, --exclude)" >&2; exit 1 ;;
    esac
done
[[ "$STEP" =~ ^(download|process|counts|all)$ ]] || { echo "ERROR: --step download|process|counts|all" >&2; exit 1; }

# ---------------------------- Pre-flight checks ------------------------------
[[ ${#RUNS[@]} -gt 0 ]] || { echo "ERROR: fill in RUNS=( ... ) with a FASTQ directory, FASTQ files or SRR IDs" >&2; exit 1; }
mkdir -p "$OUTDIR"/{fastq,trimmed,bam}

# Expand an input list (folders / FASTQ files / SRR IDs) into parallel lists:
#   SAMPLES (names), FQS (FASTQ paths), ROLES (groseq), SRRS (to download)
# SRR entries point to $OUTDIR/fastq/<SRR>.fastq.gz (filled by --step download).
SAMPLES=(); FQS=(); ROLES=(); SRRS=()
expand_inputs () {          # $1 = role, rest = entries
    local role=$1; shift
    local R F found
    for R in "$@"; do
        found=()
        if [[ -d "$R" ]]; then
            shopt -s nullglob
            found=( "$R"/*.fastq.gz "$R"/*.fq.gz "$R"/*.fastq "$R"/*.fq )
            shopt -u nullglob
            [[ ${#found[@]} -gt 0 ]] || { echo "ERROR: no FASTQ files (*.fastq.gz, *.fq.gz, *.fastq, *.fq) in $R" >&2; exit 1; }
        elif [[ -f "$R" ]]; then
            found=( "$R" )
        elif [[ "$R" =~ ^[SED]RR[0-9]+$ ]]; then
            SRRS+=("$R"); found=( "$OUTDIR/fastq/$R.fastq.gz" )
        else
            echo "ERROR: '$R' ($role) is not a directory, an existing file or an SRR/ERR/DRR ID" >&2; exit 1
        fi
        for F in "${found[@]}"; do
            local N; N=$(basename "$F"); N=${N%.gz}; N=${N%.fastq}; N=${N%.fq}
            FQS+=("$F"); SAMPLES+=("$N"); ROLES+=("$role")
        done
    done
}
expand_inputs groseq "${RUNS[@]}"
# --- Validation: names must be unique (they become BAM / column names)
DUP=$(printf '%s\n' "${SAMPLES[@]}" | sort | uniq -d)
[[ -z "$DUP" ]] || { echo "ERROR: duplicate sample names: $DUP" >&2; exit 1; }
# --- Validation: paired-end files would be treated as separate replicates
if printf '%s\n' "${SAMPLES[@]}" | grep -qE '_(R)?2$'; then
    echo "WARNING: names ending in _2/_R2 look like paired-end mates; GRO-seq here is single-end — remove them if so" >&2
fi
echo "[Check] step=$STEP  outdir=$OUTDIR  ${#SAMPLES[@]} sample(s):" >&2
for i in "${!SAMPLES[@]}"; do echo "    [${ROLES[$i]}] ${SAMPLES[$i]}  <-  ${FQS[$i]}" >&2; done
# ENA FTP path: vol1/fastq/<first 6>/[<00 + last digit(s)> for >9-char IDs]/<RUN>/<RUN>.fastq.gz
ena_url () {
    local R=$1 P6=${1:0:6} N=${#1}
    if   [[ $N -le 9  ]]; then echo "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/$P6/$R/$R.fastq.gz"
    elif [[ $N -eq 10 ]]; then echo "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/$P6/00${R: -1}/$R/$R.fastq.gz"
    else                       echo "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/$P6/0${R: -2}/$R/$R.fastq.gz"
    fi
}

# ---------------------------- 1. Download (login node) -----------------------
if [[ "$STEP" == "download" ]]; then
    [[ -z "${SLURM_JOB_ID:-}" ]] || { echo "ERROR: run --step download on the login node (bash, not sbatch)" >&2; exit 1; }
    [[ ${#SRRS[@]} -gt 0 ]] || { echo "Nothing to download: RUNS has no SRR IDs (local FASTQs are used directly)" >&2; exit 0; }
    for R in "${SRRS[@]}"; do
        F="$OUTDIR/fastq/$R.fastq.gz"
        if [[ -s "$F" ]] && gzip -t "$F" 2>/dev/null; then echo "[skip] $F exists" >&2; continue; fi
        echo "[download] $R" >&2
        wget -q --show-progress -O "$F" "$(ena_url "$R")" || {
            echo "ERROR: download failed for $R — check the run ID on ENA (it may be paired / named _1.fastq.gz)" >&2; rm -f "$F"; exit 1; }
        gzip -t "$F" || { echo "ERROR: $F is corrupt" >&2; exit 1; }
        echo "    reads: $(( $(zcat "$F" | wc -l) / 4 ))" >&2
    done
    echo "Downloads done: $(date)" >&2
    exit 0
fi

module load anaconda3/
export PATH="$(dirname "$PYTHON"):$PATH"

# ---------------------------- 2. Process: trim + align -----------------------
if [[ "$STEP" == "process" || "$STEP" == "all" ]]; then
    [[ "$BT2_INDEX" != EDIT_ME* ]] || { echo "ERROR: set BT2_INDEX to the ce11 bowtie2 index prefix or folder" >&2; exit 1; }
    for T in cutadapt bowtie2 bowtie2-build samtools; do
        command -v $T >/dev/null || { echo "ERROR: $T not on PATH (try: module load bowtie2, or install it in the conda env)" >&2; exit 1; }
    done
    # --- Resolve the bowtie2 index: prefix given directly, or search a folder
    if ! ls "$BT2_INDEX".1.bt2* >/dev/null 2>&1; then
        [[ -d "$BT2_INDEX" ]] || { echo "ERROR: $BT2_INDEX is neither a bowtie2 index prefix nor a folder" >&2; exit 1; }
        mapfile -t IDX < <(find "$BT2_INDEX" -maxdepth 2 \( -name "*.1.bt2" -o -name "*.1.bt2l" \) ! -name "*.rev.1.bt2*" | sort)
        if [[ ${#IDX[@]} -eq 1 ]]; then
            BT2_INDEX="${IDX[0]%.1.bt2*}"
            echo "[Check] found bowtie2 index: $BT2_INDEX" >&2
        elif [[ ${#IDX[@]} -gt 1 ]]; then
            echo "ERROR: several bowtie2 indexes in $BT2_INDEX — set BT2_INDEX to one of these prefixes:" >&2
            for I in "${IDX[@]}"; do echo "    ${I%.1.bt2*}" >&2; done; exit 1
        else
            # no index: build one from a single genome FASTA in that folder
            mapfile -t FA < <(find "$BT2_INDEX" -maxdepth 2 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fa.gz" -o -name "*.fasta.gz" \) | sort)
            if [[ ${#FA[@]} -ne 1 ]]; then
                echo "ERROR: no bowtie2 index in $BT2_INDEX and ${#FA[@]} FASTA files (need exactly 1 to build one)." >&2
                echo "       Contents of $BT2_INDEX:" >&2; ls -l "$BT2_INDEX" >&2
                [[ ${#FA[@]} -gt 1 ]] && { echo "       Set BT2_INDEX to the ce11 FASTA's folder only, or build manually:" >&2
                    echo "       bowtie2-build --threads 8 /path/ce11.fa $OUTDIR/bt2_index/ce11" >&2; }
                exit 1
            fi
            NEWIDX="$OUTDIR/bt2_index/ce11"
            if ! ls "$NEWIDX".1.bt2* >/dev/null 2>&1; then
                echo "[index] building bowtie2 index from ${FA[0]} -> $NEWIDX" >&2
                mkdir -p "$OUTDIR/bt2_index"
                bowtie2-build --threads "$THREADS" "${FA[0]}" "$NEWIDX" > "$OUTDIR/bt2_index/build.log" 2>&1 \
                    || { echo "ERROR: bowtie2-build failed — see $OUTDIR/bt2_index/build.log" >&2; exit 1; }
            fi
            BT2_INDEX="$NEWIDX"
        fi
    fi
    # --- Validation: the index must contain the ce11 chromosome names used downstream
    CHR=$(bowtie2-inspect -n "$BT2_INDEX" 2>/dev/null | awk '{print $1}' | tr '\n' ' ')
    echo "[Check] index sequences: $CHR" >&2
    [[ -n "$CHR" ]] || echo "WARNING: could not list index sequences (bowtie2-inspect); skipping chromosome-name check" >&2
    [[ -z "$CHR" ]] || for C in chrI chrII chrIII chrIV chrV chrX; do
        [[ " $CHR " == *" $C "* ]] || { echo "ERROR: index has no '$C' — it must be ce11 with UCSC names (chrI ... chrX)" >&2; exit 1; }
    done
    for i in "${!SAMPLES[@]}"; do
        R="${SAMPLES[$i]}"; F="${FQS[$i]}"
        [[ -s "$F" ]] || { echo "ERROR: $F missing or empty — for SRR IDs run: bash groseq_process.sh --step download" >&2; exit 1; }
        T="$OUTDIR/trimmed/$R.trim.fastq.gz"
        B="$OUTDIR/bam/$R.bam"
        echo "[trim] $R" >&2
        # paper: cutadapt -a TGGAATTCTCGGGTGCCAAGG -a A{20} -O 15 -e .1 --minimum-length=30, then trim to 30 nt
        cutadapt -j "$THREADS" -a TGGAATTCTCGGGTGCCAAGG -a AAAAAAAAAAAAAAAAAAAA \
                 -O 15 -e 0.1 -m 30 -l 30 -o "$T" "$F" > "$OUTDIR/trimmed/$R.cutadapt.log"
        grep -E "Total reads processed|Reads written" "$OUTDIR/trimmed/$R.cutadapt.log" >&2
        echo "[align] $R -> ce11" >&2
        bowtie2 -p "$THREADS" --end-to-end -x "$BT2_INDEX" -U "$T" 2> "$OUTDIR/bam/$R.bowtie2.log" \
            | samtools view -b -F 4 - | samtools sort -@ "$THREADS" -o "$B" -
        samtools index "$B"
        cat "$OUTDIR/bam/$R.bowtie2.log" >&2
        echo "    MAPQ>=10 reads: $(samtools view -c -q 10 "$B")" >&2
    done
fi

# ---------------------------- 3. Counts and groups ---------------------------
if [[ "$STEP" == "counts" || "$STEP" == "all" ]]; then
    [[ -f "$COUNT_SCRIPT" ]] || { echo "ERROR: $COUNT_SCRIPT not found" >&2; exit 1; }
    [[ -f "$GENE_FILE" ]] || { echo "ERROR: gene file not found: $GENE_FILE" >&2; exit 1; }
    BAMS=(); NAMES=()
    for i in "${!SAMPLES[@]}"; do
        [[ "${ROLES[$i]}" == "groseq" ]] || continue
        R="${SAMPLES[$i]}"
        [[ -f "$OUTDIR/bam/$R.bam.bai" ]] || { echo "ERROR: $OUTDIR/bam/$R.bam(.bai) missing — run --step process" >&2; exit 1; }
        BAMS+=("$OUTDIR/bam/$R.bam"); NAMES+=("$R")
    done
    "$PYTHON" "$COUNT_SCRIPT" --genes "$GENE_FILE" --bams "${BAMS[@]}" --names "${NAMES[@]}" \
        --out "$OUTDIR" --exclude "$EXCLUDE"
fi

echo "Job finished: $(date)" >&2
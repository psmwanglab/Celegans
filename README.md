# Celegans — DRIP-seq R-loop analysis in *C. elegans* embryos

Analysis scripts for the *C. elegans* part of the R-loop paper (Wang lab, University of
Tennessee, Knoxville). They map R-loops with DRIP-seq (DNA:RNA hybrid immunoprecipitation
followed by sequencing) in N2 embryos, compare them with transcription (GRO-seq, global
run-on sequencing), and relate the chromosome-scale pattern to GC content and SNP
(single-nucleotide polymorphism) diversity.

All scripts are in `figure4/`. Each analysis has a **Python script** (`.py`, the analysis)
and a **Bash script** (`.sh`, sets the server paths, checks the inputs and runs the `.py`;
most are SLURM job scripts).

---

## Contents

1. [How to use this repository](#1-how-to-use-this-repository)
2. [Data](#2-data)
3. [Pipeline order](#3-pipeline-order)
4. [Scripts](#4-scripts)
   - [4.1 Preparing the data](#41-preparing-the-data)
   - [4.2 R-loop signal checks and chromosome profiles](#42-r-loop-signal-checks-and-chromosome-profiles)
   - [4.3 Genes: transcription and R-loop profiles](#43-genes-transcription-and-r-loop-profiles)
   - [4.4 R-loop peaks and R-loop genes](#44-r-loop-peaks-and-r-loop-genes)
   - [4.5 Gene Ontology](#45-gene-ontology)
   - [4.6 GC content and SNP diversity](#46-gc-content-and-snp-diversity)
5. [Conventions used in every script](#5-conventions-used-in-every-script)
6. [Known issues](#6-known-issues)
7. [References](#7-references)

---

## 1. How to use this repository

The code is edited here (GitHub) and pulled onto the HPC (high-performance computing)
cluster, where it runs.

```bash
# on the server, in the scripts folder
cd /nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq/C.elegans/analysis_script/newscripts
git pull --autostash          # get the latest code; keeps any local edits you made

cd figure4
sbatch rloop_gene_peaks.sh    # most scripts: submit as a SLURM job
bash   go_rloop.sh            # scripts that need internet: run on the login node
```

- Branches: `main` (what the server uses) and `claude/changes` (same content).
- SLURM account / partition in every job header: `ACF-UTK0146` / `condo-jwang166`.
  Logs go to `C.elegans/Error/<job name>_<job id>.out` and `.error`.
- Python: the conda environment
  `/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python`
  (numpy, pandas, matplotlib, pysam, pyBigWig, statsmodels, scipy).
  Extra packages for single scripts: `gprofiler-official` (go_rloop), `pyreadr`
  (lee2021_diversity).
- UCSC tools (`bedToBigBed`, `bedGraphToBigWig`): `/nfs/home/pmaharj1/UTK0146/Prabal/bin`.
- Server paths are set at the top of each `.sh` ("paths (EDIT HERE)"); options are passed
  on the command line (`--name value`). Run `python3 <script>.py --help` for every option.
- Raw data (FASTQ, BAM) are never changed; every script writes to
  `C.elegans/analysis_output/<analysis>/`.

---

## 2. Data

| Data | What | Where (server) |
|---|---|---|
| DRIP-seq, untreated | N2 embryo, S66, paired-end, filtered and deduplicated | `bamfiles/Celegans_Embryo_Untreated_S66.filter.bam` |
| DRIP-seq, RNase H-treated | control: RNase H removes real R-loop signal | `bamfiles/Celegans_Embryo_RNaseH_treated_S65.filter.bam` |
| Artifact mask | regions still high after RNase H (repeats, mapping artifacts), from `signal_filter` | `analysis_output/misfiles/rnaseh_artifacts_10x_ext3x.bed` |
| GRO-seq | N2 embryo nascent transcription, Kruesi et al. 2013 (SRR639126, GEO GSE43084) | `groseq/` |
| TSS (transcription start sites) | Jänes et al. 2018 short-cap RNA TSS | `elife-37344-fig2-data1-v2.txt` |
| Genome | ce11 (WBcel235); chrI–V + chrX used, chrM excluded | `/nfs/home/pmaharj1/UTK0146/Prabal/genome/C.elegans/` |
| SNPs | CaeNDR release 20261101 hard-filtered isotype VCF (1,005 wild isotypes) | `snp_data/WI.20261101.hard-filter.isotype.vcf.gz` |
| Published diversity | Lee et al. 2021: θ, π, Tajima's D in 1 kb windows (328 isotypes) | `snp_data/Ce_Genome-wide_Neutrality_stats.Rda` |

---

## 3. Pipeline order

```
GRO-seq FASTQ ──> groseq_process ──> GRO-seq BAM ──┬──> groseq_bigwig (browser tracks)
                                                   └──> optimise_genes ──> genes_opt.tsv
DRIP BAMs ──> signal_filter ──> artifact mask (+ masked bigWig)
                    │
                    ├──> validation_scatter      (is the signal RNase H-sensitive?)
                    ├──> chrom_profile ──> species_profile_compare (C. elegans vs Ascaris)
                    ├──> gene_profile            (metagene, Sanz et al. 2016 style)
genes_opt.tsv ──────┼──> plot_all_genes_expression ──> export_gene_groups
                    └──> rloop_gene_peaks ──┬──> location_pie   (promoter / terminal / ...)
                                            └──> go_rloop        (Gene Ontology)
genome FASTA ─────────> gc_content
CaeNDR VCF ───────────> snp_diversity ──> snp_density (100-bin profiles)
Lee et al. 2021 .Rda ─> lee2021_diversity ──> snp_density
```

The 100-bin chromosome profiles (`chrom_profile`, `gc_content`, `snp_density`) use
**exactly the same bin edges**, so their tables join on `chrom` + `bin`.

---

## 4. Scripts

### 4.1 Preparing the data

#### `groseq_process.sh` + `groseq_counts.py` — GRO-seq from FASTQ to gene counts
- Steps: `--step download` (login node, from ENA) → `--step process` (trim adapters as in
  Kruesi et al. 2013, align to ce11 with bowtie2) → `--step counts`.
- `groseq_counts.py`: counts read 5′ ends (= engaged RNA polymerase II) per gene,
  MAPQ ≥ 10, sense and antisense; checks the library strand and swaps if reversed;
  RPKM per replicate; groups genes (silent / low / medium / high).
- Output: `groseq/` BAM, `groseq_embryo_genes.tsv`, `groseq_embryo_groups.tsv`.

#### `groseq_bigwig.py/.sh` — GRO-seq browser tracks
- Strand-specific bigWigs of read 5′ ends, MAPQ ≥ 10, chrI–V + X; checks strand against
  genes. RPKM in 50 bp bins, so the tracks read well on a **0–100** scale.
- Minus strand positive by default (`--negative-minus` to draw it below zero).
- Output: `groseq/bigwig/*.bw` and `_tracks.txt` (UCSC track lines, viewLimits 0:100).

#### `optimise_genes.py/.sh` — better gene ends
- TSS: (1) Jänes et al. 2018 coding-promoter TSS; (2) else GRO-seq walk upstream while
  sense signal ≥ 20% of the gene-body level (100 bp steps, up to 3 kb, stops before the
  neighbouring same-strand gene → probable operon gene, annotated end kept); (3) else the
  annotated end.
- TES (transcription end site): the same GRO-seq walk downstream, else annotated.
- Output: `analysis_output/optimised_genes/celegans_embryo_genes_opt.tsv` and `.bed`.
  Columns include `TSS`, `TES` (optimised), `TSS_annot`, `TES_annot`, `gro_reads`,
  `tss_source`, `tes_source`. **Most gene scripts read this file.**

#### `signal_filter.py/.sh` — RNase H artifact mask
- Regions still tall in the RNase H-treated library cannot be R-loops (repeats, rDNA,
  mapping artifacts). Windows (1 kb) > 10 × median are flagged; `--extend-fold 3` extends
  each block to its real edges (two-threshold, like a peak caller); padded and merged.
- Output (`analysis_output/misfiles/`): `rnaseh_artifacts_10x_ext3x.bed/.bb` (the mask
  used everywhere) and a masked untreated bigWig for the browser.

### 4.2 R-loop signal checks and chromosome profiles

#### `validation_scatter.py/.sh` — is the signal real?
- Untreated vs RNase H-treated signal per 1 kb bin, per gene, or per peak (reads per kb
  per 10 M nuclear reads). Real R-loops sit off the diagonal (untreated > treated).
- Output: `analysis_output/validation_scatter/` scatter plots (density-coloured) + tables.

#### `chrom_profile.py/.sh` — R-loops along the chromosomes
- Each chromosome split into **100 equal bins** (1 = left end, 100 = right end); reads per
  10 M nuclear reads per bin (chrM excluded); mean across autosomes; mask applied.
- Output: `analysis_output/misfiles/` per-bin tables and plots (PNG + SVG).

#### `species_profile_compare.py/.sh` — *C. elegans* vs *Ascaris*
- Puts both species' 100-bin chromosome profiles on one relative scale:
  `--scale median` (log2 over the sample's median bin, default) or `--scale zscore`.
- Output: `species_profile_<scale>.png/.svg` (+ tables).

### 4.3 Genes: transcription and R-loop profiles

#### `gene_profile.py/.sh` — metagene profiles (Sanz et al. 2016 layout)
- Upstream 2 kb | gene body scaled to 100 bins | downstream 2 kb, strand-aware; plus
  TSS- and TES-centred ±3 kb profiles; per-gene R-loop table and categories
  (promoter / terminal / gene body / extended, Sanz et al. 2016 windows).
- `--tss groseq` uses optimised gene ends.
- Output: `analysis_output/gene_profile/`.

#### `plot_all_genes_expression.py/.sh` — all genes by transcription level
- No selection by R-loop: every gene, grouped by GRO-seq reads per kb
  (silent < 10 reads; Q1 lowest … Q4 highest quartile).
- Signal: log2(fold over the library's genome background); TSS / TES ±3 kb, 50 bp bins.
- Options: `--groups Q4` (only these groups), `--min-length 5000` (only long genes;
  applied after the quartiles), `--block N` (genes per heatmap row).
- Output (`analysis_output/allgenes_expression/`): `_profile.png/.svg/.tsv` (untreated
  and RNase H rows × TSS and TES columns), `_heatmap.png/.svg`, `_spearman.tsv`.

#### `export_gene_groups.py/.sh` — the transcription groups as gene lists
- Same groups as `plot_all_genes_expression` (keep `MIN_READS` the same in both).
- Output: `_genes.tsv` (all genes, group, ranks), one `.tsv` / `.bed` / `.bb` per group,
  and `_genes_groups.bb` (all genes coloured by group, for UCSC).

#### `plot_tss_tes.py/.sh` — older TSS-only / TES-only profiles
- Reads the output of `rloop_gene_rank`; **replaced by `rloop_gene_peaks`**, which makes
  its own profile. Kept so older figures can be reproduced.

### 4.4 R-loop peaks and R-loop genes

#### `rloop_gene_peaks.py/.sh` — main script: peaks, R-loop genes, profiles
Steps (numbers match the log):
1. Genes from `celegans_embryo_genes_opt.tsv`; GRO-seq groups; expression and length
   deciles (for controls).
2. Signal: 10 bp bins, MAPQ ≥ 10, no duplicates, mask removed, divided by the median
   1 kb tile (1 = genome background), untreated (U′) and RNase H-treated (T′).
3. **Peak calling (threshold method, no MACS3):** 100 bp bins, smoothed; a bin is
   enriched if U′ − T′ ≥ `--min-diff` (1) **and** U′ ≥ `--min-ratio` (2) × T′; enriched
   bins closer than `--gap` are joined; peaks shorter than `--min-len` or with mean
   U′ − T′ below `--min-score` are dropped. False discovery rate (FDR) estimated by
   calling peaks with the two libraries swapped.
4. Gene classes: a peak overlapping the promoter window (`--promoter`, TSS −1 kb…+2 kb)
   and/or terminal window (`--terminal`, TES ±2 kb) → `tss_only`, `tes_only`,
   `tss_tes_both`, `neither`; ranks by peak score.
5. Matched controls: for each R-loop gene, a `neither` gene in the same GRO-seq decile and
   length decile (seed 1).
6. Tables, BEDs and a summit histogram.
7. TSS / TES ±3 kb profile of `tss_only` (TSS) and `tes_only` (TES) genes, untreated and
   RNase H rows, 95% CI; 7 × 8 in figure.
8. Genomic-location pie (same as `location_pie`).

Recommended settings (from `--scan`, 81 combinations on the real data):

```bash
sbatch rloop_gene_peaks.sh --smooth 300 --gap 1000 --min-len 500 --min-score 1.5   # FDR ≈ 3.9%
sbatch rloop_gene_peaks.sh --smooth 300 --gap 1000 --min-len 1000 --min-score 1.5  # stricter, FDR ≈ 1%
sbatch rloop_gene_peaks.sh --scan          # test many settings -> <out>_scan.tsv, then stop
sbatch rloop_gene_peaks.sh --ends annot    # annotated instead of optimised gene ends
```

Output (`analysis_output/rloop_gene_peaks/celegans_embryo_m10ext3_<settings>_…`, the
settings tag looks like `s300_g1000_l500_sc1.5_d1_r2_opt`):

| File | Content |
|---|---|
| `_peaks.bed` / `_peaks.bb` | peaks (chrom start end name score . summit); bigBed for UCSC |
| `_genes_all.tsv` | every gene: class, peak score, summit offset, GRO-seq, controls |
| `_rank_tss.tsv`, `_rank_tes.tsv` | R-loop genes ranked by peak score |
| `_<class>.bed`, `_<class>_controls.bed` | genes per class and their controls |
| `_genes.bb` | R-loop genes for UCSC: blue = TSS only, red = TES only, purple = both |
| `_controls.bb` | matched control genes (grey) |
| `_profile.png/.svg/.tsv` | TSS / TES profiles |
| `_summits.png/.svg` | where peak summits sit relative to TSS / TES |
| `_location_pie.png/.svg`, `_location.tsv` | genomic location of peaks |
| `_scan.tsv` | peak-caller settings vs peaks, Mb, FDR (with `--scan`) |

#### `location_pie.py/.sh` — where do peaks lie? (fast, no BAMs)
- Every 100 bp of the genome gets one label: promoter (TSS ±500 bp) > terminal
  (TES ±500 bp) > gene body > intergenic. Narrow windows are used because the worm
  genome is gene-dense: a −1 kb…+2 kb promoter would cover ~60% of it.
- Left pie: % of peaks (each counted once at its summit). Right pie: % of the unmasked
  genome (expected by chance). Legend: enrichment = peak % ÷ genome %.
- `sbatch location_pie.sh --promoter -1000,0 --terminal 0,1000` for other windows;
  `--peaks` for another peak file.
- Output: `<peaks name>_location_p<..>_t<..>.png/.svg/.tsv`.

#### `rloop_gene_rank.py/.sh` — older window-based ranking (replaced)
- Scored U′ − T′ in fixed TSS / TES ±2 kb windows. Replaced by `rloop_gene_peaks`.
  See [Known issues](#6-known-issues).

### 4.5 Gene Ontology

#### `go_rloop.py/.sh` — GO / KEGG enrichment of R-loop genes
- Gene sets from `_genes_all.tsv`: `tss_only`, `tes_only`, `tss_tes_both`, `all_rloop`.
- g:Profiler (Kolberg et al. 2023): GO biological process, molecular function, cellular
  component and KEGG; Benjamini–Hochberg FDR < 0.05; custom background.
- `--background all` (default, all genes) or `--background expressed` (GRO-seq ≥ 10
  reads; recommended, because R-loop genes are mostly highly transcribed).
- **Needs internet**: if the job stops with "cannot reach g:Profiler", run
  `bash go_rloop.sh` on the login node.
- Output (`analysis_output/rloop_gene_peaks/GO/`): one `.tsv` per gene set,
  `_dotplot.png/.svg` (x = −log10 FDR), `_unmapped.txt`.

### 4.6 GC content and SNP diversity

#### `gc_content.py/.sh` — GC along the chromosomes
- ce11 FASTA (found automatically in the genome folder); 100 bins with the same edges as
  `chrom_profile`; N bases excluded. Scatter + LOWESS line.
- Output: `analysis_output/gc_content/ce11_gc_*`.

#### `snp_diversity.py/.sh` — species-wide diversity from CaeNDR
- bcftools (1.19): biallelic PASS SNPs → table of allele counts (AC, AN).
- Per window (default 15 kb, `--window`): **segregating sites** (positions that vary in
  any strain) and **π** (average differences between two strains;
  n/(n−1) · 2p(1−p) per site, each isotype counted as one haplotype).
- Then runs `snp_density` twice: segregating sites per 100 kb, π per kb.
- Output: `analysis_output/snp_diversity/WI_20261101_*` bedGraphs, 100-bin tables, plots.

#### `snp_density.py/.sh` — 100-bin profile from any SNP bedGraph
- Input: bedGraph (chrom start end value); `I` → `chrI`; `track` lines skipped; windows
  past chromosome ends clipped.
- density = sum of values in the bin ÷ bp covered × `--per` (100,000 = per 100 kb;
  1000 = per kb); `--measure` names the unit.
- Output: `_per_chrom.tsv`, `_bins100.tsv`, `_bins100.png/.svg`, `_per_chrom.png/.svg`.

#### `lee2021_diversity.py/.sh` — published diversity (Lee et al. 2021)
- Reads `Ce_Genome-wide_Neutrality_stats.Rda` from
  [AndersenLab/ce-328pop-div](https://github.com/AndersenLab/ce-328pop-div)
  (`Processed_Data/`), the data behind their Extended Data Fig. 2: Watterson's θ,
  π and Tajima's D in 1 kb windows, 328 isotypes.
- Fixes the format (`I` → `chrI`, 1-based → 0-based); θ and π stored as totals per window
  and merged to `--window` (default 15 kb); Tajima's D stays at 1 kb (it cannot be added).
- Then runs `snp_density` for θ and π (per kb).
- Needs `pyreadr` (`conda install -p <env> -c conda-forge pyreadr`), or give a `.tsv`
  export of the table instead.
- Output: `analysis_output/snp_diversity/Lee2021_*`.

---

## 5. Conventions used in every script

- **Chromosomes:** chrI–V and chrX only; chrM and unplaced contigs excluded from counting
  and from normalisation.
- **Reads:** MAPQ ≥ 10, no duplicates / secondary / supplementary; read midpoint (DRIP) or
  5′ end (GRO-seq).
- **Normalisation:** reads per 10 M nuclear reads, or fold over the library's genome
  background (median 1 kb tile; 1 = background, log2 → 0 = background).
- **Strand-aware windows:** upstream (5′) is always on the left.
- **Coordinates:** BED-style (0-based start, end excluded).
- **Figures:** Arial, PNG (300 dpi) + SVG (editable text); axes labelled with units.
- **Checkpoints:** every step prints counts before / after filters, value ranges, and
  stops with a clear message if something is empty or out of range.

---

## 6. Known issues

- `figure4/rloop_gene_rank.py` in this repository is the wrong file (a copy of
  `plot_tss_tes.py`). The real script is only on the server; it is no longer needed now
  that `rloop_gene_peaks` replaces it.
- `snp_density` plots: the y-axis can clip the tallest bins (hyper-divergent regions on the
  chromosome arms).
- UCSC: a saved session keeps old track settings; use the track's *Default* button and
  re-save the session after changing a track hub.

---

## 7. References

- Andersen EC et al. 2012. Chromosome-scale selective sweeps shape *Caenorhabditis
  elegans* genomic diversity. *Nat Genet* 44:285–290.
- Jänes J et al. 2018. Chromatin accessibility dynamics across *C. elegans* development
  and ageing. *eLife* 7:e37344.
- Kolberg L et al. 2023. g:Profiler — interoperable web service for functional enrichment
  analysis and gene identifier mapping (2023 update). *Nucleic Acids Res* 51:W207–W212.
- Kruesi WS, Core LJ, Waters CT, Lis JT, Meyer BJ. 2013. Condensin controls recruitment
  of RNA polymerase II to achieve nematode X-chromosome dosage compensation.
  *eLife* 2:e00808.
- Lee D et al. 2021. Balancing selection maintains hyper-divergent haplotypes in
  *Caenorhabditis elegans*. *Nat Ecol Evol* 5:794–807.
- Sanz LA et al. 2016. Prevalent, dynamic, and conserved R-loop structures associate with
  specific epigenomic signatures in mammals. *Mol Cell* 63:167–178.
- CaeNDR (Caenorhabditis Natural Diversity Resource): https://caendr.org

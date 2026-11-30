#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
species_profile_compare.py
==========================
Compare chromosome-scale R-loop (DRIP-seq) profiles between C. elegans and
Ascaris on ONE shared axis.

Both pipelines already split every chromosome into 100 equal-FRACTION bins
(bin 1 = left end, bin 100 = right end), so the x-axis lines up directly. The
y-axis does NOT: Ascaris uses Norm_Read (02BChromosome_Profiler) and C. elegans
uses reads per 10M nuclear reads, with different genome sizes, depths and IP
efficiencies. Absolute heights can't be compared between species, so each
sample is put on the SAME RELATIVE scale before plotting.

Scale (--scale)
---------------
  median (default)  log2 enrichment over the sample's own median bin:
                        y = log2( (bin_mean + p) / (median of the 100 bin means + p) )
                    0 = a typical bin of that genome, +1 = 2x a typical bin.
                    Keeps fold-change meaning, so "chromosome ends are 1.5x the
                    middle" can be compared between species.
                    p = 1% of the median (pseudocount in the sample's own units,
                    so it has the same relative size in both species).
  zscore            z-score of the 100 bin means (ddof=1), as in the Ascaris
                    chrom_profile.py. Shape only: also divides by each sample's
                    spread, so a flatter genome is stretched to look as variable
                    as a bumpier one.

bin_mean = mean across autosomes of that bin's normalised count (same
aggregation as both existing scripts). Chromosomes (--chroms): autosomes by
default (C. elegans chrI-V, Ascaris chr1-19), or X (chrX / chrX1-X5), or all.

Outputs (OUTDIR)
----------------
  species_profile_<scale>.png/.svg     overlay: LOWESS line per sample + 95% CI
                                       band from bootstrapping chromosomes
  species_armcenter_<scale>.png/.svg   per-chromosome arm vs center log2 ratio
  species_profile_<scale>.tsv          per-bin values, LOWESS and CI per sample
  species_armcenter.tsv                per-chromosome arm/center values
  species_compare_stats.tsv            correlations + tests (also in the log)

Statistics
----------
  - Profile similarity: Spearman rho between C. elegans and each Ascaris
    sample over the 100 bins. Neighbouring bins are not independent, so the
    p-value comes from a CIRCULAR-SHIFT permutation (the Ascaris profile is
    rotated by every offset 1..99; two-sided: p = fraction of rotations with
    |rho| >= |observed|), which keeps the autocorrelation intact. rho < 0 means
    opposite profiles. Smallest possible p = 0.01.
  - Arm vs center: per chromosome, log2(mean arm bins / mean center bins).
    Wilcoxon signed-rank vs 0 within each sample (are arms different from
    centers?), Mann-Whitney U between C. elegans and each Ascaris sample
    (n = 5 vs 19 chromosomes, exact test).

CAVEAT (Ascaris): the bins span the GERMLINE chromosomes. At stages after
programmed DNA elimination the eliminated chromosome ends are gone from
somatic cells, so end bins drop for a biological reason that C. elegans
does not have. The log reports the end-bin values for each Ascaris sample.

Usage
-----
    sbatch species_profile_compare.sh
    sbatch species_profile_compare.sh --scale zscore
    sbatch species_profile_compare.sh --ce-file /path/100bin_coverage_celegans_embryo_maskRH10x.norm.tsv
    sbatch species_profile_compare.sh --font-size 16
    sbatch species_profile_compare.sh --chroms X       # sex chromosomes only
    sbatch species_profile_compare.sh --chroms all     # autosomes + X together
    sbatch species_profile_compare.sh --error sem      # arm/center bars: sd | sem | ci95
"""

# =============================================================================
# Imports
# =============================================================================
import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")                     # headless backend for HPC
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy import stats
from statsmodels.nonparametric.smoothers_lowess import lowess

# =============================================================================
# Paths (edit here only)
# =============================================================================
DRIP = "/nfs/home/pmaharj1/UTK0146/Prabal/Projects/Dripseq"
CE_DIR = f"{DRIP}/C.elegans/analysis_output/misfiles"     # chrom_profile.py tables
AS_DIR = f"{DRIP}/Ascaris/02figure/coverage"              # 02BChromosome_Profiler output
OUTDIR = f"{DRIP}/species_compare"

# C. elegans normalised coverage (100 bins per chromosome). Either format works:
# chrom_profile.py's <N>bin_coverage_<label>.norm.tsv, or a 6-column .norm.cov.bed
# like the Ascaris files. Override with --ce-file.
CE_FILE = f"{CE_DIR}/100bin_coverage_celegans_embryo_maskRH10x_ext3x.norm.tsv"

# Ascaris samples, plotting order = legend order (same files as the Ascaris overlay)
AS_FILES = {
    "5day": f"{AS_DIR}/Drip_5d_rep3.norm.cov.bed",
}

# =============================================================================
# Constants
# =============================================================================
N_BINS = 100
# Chromosome sets (--chroms). Default = autosomes, as in both chrom_profile scripts:
# X copy number differs between the sexes in both worms and C. elegans
# hermaphrodites dosage-compensate X transcription, so X is kept apart by default.
CHROM_SETS = {
    "autosomes": {"ce": ["chrI", "chrII", "chrIII", "chrIV", "chrV"],
                  "as": [f"chr{i}" for i in range(1, 20)]},                 # chr1-chr19
    "X":         {"ce": ["chrX"],
                  "as": [f"chrX{i}" for i in range(1, 6)]},                 # chrX1-chrX5
}
CHROM_SETS["all"] = {k: CHROM_SETS["autosomes"][k] + CHROM_SETS["X"][k] for k in ("ce", "as")}
CE_CHROMS = CHROM_SETS["autosomes"]["ce"]        # set in main from --chroms
AS_CHROMS = CHROM_SETS["autosomes"]["as"]
LOWESS_FRAC = 0.1                         # same smoothing as both chrom_profile scripts
N_BOOT = 1000                             # bootstrap resamples of chromosomes (CI band)
ARM_BINS = 25                             # bins 1-25 and 76-100 = arms; 26-75 = center
END_BINS = 5                              # end bins reported for the Ascaris PDE caveat
SEED = 1

CE_NAME = "C. elegans embryo"
# Colours: Ascaris stages keep the colours of the existing Ascaris figures
COLORS = {CE_NAME: "#1a8f3c", "55hr": "#1f77b4", "65hr": "#d6208a", "5day": "#4815a1"}
# C. elegans also differs by line style, so identity never rests on colour alone
LINESTYLE = {CE_NAME: (0, (5, 2))}
FORMATS = ["png", "svg"]                  # project rule: every plot as PNG + SVG
SAVED = []

# =============================================================================
# Fonts: Arial, one base size
# =============================================================================
_font_file = font_manager.findfont("Arial", fallback_to_default=True)
if "arial" in os.path.basename(_font_file).lower():
    plt.rcParams["font.family"] = "Arial"
    print(f"[Font] Arial found: {_font_file}")
else:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    print(f"[Font] WARNING: Arial not installed — using {os.path.basename(_font_file)}")
plt.rcParams["svg.fonttype"] = "none"     # editable text in SVG
plt.rcParams["pdf.fonttype"] = 42


def set_font_size(base):
    """All text from one base size: labels = base, titles +1, ticks/legend -2."""
    assert 6 <= base <= 30, f"--font-size {base}: use 6 - 30 pt"
    plt.rcParams.update({
        "font.size": base, "axes.labelsize": base, "axes.titlesize": base + 1,
        "xtick.labelsize": base - 2, "ytick.labelsize": base - 2,
        "legend.fontsize": base - 2, "figure.titlesize": base + 2,
    })
    print(f"[Font] size: labels {base} | titles {base + 1} | ticks/legend {base - 2} pt")


# =============================================================================
# Loading — both species into one long table: sample | chrom | bin | value
# =============================================================================
def check_table(df, sample, chroms):
    """[Check] every autosome present with exactly N_BINS bins, no negatives."""
    found = sorted(set(df["chrom"]) & set(chroms), key=chroms.index)
    missing = [c for c in chroms if c not in found]
    assert not missing, f"{sample}: chromosomes missing {missing}"
    per = df.groupby("chrom")["bin"].nunique()
    bad = per[per != N_BINS]
    assert bad.empty, f"{sample}: chromosomes without {N_BINS} bins: {bad.to_dict()}"
    assert df["bin"].between(1, N_BINS).all(), f"{sample}: bin numbers outside 1-{N_BINS}"
    v = df["value"].dropna()
    assert (v >= 0).all(), f"{sample}: negative normalised values"
    n_nan = df["value"].isna().sum()
    print(f"    [Check] {sample:18s}: {len(found)} chromosomes x {N_BINS} bins | "
          f"NaN (masked) bins: {n_nan} | median value {v.median():.3g}")


def read_norm_coverage(path):
    """
    Read a normalised per-bin coverage file in EITHER format, auto-detected:
      A) chrom_profile.py (C. elegans), tab-separated WITH header:
           chrom start end bin count unmasked_frac norm_count   -> uses norm_count
      B) 02BChromosome_Profiler style (Ascaris), 6 columns, NO header:
           Chromosome Start End BinNo Read Norm_Read            -> uses column 6
    Returns chrom | bin | value, and prints which format was found.
    """
    assert os.path.exists(path), f"file not found: {path}"
    first = open(path).readline().rstrip("\n").split("\t")
    if "norm_count" in first and "bin" in first:
        df = pd.read_csv(path, sep="\t", usecols=["chrom", "bin", "norm_count"],
                         dtype={"chrom": str})
        df = df.rename(columns={"norm_count": "value"})
        fmt = "chrom_profile.py table (header, norm_count)"
    else:
        # --- Validation: 6 columns and a numeric bin number in column 4
        assert len(first) >= 6, f"{path}: {len(first)} columns, expected 6 (BED-style)"
        assert first[3].isdigit(), (f"{path}: column 4 is '{first[3]}', expected a bin "
                                    f"number — is there a header line?")
        df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 3, 5],
                         names=["chrom", "bin", "value"],
                         dtype={"chrom": str, "bin": int, "value": float})
        fmt = "6-column BED (BinNo col 4, Norm_Read col 6)"
    print(f"[Load] {path}\n    format: {fmt}")
    return df


def load_celegans(path):
    df = read_norm_coverage(path)
    df = df[df["chrom"].isin(CE_CHROMS)]
    check_table(df, CE_NAME, CE_CHROMS)
    return df.assign(sample=CE_NAME)[["sample", "chrom", "bin", "value"]]


def load_ascaris(stage, path):
    df = read_norm_coverage(path)
    df = df[df["chrom"].isin(AS_CHROMS)]
    check_table(df, f"Ascaris {stage}", AS_CHROMS)
    return df.assign(sample=stage)[["sample", "chrom", "bin", "value"]]


# =============================================================================
# Scaling — the shared relative y-axis
# =============================================================================
def scale_profile(bin_mean, scale):
    """
    bin_mean: array of N_BINS per-bin means (autosomes averaged) for ONE sample.
    Returns the values on the shared relative scale (see module docstring).
    """
    if scale == "zscore":
        return stats.zscore(bin_mean, ddof=1, nan_policy="omit")
    med = np.nanmedian(bin_mean)
    assert med > 0, "median bin is 0 — cannot scale to the median"
    p = 0.01 * med                        # pseudocount: 1% of a typical bin
    return np.log2((bin_mean + p) / (med + p))


def bin_means(df):
    """chrom x bin matrix -> mean across chromosomes per bin (NaN-aware for masked bins)."""
    mat = df.pivot(index="chrom", columns="bin", values="value")
    assert mat.shape[1] == N_BINS
    return mat, np.nanmean(mat.to_numpy(), axis=0)


def build_profile(df, scale, rng):
    """
    Per-bin scaled profile for one sample, its LOWESS line, and a 95% CI band
    from bootstrapping chromosomes (resample autosomes with replacement,
    recompute the bin means and the scaling, refit LOWESS; 2.5th-97.5th pct).
    The CI shows how much the profile depends on WHICH chromosomes it averages.
    """
    mat, mean = bin_means(df)
    x = np.arange(1, N_BINS + 1)
    y = scale_profile(mean, scale)
    ok = np.isfinite(y)
    smooth = lowess(y[ok], x[ok], frac=LOWESS_FRAC, return_sorted=True)
    fit = np.interp(x, smooth[:, 0], smooth[:, 1])

    arr = mat.to_numpy()
    boots = np.empty((N_BOOT, N_BINS))
    for b in range(N_BOOT):
        pick = arr[rng.integers(0, arr.shape[0], arr.shape[0])]
        yb = scale_profile(np.nanmean(pick, axis=0), scale)
        okb = np.isfinite(yb)
        sb = lowess(yb[okb], x[okb], frac=LOWESS_FRAC, return_sorted=True)
        boots[b] = np.interp(x, sb[:, 0], sb[:, 1])
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)

    # --- Validation: the observed LOWESS should sit inside its own CI almost everywhere
    inside = ((fit >= lo - 1e-9) & (fit <= hi + 1e-9)).mean()
    print(f"    LOWESS inside its 95% CI at {inside:.0%} of bins (expect ~100%) | "
          f"range {np.nanmin(y):.2f} to {np.nanmax(y):.2f} | n chrom {arr.shape[0]}")
    return pd.DataFrame({"bin": x, "value": y, "lowess": fit, "ci_lo": lo, "ci_hi": hi})


# =============================================================================
# Arm vs center per chromosome
# =============================================================================
def arm_center(df):
    """Per chromosome: log2(mean of arm bins / mean of center bins), arms = both ends."""
    arm = (df["bin"] <= ARM_BINS) | (df["bin"] > N_BINS - ARM_BINS)
    g = df.assign(part=np.where(arm, "arm", "center")) \
          .groupby(["sample", "chrom", "part"])["value"].mean().unstack("part")
    # --- Validation: both parts have signal on every chromosome
    assert (g[["arm", "center"]] > 0).all().all(), "a chromosome has zero arm or center signal"
    g["log2_arm_center"] = np.log2(g["arm"] / g["center"])
    return g.reset_index()


def circular_shift_p(a, b):
    """
    Spearman rho(a, b) and a TWO-SIDED circular-shift permutation p:
    the fraction of the 99 rotations with |rho| >= |observed|, so a strong
    ANTI-correlation (opposite profiles) is significant too.
    With 99 rotations the smallest possible p is 1/100 = 0.01.
    """
    rho = stats.spearmanr(a, b, nan_policy="omit")[0]
    null = np.array([stats.spearmanr(np.roll(a, k), b, nan_policy="omit")[0]
                     for k in range(1, len(a))])
    p = (np.sum(np.abs(null) >= abs(rho)) + 1) / (len(null) + 1)
    return rho, p


# =============================================================================
# Plots
# =============================================================================
def save(fig, name):
    for ext in FORMATS:
        path = f"{OUTDIR}/{name}.{ext}"
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        assert os.path.getsize(path) > 0, f"empty figure: {path}"
        print(f"    Saved: {path}  ({os.path.getsize(path) / 1024:,.1f} KB)")
        SAVED.append(path)
    plt.close(fig)


def plot_overlay(profiles, scale, labels, chroms, tag):
    """LOWESS line + 95% CI band per sample; faint raw points; legend below."""
    ylab = ("log2 enrichment over median bin" if scale == "median"
            else "Z-score of bin mean")
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.axhline(0, color="#9a9a9a", lw=0.8, zorder=1)
    for s, prof in profiles.items():
        col = COLORS[s]
        ax.fill_between(prof["bin"], prof["ci_lo"], prof["ci_hi"], color=col,
                        alpha=0.15, linewidth=0, zorder=2)
        ax.scatter(prof["bin"], prof["value"], s=8, color=col, alpha=0.3,
                   linewidths=0, zorder=2)
        ax.plot(prof["bin"], prof["lowess"], color=col, lw=2,
                ls=LINESTYLE.get(s, "-"), label=labels[s], zorder=3)
    ax.set_xlim(0, N_BINS + 1)
    ax.set_xlabel("Relative chromosome position (bin 1 = left end, 100 = right end)")
    ax.set_ylabel(ylab)
    ax.set_title(f"R-loop chromosome profile: C. elegans vs Ascaris ({chroms})")
    # legend below the axes so it can never cover a peak; the dashed C. elegans
    # line is the second cue besides colour
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14),
              ncol=len(profiles))
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    save(fig, f"species_profile_{scale}{tag}")


ERROR_LABEL = {"sd": "mean ± SD", "sem": "mean ± SEM", "ci95": "mean ± 95% CI"}


def mean_and_error(v, kind):
    """
    Mean of the per-chromosome values and the half-length of its error bar:
      sd   : standard deviation (ddof=1) — spread of chromosomes around the mean
      sem  : SD / sqrt(n)               — uncertainty of the mean itself
      ci95 : t(0.975, n-1) x SEM         — 95% confidence interval of the mean
    Returns (mean, error); error is NaN when n < 2 (no spread to estimate).
    """
    v = np.asarray(v, dtype=float)
    n = len(v)
    m = float(np.mean(v))
    if n < 2:
        return m, np.nan
    sd = float(np.std(v, ddof=1))
    if kind == "sd":
        return m, sd
    sem = sd / np.sqrt(n)
    return m, (sem if kind == "sem" else float(stats.t.ppf(0.975, n - 1)) * sem)


def plot_armcenter(ac, order, labels, chroms, tag, error="sd"):
    """
    One dot per chromosome; black bar = mean, whiskers = SD / SEM / 95% CI
    (--error). 0 = arms equal to center.
    """
    fig, ax = plt.subplots(figsize=(1.6 * len(order) + 2, 5))
    rng = np.random.default_rng(SEED)
    ax.axhline(0, color="#9a9a9a", lw=0.8)
    for i, s in enumerate(order):
        v = ac.loc[ac["sample"] == s, "log2_arm_center"].to_numpy()
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=40, color=COLORS[s],
                   edgecolor="white", linewidth=1, zorder=3)
        m, err = mean_and_error(v, error)
        ax.hlines(m, i - 0.28, i + 0.28, color="#333333", lw=2, zorder=4)
        if np.isfinite(err):
            ax.errorbar(i, m, yerr=err, fmt="none", ecolor="#333333", elinewidth=1.5,
                        capsize=8, capthick=1.5, zorder=4)
        else:
            print(f"    note: {labels[s]} has n = {len(v)} — no error bar")
        print(f"    {labels[s]:18s}: n = {len(v):2d} | {ERROR_LABEL[error]}: "
              f"{m:+.3f} ± {err:.3f}")
    ax.set_xticks(range(len(order)), [labels[s] for s in order])
    ax.set_ylabel(f"log2(arm / center)\narms = bins 1–{ARM_BINS} + "
                  f"{N_BINS - ARM_BINS + 1}–{N_BINS}")
    # say what the bars are on the figure itself, so it is never ambiguous
    ax.text(0.99, 0.01, f"dots = chromosomes; bar = {ERROR_LABEL[error]}",
            transform=ax.transAxes, ha="right", va="bottom", color="#555555",
            fontsize=plt.rcParams["legend.fontsize"])
    ax.set_title(f"Arm vs center R-loop signal per chromosome ({chroms})")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    save(fig, f"species_armcenter{tag}")


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="C. elegans vs Ascaris chromosome R-loop profiles")
    ap.add_argument("--scale", choices=["median", "zscore"], default="median",
                    help="shared y-axis: log2 over median bin (default) or z-score")
    ap.add_argument("--ce-file", default=CE_FILE,
                    help="C. elegans normalised coverage file (100 bins/chromosome)")
    ap.add_argument("--as-files", default=None,
                    help="Ascaris files as stage=path,stage=path (stages must be 55hr, "
                         "65hr and/or 5day for the colours); default = AS_FILES")
    ap.add_argument("--chroms", choices=list(CHROM_SETS), default="autosomes",
                    help="autosomes (default; C. elegans chrI-V, Ascaris chr1-19), "
                         "X (chrX / chrX1-X5) or all")
    ap.add_argument("--error", choices=list(ERROR_LABEL), default="sd",
                    help="arm/center error bars: sd (default), sem or ci95")
    ap.add_argument("--font-size", type=float, default=12, help="base font size (pt)")
    args = ap.parse_args()
    set_font_size(args.font_size)
    CE_CHROMS, AS_CHROMS = CHROM_SETS[args.chroms]["ce"], CHROM_SETS[args.chroms]["as"]
    # file-name tag: nothing for the default, so earlier autosome outputs keep their names
    tag = "" if args.chroms == "autosomes" else f"_{args.chroms}"
    print(f"[Check] chromosomes ({args.chroms}): C. elegans {CE_CHROMS} | "
          f"Ascaris {AS_CHROMS[0]}..{AS_CHROMS[-1]} ({len(AS_CHROMS)})")
    if len(CE_CHROMS) == 1:
        print("    NOTE: C. elegans has ONE chromosome in this set — its CI band has no "
              "width (nothing to resample) and per-chromosome tests are not possible.")
    os.makedirs(OUTDIR, exist_ok=True)
    rng = np.random.default_rng(SEED)
    print(f"[Check] scale={args.scale} | bootstrap={N_BOOT} | arms={ARM_BINS} bins each end")
    if args.as_files:
        AS_FILES = dict(item.split("=", 1) for item in args.as_files.split(",") if item)
        unknown = set(AS_FILES) - set(COLORS)
        assert not unknown, f"--as-files: no colour for stage(s) {unknown}; add them to COLORS"

    # ---- 1. Load and validate ----------------------------------------------------
    tables = {CE_NAME: load_celegans(args.ce_file)}
    for st, path in AS_FILES.items():
        tables[st] = load_ascaris(st, path)
    order = list(tables)
    labels = {CE_NAME: CE_NAME, **{st: f"Ascaris {st}" for st in AS_FILES}}
    assert set(order) <= set(COLORS), f"no colour for {set(order) - set(COLORS)}"

    # ---- 2. Profiles on the shared scale ----------------------------------------
    print(f"\n[2] Profiles ({args.scale} scale) with {N_BOOT} chromosome bootstraps")
    profiles = {}
    for s in order:
        print(f"  {labels[s]}")
        profiles[s] = build_profile(tables[s], args.scale, rng)

    # Ascaris PDE caveat: how do the chromosome-end bins look?
    print(f"\n[Check] end bins (1-{END_BINS} and {N_BINS - END_BINS + 1}-{N_BINS}) "
          f"vs whole profile, on the {args.scale} scale:")
    for s, p in profiles.items():
        ends = p.loc[(p["bin"] <= END_BINS) | (p["bin"] > N_BINS - END_BINS), "value"]
        print(f"    {labels[s]:18s}: ends mean {ends.mean():+.2f} | "
              f"whole-profile median {p['value'].median():+.2f}")
    print("    (Ascaris bins are germline chromosomes: after PDE the eliminated ends are "
          "lost, so low end values at later stages can be biological, not technical.)")

    tsv = pd.concat([p.assign(sample=labels[s]) for s, p in profiles.items()])
    tsv.to_csv(f"{OUTDIR}/species_profile_{args.scale}{tag}.tsv", sep="\t", index=False)
    SAVED.append(f"{OUTDIR}/species_profile_{args.scale}{tag}.tsv")
    plot_overlay(profiles, args.scale, labels, args.chroms, tag)

    # ---- 3. Arm vs center --------------------------------------------------------
    print(f"\n[3] Arm vs center (log2 of mean arm bins / mean center bins, per chromosome)")
    ac = arm_center(pd.concat(tables.values()))
    ac.to_csv(f"{OUTDIR}/species_armcenter{tag}.tsv", sep="\t", index=False)
    SAVED.append(f"{OUTDIR}/species_armcenter{tag}.tsv")
    plot_armcenter(ac, order, labels, args.chroms, tag, args.error)

    # ---- 4. Statistics -----------------------------------------------------------
    print("\n[4] Statistics")
    rows = []
    ce_y = profiles[CE_NAME]["value"].to_numpy()
    ce_ac = ac.loc[ac["sample"] == CE_NAME, "log2_arm_center"].to_numpy()
    for s in order:
        v = ac.loc[ac["sample"] == s, "log2_arm_center"].to_numpy()
        w = stats.wilcoxon(v) if len(v) >= 5 else None
        row = {"sample": labels[s], "n_chrom": len(v),
               "mean_log2_arm_center": round(float(np.mean(v)), 3),
               "sd_log2_arm_center": round(float(np.std(v, ddof=1)), 3) if len(v) > 1 else np.nan,
               "median_log2_arm_center": round(float(np.median(v)), 3),
               "wilcoxon_vs0_p": float(f"{w.pvalue:.3g}") if w else np.nan}
        if s != CE_NAME:
            rho, p_perm = circular_shift_p(profiles[s]["value"].to_numpy(), ce_y)
            mw = stats.mannwhitneyu(v, ce_ac, alternative="two-sided", method="exact")
            row.update({"spearman_vs_celegans": round(float(rho), 3),
                        "circular_shift_p": float(f"{p_perm:.3g}"),
                        "mannwhitney_armcenter_vs_celegans_p": float(f"{mw.pvalue:.3g}")})
        rows.append(row)
    st = pd.DataFrame(rows)
    print(st.to_string(index=False))
    print("    Notes: C. elegans has only 5 autosomes, so its Wilcoxon p cannot go below "
          "0.0625 (all 5 the same sign); read its median and dots, not just p.")
    st.to_csv(f"{OUTDIR}/species_compare_stats{tag}.tsv", sep="\t", index=False)
    SAVED.append(f"{OUTDIR}/species_compare_stats{tag}.tsv")

    # ---- Done --------------------------------------------------------------------
    print(f"\n[Done] {len(SAVED)} files written:")
    for p in SAVED:
        assert os.path.exists(p) and os.path.getsize(p) > 0, f"missing/empty: {p}"
        print(f"    {os.path.getsize(p) / 1024:>8,.1f} KB  {p}")
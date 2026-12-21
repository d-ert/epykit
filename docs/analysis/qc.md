# Quality Control

`ep.tl.qc(md)` populates `md.obs` with per-sample QC metrics and caches
detailed QC tables in `md.uns`. The default call is fast and non-destructive;
clinical checks are opt-in keyword-only flags.

## Basic Usage

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)
ep.pp.filter_coverage(md)
ep.pp.set_unite_type(md)

# Default QC: global methylation + coverage uniformity
ep.tl.qc(md)

print(md.obs)
```

The default call computes and stores:

- **Global methylation** -- Per-sample, per-context global methylation levels
  with MAD-based outlier detection. Joins `global_methylation` (CpG context)
  onto `md.obs` and stores the full table in `md.uns["qc_global_methylation"]`.
- **Coverage uniformity** -- Per-chromosome and genome-wide breadth-of-coverage
  statistics (`mean_coverage`, `frac_ge_1x`, `frac_ge_5x`, `frac_ge_10x`,
  `low_coverage_flag`). Joins the `chrom="genome"` summary onto `md.obs` and
  stores the full table in `md.uns["qc_coverage_uniformity"]`.
- **Bisulfite conversion rate** -- Computed when `chh_context_store` is
  provided (see below).
- **Long-read bedMethyl QC** -- For ONT `bedmethyl` inputs, `tl.qc(md)`
  automatically joins `mod_fail_rate`, `other_mod_rate`, `mismatch_rate`,
  `deletion_rate`, and `nocall_rate` onto `md.obs` and stores the full counts
  table in `md.uns["longread_qc"]` (accumulated from columns 10–18 during
  ingestion; see [Long-read QC metrics](longread.md#long-read-qc-metrics)).

## Bisulfite Conversion Rate

Conversion rate estimation requires CHH-context methylation data stored in a
separate Parquet store. Pass the path via `chh_context_store`:

```python
ep.tl.qc(md, chh_context_store="path/to/chh_store")
```

This adds a `bisulfite_conversion_rate` column to `md.obs` (`1 - mean(CHH beta)`).

!!! note "Reported, not applied"
    The conversion rate is **reported** in `md.obs`, the QC dashboard, and
    the HTML report, but it is **not** used to rescale read counts before
    testing. This matches the default behaviour of methylKit and the bsseq
    family (`read.bismark`, etc.), which leave count-level correction to
    the user. For a well-converted library (>=99.5%) the correction is
    statistically negligible; for a poorly converted one the right action
    is usually to re-prep the library.

## Clinical Checks

Clinical checks are opt-in via keyword-only `run_*` flags to keep the default
call fast.

### Sex Check

```python
ep.tl.qc(md, run_sex_check=True, expected_sex_col="reported_sex")
```

Computes coverage-weighted mean CpG beta on chrX (`chrX` or `X`, sites with
`coverage >= 5`) for each sample and classifies samples by 1D largest-gap
clustering (females have higher chrX methylation due to X inactivation;
single-sex or single-sample cohorts fall back to a fixed threshold of `0.25`
when Hartigan's dip test indicates unimodality). When `expected_sex_col` names
a column in `md.obs`, mismatches are flagged.

Results:

- `md.obs` gains columns `inferred_sex` and `sex_mismatch`.
- `md.uns["qc_sex_check"]` holds the full per-sample sex-check DataFrame
  (`sample_id`, `mean_chrx_beta`, `inferred_sex`, `expected_sex`, `mismatch`).

### Intermediate-Beta / Contamination Score

```python
ep.tl.qc(md, run_contamination=True)
```

Computes the fraction of well-covered CpGs (`coverage >= 10`) with intermediate
beta (`0.2 < beta < 0.8`).

!!! warning "Confounded by normal biology"
    `contamination_estimate()` reports an **intermediate-beta fraction**, not a
    validated contamination estimator. Intermediate beta is also produced by
    cell-type heterogeneity in bulk tissue, allele-specific methylation (ASM),
    imprinting, and copy-number variation (CNV). A heterogeneous but clean
    tissue scores high, while a contaminated homogeneous sample can score low.
    Treat `contamination_score` as a coarse, within-tissue QC flag only; for
    validated contamination estimation use a genotype/SNP-VAF method.

Results:

- `md.obs` gains a `contamination_score` column.

### Sample Correlation

```python
ep.tl.qc(md, run_sample_correlation=True, correlation_method="spearman")
```

Computes all-vs-all pairwise beta correlations across intersected CpGs
(`coverage >= 10`, capped at a deterministic 200,000-CpG random panel by
default to bound memory) for sample-swap detection. An anomalously low minimum
off-diagonal correlation suggests a mislabelled or outlier sample.

Results:

- `md.obs` gains a `min_pairwise_corr` column.
- `md.uns["qc_sample_correlation"]` holds the full long-form correlation
  DataFrame (`sample_a`, `sample_b`, `correlation`).

### All Clinical Checks at Once

```python
ep.tl.qc(
    md,
    chh_context_store="path/to/chh_store",
    run_sex_check=True,
    expected_sex_col="reported_sex",
    run_contamination=True,
    run_sample_correlation=True,
    correlation_method="spearman",
)
```

## Standalone QC Functions

Each QC metric is available in the `epykit.qc` submodule and re-exported at the
top level of `epykit` (with two shorter names in `epykit.qc` mapped to
disambiguated top-level aliases):

| `epykit.qc` function | Top-level `ep.*` export | Description |
|---|---|---|
| `epykit.qc.bisulfite_conversion_rate(store, sample, chh_store)` | `ep.bisulfite_conversion_rate` | Conversion rate from CHH context |
| `epykit.qc.global_methylation_report(store, samples)` | `ep.global_methylation_report` | Per-sample, per-context global methylation |
| `epykit.qc.coverage_uniformity(store, sample)` | `ep.coverage_uniformity` | Per-chromosome & genome coverage breadth |
| `epykit.qc.sex_check(store, samples)` | `ep.sex_check` | chrX-based sex inference |
| `epykit.qc.contamination_estimate(store, sample)` | `ep.contamination_estimate` | Fraction of sites with `0.2 < beta < 0.8` |
| `epykit.qc.sample_correlation(store, samples)` | `ep.sample_correlation_qc` | Pairwise sample-vs-sample correlation matrix |
| `epykit.qc.power(...)` | `ep.power_calc` | Exact two-sample non-central *t* power / sample-size calculator |

## Power Calculator

`ep.power_calc()` (also `epykit.qc.power()`) computes either the statistical
power for a given `n_per_group` or the minimum `n_per_group` (integer `>= 2`)
required to reach a target `power`.

```python
import epykit as ep

# How many samples per group to detect a 10% meth diff at 80% power
# (overdispersion phi=2.5, 1,000,000 genome-wide tests)?
n = ep.power_calc(
    meth_diff=0.10,
    coverage=20,
    power=0.80,
    dispersion=2.5,
    n_tests=1_000_000,
)
print(f"Need {n} samples per group")

# What single-locus power do I have with 5 samples per group?
pwr = ep.power_calc(meth_diff=0.10, coverage=20, n_per_group=5, dispersion=2.0)
print(f"Power = {pwr:.2f}")
```

The model uses the **exact two-sample non-central *t*-test** (`df = 2(n - 1)`),
combining overdispersed binomial sampling variance with between-replicate
biological variance:

$$\text{sd}_{\text{single}} = \sqrt{\frac{\phi \cdot \beta (1 - \beta)}{\text{coverage}} + \sigma_{\text{rep}}^2}, \qquad d = \frac{|\Delta\beta|}{\text{sd}_{\text{single}}}, \qquad \text{ncp} = d\sqrt{\frac{n}{2}}$$

When `n_tests` is provided, the critical value is evaluated at the
Bonferroni-adjusted per-test level `alpha / n_tests`.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `meth_diff` | float | required | Expected methylation difference $\Delta\beta$ |
| `coverage` | float | required | Mean per-CpG read depth (`> 0`) |
| `n_per_group` | int \| None | `None` | Samples per group (returns achieved power) |
| `power` | float \| None | `None` | Keyword-only. Target power (returns minimum `n_per_group >= 2`) |
| `alpha` | float | `0.05` | Keyword-only. Per-test significance level before `n_tests` adjustment |
| `baseline_beta` | float | `0.5` | Keyword-only. Baseline methylation level (0.5 = worst-case binomial variance) |
| `replicate_sd` | float | `0.05` | Keyword-only. Between-replicate biological SD ($\sigma_{\text{rep}}$) |
| `dispersion` | float | `1.0` | Keyword-only. Overdispersion multiplier ($\phi$) on binomial variance (real WGBS is typically 1.5--5) |
| `n_tests` | int \| None | `None` | Keyword-only. Number of CpGs tested; applies Bonferroni `alpha / n_tests` when set |
| `two_sided` | bool | `True` | Keyword-only. Two-sided test |

Provide exactly one of `n_per_group` or `power`.

## `ep.tl.qc()` Parameters

All parameters after `chh_context_store` are keyword-only.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | MethylData | required | Analysis object |
| `chh_context_store` | str \| None | `None` | Path to CHH-context Parquet store |
| `run_sex_check` | bool | `False` | Keyword-only. Enable chrX sex inference |
| `run_contamination` | bool | `False` | Keyword-only. Enable intermediate-beta fraction score (`0.2 < beta < 0.8`) |
| `run_sample_correlation` | bool | `False` | Keyword-only. Enable pairwise sample correlation |
| `correlation_method` | str | `"spearman"` | Keyword-only. Correlation method (`"spearman"` or `"pearson"`) |
| `expected_sex_col` | str \| None | `None` | Keyword-only. Column in `md.obs` with reported sex for mismatch detection |
| `tsv` | str \| None | `None` | Keyword-only. Write `md.obs` QC summary to this path when set (tab-delimited unless ending in `.csv`) |
| `csv` | str \| None | `None` | Keyword-only. Deprecated alias for `tsv` (emits `DeprecationWarning`) |

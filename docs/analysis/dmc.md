# DMC Calling

`ep.tl.dmc(md)` runs per-CpG differential methylation calling and stores the
result in `md.varm["dmc_<test>"]` (or `md.varm["dmc_glm_contrast"]` when
`formula=` or `contrast=` is used). It supports 4 statistical backends,
automatic test selection, covariate adjustment, empirical FDR, streaming
`DMCStore` persistence, and distributed execution.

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

# Default: auto-selects lr at n>=2, fisher at n=1 (requires allow_n1=True)
ep.tl.dmc(md)

# Access results
dmc_results = md.dmc  # shorthand for md.get_dmc() -> md.varm["dmc_lr"]
print(f"Tested {len(dmc_results):,} CpG sites")
```

### Saving to TSV

`tl.dmc` writes a human-readable TSV **by default** -- `ep.tl.dmc(md)` emits
significant DMCs (`q < tsv_alpha`) to `<analysis_root>/results/dmc.significant.tsv`.
Redirect, switch to the full table, or disable with `tsv=` and `tsv_full=`:

```python
ep.tl.dmc(md, test="lr")                                              # -> <root>/results/dmc.significant.tsv (filtered)
ep.tl.dmc(md, test="lr", tsv="results/dmc.tsv")                       # explicit path (filtered)
ep.tl.dmc(md, test="lr", tsv="results/dmc_all.tsv", tsv_full=True)    # writes full table instead of filtered
ep.tl.dmc(md, test="lr", tsv=False)                                   # skip auto-emit
```

Set `EPYKIT_NO_AUTO_TSV=1` to suppress the default globally. Auto-emit is
skipped silently when there is no `analysis_root` or when `materialize=False`.

For finer control, call the writer directly or export all tables at once:

```python
from epykit import export

export.dmc_to_tsv(md, "results/dmc.tsv", alpha=0.05)  # single table
md.export_tables("results/tables")                    # DMC + DMR + QC
```

Output is tab-delimited by default; a `.csv` path suffix switches to commas.
See [Tabular Exports](../export/tables.md) for details. (`csv`, `csv_full`,
`csv_alpha` are deprecated aliases that emit `DeprecationWarning`.)

## Test Backends

epykit ships 4 public statistical backends for DMC calling (plus `"auto"`):

| Test | Description | When to use |
|------|-------------|-------------|
| `lr` (default) | Quasi-binomial LR with McCullagh-Nelder dispersion | `n >= 2`, general purpose |
| `glm` | Batched CPU IRLS binomial GLM | Covariate adjustment (`formula=` / `contrast=` routes to `glm_contrast`) |
| `welch_t` | Welch *t*-test on per-replicate raw beta | Fast exploratory check; ignores count uncertainty |
| `fisher` | Pooled Fisher exact test | `n = 1` exploratory fallback only |

!!! note "Engines removed in 0.7.5"
    `logit_t` (use `welch_t`), `bb_lr` (use `lr`), `score` (use `lr`), and
    `cmh` (use `formula="~ group + batch"`). All four raise `ValueError` with
    a migration hint.

### Auto-Selection Logic

When `test="auto"` (the default):

- **`formula=` or `contrast=` supplied** -- runs the `glm_contrast` path and
  stores results in `md.varm["dmc_glm_contrast"]`.
- **`n >= 2` per group** -- selects `lr` (quasi-binomial likelihood-ratio).
- **`n = 1` per group** -- requires `allow_n1=True` (otherwise raises
  `ValueError`) and falls back to `fisher`.

```python
# Explicit test selection
ep.tl.dmc(md, test="lr")

# n=1 fallback (requires explicit opt-in)
ep.tl.dmc(md, test="auto", allow_n1=True)
```

!!! warning "Fisher exact at n=1"
    The `fisher` test pools reads across replicates and ignores
    between-replicate variance. P-values are anti-conservative and should
    not be reported as evidence of differential methylation.

## Dispersion Strategies

The `dispersion` parameter controls how the overdispersion parameter $\phi$ is
estimated for the `lr` and `glm` / `glm_contrast` tests:

| Strategy | Description |
|----------|-------------|
| `"eb"` (default) | Coverage-aware, methylation-stratified, Phipson-robust Beta-Binomial empirical-Bayes moderation for `test="lr"`: estimates trimmed biological dispersion $\rho_0(\hat\pi)$ across methylation bins, accounts for per-site read-depth variation via exact Cochran/Kish weights (including one-group boundary sites), and reduces prior weight at upper-tail variance outliers (SNP/mQTL CpGs). (`glm` / `glm_contrast` continue to use Smyth log-*F* moderation.) |
| `"site"` | Unmoderated per-site Pearson dispersion $\hat\phi_i = \chi^2_i / \text{df}_i$ (where $\text{df}_i = n_{\text{valid,case}} + n_{\text{valid,ctrl}} - 2$, e.g. 4 df at $n=3$ vs $3$). |
| `"chrom"` | Single chromosome-pooled $\hat\phi$ shared across every site on the chromosome. |
| `"shrink"` | James-Stein-style weighted average of per-site $\hat\phi_i$ toward the chromosome-pooled mean using a fixed pseudo-df weight (`4.0`). |

```python
# Use unmoderated per-site dispersion
ep.tl.dmc(md, dispersion="site")
```

## Empirical FDR

Permutation-based empirical FDR shuffles treatment/control labels `n_perm`
times, replays the exact binary engine configuration (including `smoothing`
and `sep_fallback`), and adds `empirical_pvalue` and `empirical_qvalue`
columns (Westfall-Young min-P FWER construction).

```python
ep.tl.dmc(md, empirical_fdr=True, n_perm=100, perm_seed=42, perm_n_jobs=4)
```

!!! note
    `empirical_fdr=True` is not supported with `formula=` / `contrast=`
    (label shuffling invalidates the covariate design) or with
    `materialize=False`.

## Output Columns

The result DataFrame (`md.varm["dmc_<test>"]`, or `md.varm["dmc_glm_contrast"]`
when `formula=` / `contrast=` is used) contains:

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `pos` | int | Genomic position (0-based) |
| `strand` | str | Strand (`"+"`, `"-"`, or `"*"` when unknown / position-merged without a reference FASTA) |
| `n_case` | int | Total number of samples in the treatment group |
| `n_control` | int | Total number of samples in the control group |
| `n_valid_case` | int | Treatment samples with positive coverage at this site |
| `n_valid_control` | int | Control samples with positive coverage at this site |
| `mean_beta_case` | float | Equal-weight mean beta across covered treatment samples |
| `mean_beta_control` | float | Equal-weight mean beta across covered control samples |
| `meth_diff` | float | Methylation difference (`case - control`; covariate-adjusted on single-coef GLM paths) |
| `meth_diff_ci_lo` | float | Lower 95% CI bound on `meth_diff` |
| `meth_diff_ci_hi` | float | Upper 95% CI bound on `meth_diff` |
| `pvalue` | float | Raw per-CpG p-value |
| `qvalue` | float | Multiple-testing adjusted q-value (`fdr_method`) |
| `reject` | bool | Rejection indicator at `alpha = 0.05` from multiple-testing correction |
| `log2_odds_ratio_pooled` | float | Pooled log2 odds ratio (emitted by `lr`, `fisher`, and `welch_t`) |
| `coef_treatment_log2` | float | Logit coefficient in log2 units (emitted by `glm` and `glm_contrast`) |
| `log2_odds_ratio` | float | **Deprecated.** Transitional NaN-filled column retained in 1.0 and scheduled for removal in a future major release. Every `tl.dmc` call emits a `FutureWarning`; use `log2_odds_ratio_pooled` or `coef_treatment_log2`. See [Deprecations](../reference/deprecations.md). |

Additional optional columns:

- **GLM single-coefficient contrast** (`formula=` / `contrast=`): adds
  `coef_treatment` and `coef_se` (dispersion-scaled).
- **GLM multi-group contrast** (`k > 1`): adds `f_stat`, `df1`, `df2`,
  `mean_beta_<level>`, and `meth_diff_max`. See
  [Covariate & Multi-group Contrasts](covariates.md).
- **`neighbour_combine=True`**: preserves raw `pvalue` / `qvalue` and adds
  `pvalue_combined`, `pvalue_combined_n_neighbours`, `qvalue_combined`, and
  `qvalue_combined_reject`.
- **`empirical_fdr=True`**: adds `empirical_pvalue` and `empirical_qvalue`.

## Spatial Hybrid Smoothing (Default for `test="lr"`)

`smoothing=True` is the **default** for `test="lr"` (disable with
`smoothing=False` in Python or `--no-smoothing` on the CLI). In the same
streaming pass over each sample, epykit computes per-sample tricube-weighted
arcsine transforms over `+/- smoothing_span_bp // 2` bp (default span `500` bp),
accumulates them with inverse-variance weighted Welford statistics, fits a
depth- and methylation-trended Phipson-robust empirical-Bayes moderated *t*-test,
applies a focal-site bleed guard (`raw_diff * sm_diff > 0` and
`p_raw < 0.25`), and combines with the raw per-CpG LR test using the Cauchy
combination test (Liu & Xie 2020).

This preserves unbiased raw effect sizes (`mean_beta_*`, `meth_diff`,
`log2_odds_ratio_pooled`) and CIs while recovering DMR-embedded CpGs at high
precision, maintaining isolated-DMC power, and controlling null false positives
under spatial co-methylation.

```python
ep.tl.dmc(md, test="lr")                    # default: smoothing=True, span=500 bp
ep.tl.dmc(md, test="lr", smoothing=False)   # strictly single-CpG robust BB-EB
```

Smoothed and unsmoothed runs write separate `DMCStore` directories
(`.cache/dmc/lr_smooth/` vs `.cache/dmc/lr/`), so they never collide. Both
knobs are recorded in `md.uns["dmc"]` and included in the `resumable=True`
fingerprint (the span only while `smoothing=True`). Other engines and the
`formula=` / `contrast=` path do not read these knobs.

### Deprecated Smoothed-Input Mode (`use_smoothed=True`)

`use_smoothed=True` runs on pseudo-counts derived from a prior
`ep.pp.smooth(md)` call and stores results in `md.varm["dmc_<test>_smoothed"]`.
It is **deprecated** (`DeprecationWarning`, scheduled for removal in a future
minor release) because replacing raw counts with BSmooth-averaged values washes
out genuine per-CpG signal. Prefer `smoothing=True` with `test="lr"` instead.

## Canonical Chromosomes Only

`canonical_only=True` keeps only the fixed human-style chromosome set
(`1`--`22`, `X`, `Y`, `M`/`MT`, with or without a `chr` prefix) from the
auto-detected store partitions before the engine and before multiple-testing
correction. It applies on both the binary and `formula=` / `contrast=` paths,
and the same resolved list is handed to every `empirical_fdr` permutation. One
INFO line names the dropped contigs.

```python
ep.tl.dmc(md, test="lr", canonical_only=True)
```

An explicit `chromosomes=` list, including an empty one, takes precedence over
`canonical_only`. The setting is recorded in `md.uns["dmc"]["canonical_only"]`
and included in both the `DMCStore` cache signature and the `resumable=True`
fingerprint.

## Streaming Memory Contract (`materialize=False`)

DMC computation always writes a per-chromosome `DMCStore` under
`<analysis_root>/.cache/dmc/<test>/` and runs multiple-testing correction
streaming per chromosome. By default (`materialize=True`), `tl.dmc` then
assembles the full Polars DataFrame onto `md.varm` (~700 MB at 22M CpGs).

Pass `materialize=False` to keep peak memory at O(largest chromosome)
end-to-end: the result stays on disk in `md.dmc_store` (streamed directly by
`ep.tl.dmr(method="chain_merge")` / `sliding_window`), and `md.dmc` only
materialises on demand when accessed. `materialize=False` is incompatible with
`neighbour_combine=True`, `empirical_fdr=True`, `use_smoothed=True`, and the
`formula=` / `contrast=` path (raises `ValueError`), and suppresses TSV
auto-export.

## Resumable Computation

For long-running binary analyses, `resumable=True` participates in the
pipeline checkpoint manifest (`<analysis_root>/.epykit_manifest.json`). When
an earlier call matches the input fingerprint, the cached sidecar Parquet is
loaded from `.epykit_results/` and compute is skipped.

```python
ep.tl.dmc(md, resumable=True)
```

The fingerprint covers the store signature, sample lists, `test`,
`chromosomes`, `canonical_only`, `unite`, `min_samples_*`, `dispersion`,
`reference`, `fdr_method`, `empirical_fdr` / `n_perm` / `perm_seed`,
`sep_fallback` / `sep_threshold`, `neighbour_combine` / `neighbour_bp`, and
`smoothing` (plus `smoothing_span_bp` when enabled).

## Key Parameters

Parameters marked **keyword-only** must be passed by name.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | MethylData | required | Analysis object |
| `test` | str | `"auto"` | `"auto"`, `"lr"`, `"glm"`, `"welch_t"`, `"fisher"` |
| `chromosomes` | list[str] \| None | `None` | Restrict to specific chromosomes; takes precedence over `canonical_only` |
| `min_samples_treatment` | int \| None | `None` (0) | Minimum covered treatment replicates per site |
| `min_samples_control` | int | `0` | Minimum covered control replicates per site |
| `dispersion` | str | `"eb"` | Dispersion strategy: `"eb"`, `"site"`, `"chrom"`, `"shrink"` |
| `reference` | str | `"adaptive"` | Reference distribution for `lr`/`glm`: `"adaptive"` (F where $\hat\phi > 1$, $\chi^2$ otherwise), `"F"`, or `"chi2"` |
| `allow_n1` | bool | `False` | Permit `n = 1` per group (anti-conservative Fisher fallback) |
| `formula` | str \| None | `None` | Patsy Wilkinson formula on `md.obs` (routes to `glm_contrast`) |
| `contrast` | str \| ndarray \| None | `None` | Contrast name, factor, linear combination, or `(k, p)` matrix |
| `covariates` | list[str] \| None | `None` | Convenience nuisance covariate column names |
| `treatment_col` | str | `"treatment"` | Binary 0/1 treatment column in `md.obs` |
| `empirical_fdr` | bool | `False` | Run Westfall-Young permutation empirical FDR (binary path only) |
| `n_perm` | int | `100` | Number of permutations for `empirical_fdr` |
| `perm_seed` | int | `42` | RNG seed for label permutations |
| `perm_n_jobs` | int | `1` | Parallel jobs for permutations |
| `backend` | str | `"sequential"` | Keyword-only. Execution backend: `"sequential"`, `"dask"`, `"ray"` |
| `n_workers` | int \| None | `None` | Keyword-only. Worker pool size for distributed backends |
| `glm_backend` | str | `"cpu"` | Keyword-only. GLM IRLS execution backend (`"cpu"` only) |
| `resumable` | bool | `False` | Keyword-only. Enable checkpoint/resume via `.epykit_manifest.json` |
| `materialize` | bool | `True` | Keyword-only. Materialize full table onto `md.varm`; `False` keeps only streaming `DMCStore` |
| `use_smoothed` | bool | `False` | Keyword-only. **Deprecated** BSmooth/Gaussian pseudo-count path (prefer `smoothing=True`) |
| `smoothing` | bool | `True` | Keyword-only. Spatial-correlation-exact tricube hybrid smoothing for `test="lr"`; pass `False` for strictly single-CpG inference |
| `smoothing_span_bp` | int | `500` | Keyword-only. Full smoothing window in bp (used only when `smoothing=True`) |
| `canonical_only` | bool | `False` | Keyword-only. Restrict auto-detected partitions to human-style canonical chromosomes |
| `fdr_method` | str | `"fdr_bh"` | Keyword-only. Multiple-testing method: `"fdr_bh"`, `"fdr_by"`, `"fdr_tsbh"`, `"fdr_tsbky"`, `"fdr_storey"` |
| `neighbour_combine` | bool | `False` | Keyword-only. Signed Stouffer combination of nearby CpG p-values within `neighbour_bp` |
| `neighbour_bp` | int | `500` | Keyword-only. Window size in bp for `neighbour_combine` |
| `sep_fallback` | bool | `False` | Keyword-only. Fisher fallback on quasi-complete-separation sites with `|meth_diff| >= sep_threshold` |
| `sep_threshold` | float | `0.9` | Keyword-only. Minimum `|meth_diff|` required to trigger `sep_fallback` |
| `reference_level` | str \| None | `None` | Keyword-only. Override patsy's alphabetical reference level for the first categorical factor in `formula` |
| `tsv` | str \| bool \| None | `None` | Keyword-only. Auto-emits `<analysis_root>/results/dmc.significant.tsv` when `None`/`True`; `False` disables; path string overrides (`.csv` switches delimiter to commas) |
| `tsv_full` | bool | `False` | Keyword-only. When `True`, write all tested CpGs instead of filtering to `q < tsv_alpha` |
| `tsv_alpha` | float | `0.05` | Keyword-only. Significance cutoff when `tsv_full=False` |
| `csv`, `csv_full`, `csv_alpha` | | | Keyword-only. Deprecated aliases for `tsv`, `tsv_full`, `tsv_alpha` |

## Distributed Execution

The `backend` parameter controls per-chromosome parallelism:

- `"sequential"` (default) -- One chromosome at a time on the calling process.
- `"dask"` -- One task per chromosome via Dask (`pip install 'epykit[distributed]'`).
- `"ray"` -- One task per chromosome via Ray (`pip install 'epykit[ray]'`).

```python
ep.tl.dmc(md, backend="dask", n_workers=8)
```

`glm_backend="cpu"` runs batched NumPy IRLS on CPU (the only supported target
in this build).

## Covariate Adjustment and Multi-group Contrasts

See [Covariate & Multi-group Contrasts](covariates.md) for `formula=`,
`contrast=`, and `reference_level=` usage.

## Neighbour-Aware p-Value Combining

When `neighbour_combine=True`, epykit combines p-values across nearby CpGs on
the same chromosome within `neighbour_bp` bp (default `500` bp) using signed
Stouffer combination (`combine_neighbour_pvalues`). Raw `pvalue`, `qvalue`, and
`reject` are preserved; `pvalue_combined`, `pvalue_combined_n_neighbours`,
`qvalue_combined`, and `qvalue_combined_reject` are added to the table.

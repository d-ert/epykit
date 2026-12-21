# DMR Calling

`ep.tl.dmr(md)` calls differentially methylated regions (DMRs) and stores the
filtered region table in `md.uns["dmr"]` along with full run metadata in
`md.uns["dmr_params"]`. Four methods are supported:

- **`"regional_gls"`** (default) -- direct count-store multiscale discovery +
  CpG-level spatial GLS with analytical donor REML + full-discovery label
  permutations. Does **not** require a prior `ep.tl.dmc()` run.
- **`"chain_merge"`** -- DSS `callDMR`-style chaining of significant CpGs from
  a prior `ep.tl.dmc()` run, with BY multiplicity correction over the complete
  geometry-admissible interval family.
- **`"tile"`** -- fixed-width read-pooled tile testing directly from
  `md.store` (supports covariate designs and permutation FDR).
- **`"sliding_window"`** -- legacy overlapping-window signed Stouffer
  combination over a prior `ep.tl.dmc()` result.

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

# Default: regional_gls directly on md.store (no prior tl.dmc needed)
ep.tl.dmr(md)

dmrs = md.uns["dmr"]                 # filtered DMR calls (combined_qvalue <= 0.05)
candidates = md.uns["dmr_candidates"]  # all pre-filter candidate regions
print(f"Found {len(dmrs):,} DMRs out of {len(candidates):,} candidates")
```

By default `tl.dmr` also auto-emits `<analysis_root>/results/dmr.tsv` (pass
`tsv=False` to disable, or `tsv="path.tsv"` / `tsv="path.csv"` to override).

## Methods

### `regional_gls` (default)

`method="regional_gls"` operates directly on the per-sample Parquet count store
(`md.store`) without requiring an upstream DMC table. For each chromosome, it:

1. Loads per-sample `(N_meth, coverage)` counts on a label-independent support
   universe and applies a variance-stabilising arcsine transform centered per
   CpG across observed samples.
2. Runs precision-weighted multiscale tricube effect-based region discovery
   across radii `{window_bp // 4, window_bp // 2, window_bp}` without requiring
   individual CpGs to cross a single-CpG p-value gate.
3. Fits a CpG-level spatial generalized least squares (GLS) model per candidate
   region with locus intercepts, depth-weighted continuous-AR(1) spatial
   correlation, and an analytical REML biological donor random effect (Numba
   native).
4. Replays full discovery and regional GLS fitting across balanced
   complementary-orbit label permutations (`n_perm=20` by default) to compute
   empirical permutation FDP (`combined_qvalue`) and a whole-scan maximum
   diagnostic (`maxT_pvalue`).

Complete inference results are cached under
`<analysis_root>/.cache/regional_gls/`, keyed by inputs and parameters, so
adjusting `min_mean_qvalue` or re-running with identical settings reuses the
cached candidate table.

```python
# Default regional_gls call
ep.tl.dmr(md)

# Explicit geometry, canonical chromosomes, and stricter boundary floor
ep.tl.dmr(
    md,
    method="regional_gls",
    window_bp=500,
    min_cpgs=3,
    dis_merge_bp=500,
    minlen_bp=50,
    min_abs_meth_diff=0.1,
    boundary_min_effect=0.05,
    n_perm=20,
    perm_seed=42,
    min_mean_qvalue=0.05,
    n_workers=8,
    canonical_only=True,
)
```

On the CLI:

```bash
epykit dmr \
    --methylstore methylstore/.cache/filtered \
    --samplesheet samples.csv \
    --treatment-group tumor \
    --control-group normal \
    --output results/dmr.parquet \
    --canonical-only \
    --n-workers 8
```

Key properties and requirements of `regional_gls`:

- **Sample design**: defaults to independent exchangeable samples with at least
  2 replicates per group (`backend="sequential"` with internal thread
  parallelism controlled by `n_workers`, up to 8 threads by default). For
  matched-pair and covariate-adjusted cohorts, see
  [Paired and Covariate Designs](#paired-and-covariate-designs) below.
- **Candidate storage**: filtered calls (`selection_column <= min_mean_qvalue`,
  or all candidates when `min_mean_qvalue=None`) are stored in `md.uns["dmr"]`;
  all pre-filter candidates are always preserved in `md.uns["dmr_candidates"]`.
- **Selection mode**: by default, `min_mean_qvalue` filters `combined_qvalue`
  (expected decoy discoveries per complete scan divided by observed
  discoveries, made monotone; empty decoy scans remain in the denominator).
  Passing `empirical_fdr=True, fdr_method="max_t"` switches selection to
  `maxT_pvalue <= min_mean_qvalue` (joint all-null whole-scan maximum test
  including observed/mirror scans).
- **`combined_pvalue`** is a descriptive pooled selected-region score tail, not
  an exact per-region randomization p-value.

#### Paired and Covariate Designs

The default unpaired two-group path is untouched when `empirical_strata`,
`design`, and `covariates` are omitted. When supplied, `regional_gls` routes to
dedicated analytical-REML extensions in `src/epykit/_regional_gls_design.py`:

- **Paired designs** (`empirical_strata="<col>"`, $D \ge 3$ matched 1:1
  control/treatment pairs such as tumor vs matched normal or trio-phased
  `hap1` vs `hap2`): computes within-donor arcsine differences to cancel
  donor-locus baselines identically, fits CAR + donor-heterogeneity REML
  (with exact block-diagonal observed-data REML for partial pair coverage), and
  calibrates via complementary-orbit within-donor sign-flip permutations
  ($2^D$ group).
- **Covariate / formula designs** (`covariates=[...]` or
  `design="~ treatment + age + batch"`, requiring $n - \operatorname{rank}(Z) \ge 3$):
  projects out the reduced nuisance design matrix $Z$ via an orthonormal
  complement basis $U$ ($U^\top U = I_{S-p}$), preserving exact $O(K)$ CAR +
  sample-offset REML and calibrating with Freedman-Lane residual permutations
  (`Q_pi = U' P_pi U`).

Passing both `empirical_strata` and `design`/`covariates` raises `ValueError`.

### `chain_merge`

DSS `callDMR`-style contiguous CpG chaining over an upstream `ep.tl.dmc(md)`
result (streaming directly from `md.dmc_store` when available). Consecutive
significant CpGs separated by at most `dis_merge_bp` are chained and filtered
by `min_cpgs`, `minlen_bp`, and `pct_sig`, then scored with spatially adjusted
signed Stouffer's Z.

To account for data-dependent span selection and overlapping hypotheses,
`chain_merge` applies **Benjamini-Yekutieli (BY) correction over the complete
geometry-admissible interval family** (all contiguous spans meeting
`min_cpgs`, `minlen_bp`, and `dis_merge_bp`, with unreported spans assigned
`p = 1`). This emits `combined_qvalue` and `combined_qvalue_reject`.

```python
ep.tl.dmc(md)
ep.tl.dmr(md, method="chain_merge")
ep.tl.dmr(md, method="chain_merge", preset="strict")
```

CLI usage:

```bash
epykit dmr \
    --method chain_merge \
    --dmc-results results/dmc_lr.parquet \
    --preset strict \
    --output results/dmr.parquet
```

#### `chain_merge` Presets (`ep.DMR_PRESETS`)

Three parameter bundles are available for `method="chain_merge"`. Any explicit
keyword argument passed alongside `preset=` overrides the bundled value.

| Preset | `alpha` | `min_abs_meth_diff` | `dis_merge_bp` | `min_cpgs` | `pct_sig` | `minlen_bp` | Use case |
|--------|---------|---------------------|----------------|------------|-----------|-------------|----------|
| `"strict"` | `1e-6` | `0.20` | `250` | `5` | `0.5` | `100` | Validation-ready DMRs, low FP tolerance |
| `"default"` | `1e-4` | `0.10` | `500` | `3` | `0.5` | `50` | Balanced starting point |
| `"permissive"` | `1e-4` | `0.05` | `1000` | `3` | `0.5` | `50` | Recall-oriented exploratory runs |

```python
# Permissive preset with a wider merge distance
ep.tl.dmr(md, method="chain_merge", preset="permissive", dis_merge_bp=2000)
```

### `tile`

Read-pooled fixed-width tile testing directly on `md.store` (no prior
`ep.tl.dmc()` needed). Aggregates `(N_meth, N_unmeth)` counts per tile, runs a
single test per tile (supports `test="lr"`, `"glm"`, `"welch_t"`, `"fisher"`,
plus covariate designs via `design=` / `covariates=`), applies tile-level BH
correction, and optionally merges adjacent significant tiles of the same
direction (`merge_adjacent=True`).

```python
ep.tl.dmr(md, method="tile", tile_size_bp=500, min_cpgs_per_tile=5)

# Covariate-adjusted tile DMRs
ep.tl.dmr(md, method="tile", design="~ treatment + batch + age")
```

| Tile parameter | Default | Description |
|----------------|---------|-------------|
| `tile_size_bp` | `1000` | Tile width in base pairs |
| `min_cpgs_per_tile` | `5` | Minimum CpGs per tile per sample |
| `test` | `"auto"` | Tile-level statistical test (forced to `"glm"` when `design`/`covariates` set) |
| `merge_adjacent` | `True` | Keyword-only. Merge adjacent significant tiles with matching `dmr_type` |
| `design`, `covariates`, `treatment_col` | `None`, `None`, `"treatment"` | Covariate adjustment for `method="tile"` |
| `dispersion` | `"site"` | Dispersion estimator for tile testing |
| `reference` | `"adaptive"` | Reference distribution for tile testing |
| `backend`, `n_workers` | `"sequential"`, `None` | Keyword-only. Per-chromosome backend (`"sequential"`, `"dask"`, `"ray"`) |

### `sliding_window`

Legacy overlapping-window caller operating on a prior `ep.tl.dmc(md)` table or
`DMCStore`. Uses a two-pointer CpG-anchored sweep of width `window_bp` (default
`500`) requiring at least `min_sites_significant` (default `3`) significant
CpGs per window and `min_cpgs` (default `5` when `None`) in a merged DMR,
combining per-CpG raw p-values with signed Stouffer's Z and BH-correcting
across candidate windows (`combined_qvalue`).

```python
ep.tl.dmc(md)
ep.tl.dmr(md, method="sliding_window", window_bp=500, min_sites_significant=3)
```

## Canonical Chromosomes (`canonical_only=True`)

`canonical_only=True` is supported on the two direct-store callers:
**`method="regional_gls"`** and **`method="tile"`** (and on the CLI via
`epykit dmr --method regional_gls --canonical-only` or
`epykit dmr --method tile --canonical-only`). When `chromosomes=None`, it
filters the auto-detected store partitions to the fixed human-style chromosome
set (`1`--`22`, `X`, `Y`, `M`/`MT`, with or without `chr`) before inference and
shares the exact resolved chromosome list across all permutations. An explicit
`chromosomes=` list always takes precedence.

The DMC-derived callers (`chain_merge` and `sliding_window`) inherit the
chromosome universe of the upstream `ep.tl.dmc()` run and raise `ValueError` on
`canonical_only=True` -- filter upstream via `ep.tl.dmc(md, canonical_only=True)`
or at ingestion via `ep.read_bismark(..., canonical_only=True)`.

## Permutation Empirical FDR (`tile` and `chain_merge`)

Asymptotic region scores from `chain_merge`, `tile`, and `sliding_window` can
still be miscalibrated under CpG correlation or site miscalibration (unlike
`regional_gls`, which calibrates via full-discovery permutations natively).
For `method="tile"` and `method="chain_merge"`, pass `empirical_fdr=True` to
re-run the caller under shuffled treatment/control labels and add
`empirical_pvalue`, `empirical_qvalue`, and `empirical_fdr_set`:

```python
ep.tl.dmr(md, method="tile", empirical_fdr=True, n_perm=100, perm_seed=42)
ep.tl.dmr(md, method="chain_merge", empirical_fdr=True, n_perm=100, fdr_method="region")
```

Threshold `empirical_qvalue`, not `qvalue` or `combined_qvalue`, for
permutation-based control.

### `fdr_method`: `"max_t"` vs `"region"`

| `fdr_method` | Construction | `empirical_pvalue` | `empirical_qvalue` | `empirical_fdr_set` |
|---|---|---|---|---|
| `"max_t"` (default) | Westfall-Young min-P over complete label-shuffled scans. Each permutation contributes one scan-wide minimum p-value (`+inf` for a clean empty scan). | `(1 + #{minima <= obs_p}) / (n_perm + 1)` | Identical to `empirical_pvalue` (compatibility alias; **no second BH transform** is applied because the min-P statistic already adjusts for the full scan). | `NaN` |
| `"region"` | Count-ratio target-decoy FDR (BSmooth / SAM). Mean decoy survivors with `p <= t` divided by observed survivors with `p <= t`, made monotone via suffix minimum and clipped to `[0, 1]`. | Fraction of pooled decoy survivors with `p <= obs_p` (diagnostic only). | Monotone count-ratio FDR at the region's own threshold. | `min(mean decoy survivors / observed survivors, 1)` (also recorded in `md.uns["dmr_params"]["empirical_fdr_set"]`). |

Exact handling of edge cases across permutations:

- **`"max_t"`**: Every clean scan, including empty scans (`+inf`), remains in
  the randomization denominator `n_perm + 1`. If any permutation fails,
  `RuntimeError` is raised rather than silently dropping failed scans.
- **`"region"`**: Self/mirror assignments and failed permutations are excluded
  from the null pool; clean empty scans contribute zero decoys. If zero usable
  permutations remain, all three columns are `NaN` with a `UserWarning`.
- Non-finite observed p-values receive `NaN` in both modes and cannot lower
  finite regions' q-values.
- `empirical_strata` (column in `md.obs`) restricts shuffles to within-stratum
  assignments (e.g. paired designs) and raises `ValueError` if missing or
  incomplete.
- `empirical_fdr=True` is not supported with covariate designs (`design=` /
  `covariates=`) or with `method="sliding_window"` (raises
  `NotImplementedError`). On the CLI, `--empirical-fdr` is supported for
  `--method regional_gls` (selecting `--fdr-method region|max_t`) and
  `--method tile`.

### `chain_merge` Permutation Replay

When `method="chain_merge"` is called with `empirical_fdr=True`, each
permutation replays the upstream two-group DMC run recorded in `md.uns["dmc"]`
(`lr`, `welch_t`, or `fisher` only -- GLM, formula/contrast, and
`use_smoothed=True` DMCs raise `NotImplementedError`) over the exact observed
chromosome universe into a private temporary store, applies the observed
`fdr_method`, runs `call_dmr_chain_merge` with identical knobs, and applies
`min_mean_qvalue`. Use `perm_n_jobs` to parallelise across permutations.

## Output Columns by Method

Each caller returns a Polars DataFrame in `md.uns["dmr"]` with method-specific
columns:

### `regional_gls` (`md.uns["dmr"]` and `md.uns["dmr_candidates"]`)

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start`, `end` | int | 0-based half-open region span (`end = last_cpg_pos + 1`) |
| `n_cpgs` | int | Number of CpGs in the region |
| `mean_meth_diff` | float | Mean raw group methylation difference across CpGs in the region |
| `effect_transformed` | float | Regional GLS treatment effect on the arcsine-transformed scale |
| `statistic` | float | Regional GLS *t*-statistic (`effect_transformed / standard_error`) |
| `residual_df` | int | Residual degrees of freedom (`n_obs_cells - n_cpgs - 1`) |
| `length_scale` | float | Profiled CAR(1) spatial correlation length scale (bp) |
| `donor_fraction` | float | Profiled REML biological donor random-effect variance fraction |
| `standard_error` | float | Regional GLS standard error on the transformed scale |
| `n_case`, `n_control` | int | Treatment and control group sizes |
| `combined_pvalue` | float | Descriptive pooled selected-region score tail |
| `combined_qvalue` | float | Monotone permutation expected-false-count FDP estimate |
| `maxT_pvalue` | float | Whole-scan maximum permutation p-value (joint all-null diagnostic) |
| `dmr_type` | str | `"hyper"`, `"hypo"`, or `"mixed"` |

### `chain_merge` and `sliding_window`

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start`, `end` | int | Region start and end coordinates |
| `n_cpgs` | int | Total CpGs in the region |
| `n_significant` | int | Number of significant CpGs in the region |
| `mean_meth_diff` | float | Mean per-CpG `meth_diff` across the region |
| `combined_pvalue` | float | Combined regional p-value (signed Stouffer's Z; spatially adjusted in `chain_merge`) |
| `combined_qvalue` | float | Complete-interval-family BY q-value (`chain_merge`) or BH q-value (`sliding_window`) |
| `combined_qvalue_reject` | bool | `chain_merge` only: `combined_qvalue <= 0.05` |
| `dmr_type` | str | `"hyper"`, `"hypo"`, or `"mixed"` |
| `empirical_pvalue`, `empirical_qvalue`, `empirical_fdr_set` | float | Added on `chain_merge` when `empirical_fdr=True` |

### `tile`

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start`, `end` | int | Tile (or merged tile) coordinates |
| `n_cpgs` | int | CpGs contributing to the tile |
| `n_case`, `n_control` | int | Treatment and control group sizes |
| `mean_beta_case`, `mean_beta_control` | float | Group mean tile methylation |
| `meth_diff` | float | Tile methylation difference (`case - control`) |
| `log2_odds_ratio` | float | Pooled log2 odds ratio (or log2 GLM coefficient) |
| `pvalue` | float | Tile-level p-value |
| `qvalue` | float | Tile-level BH q-value |
| `dmr_type` | str | `"hyper"` or `"hypo"` |
| `coef_treatment`, `coef_se` | float | Added when `design=` / `covariates=` uses the GLM backend |
| `empirical_pvalue`, `empirical_qvalue`, `empirical_fdr_set` | float | Added when `empirical_fdr=True` |

## DMR Calling Diagnostics

`ep.tl.diagnose_dmr_calling()` compares your DMR results against a reference
set (e.g. from a published study) and classifies each reference DMR into one of
five buckets (requires both `md.varm[dmc_key]` and `md.uns["dmr"]`):

```python
import polars as pl

reference = pl.read_csv(
    "published_dmrs.bed",
    separator="\t",
    has_header=False,
    new_columns=["chrom", "start", "end"],
)

diag = ep.tl.diagnose_dmr_calling(md, reference_dmrs=reference)
print(diag["summary"])
```

| Bucket | Meaning | Action |
|--------|---------|--------|
| `SUCCESS_OVERLAP` | Current DMRs overlap the reference region | None needed |
| `H1_NO_CPGS` | Zero CpGs in DMC table inside the reference region | Relax coverage filter or use `ep.pp.set_unite_type(md, type="union")` |
| `H2_NO_SIG_CPGS` | CpGs present but none reach `q < 0.05` | Consider `method="regional_gls"` (no single-CpG gate) or a higher-power test |
| `H3a_WEAK_ALPHA` | CpGs reach `q < 0.05` but not `alpha_threshold` (default `1e-5`) | Loosen `alpha` (e.g. `preset="permissive"`) |
| `H3b_STRUCTURE` | CpGs reach `alpha_threshold` but chain-merge dropped the span | Loosen `dis_merge_bp` first, then `min_cpgs` |

## Key `ep.tl.dmr()` Parameters

Parameters marked **keyword-only** must be passed by name.

| Parameter | Type | Default | Applies to | Description |
|-----------|------|---------|------------|-------------|
| `md` | MethylData | required | All | Analysis object |
| `method` | str | `"regional_gls"` | All | `"regional_gls"`, `"chain_merge"`, `"tile"`, or `"sliding_window"` |
| `preset` | str \| None | `None` | `chain_merge` | `"strict"`, `"default"`, or `"permissive"` from `DMR_PRESETS` |
| `window_bp` | int | `500` | `regional_gls`, `sliding_window` | Discovery multiscale base window / sliding window width (bp) |
| `step_bp` | int | `250` | `sliding_window` | Retained for compatibility (two-pointer sweep is CpG-anchored) |
| `min_cpgs` | int \| None | `None` | `regional_gls`, `chain_merge`, `sliding_window` | `None` resolves to `3` (`regional_gls`), preset value or `5` (`chain_merge`), or `5` (`sliding_window`) |
| `dis_merge_bp` | int | `500` | `regional_gls`, `chain_merge` | Maximum bp gap between consecutive CpGs in a region |
| `minlen_bp` | int | `50` | `regional_gls`, `chain_merge` | Minimum region length in bp |
| `min_abs_meth_diff` | float | `0.1` | All | Minimum absolute methylation difference |
| `boundary_min_effect` | float \| None | `None` | `regional_gls` | Optional boundary CpG effect floor (`0 < boundary_min_effect <= min_abs_meth_diff`) |
| `min_mean_qvalue` | float \| None | `0.05` | All | Post-hoc region q-value cutoff (`None` keeps all candidates) |
| `alpha` | float | `0.05` | `chain_merge`, `tile`, `sliding_window` | Per-CpG / per-tile significance threshold |
| `pct_sig` | float | `0.5` | `chain_merge` | Minimum fraction of significant CpGs in a span |
| `use_q_for_sig` | bool | `False` | `chain_merge` | Gate CpG significance on `qvalue` instead of `pvalue` |
| `min_sites_significant` | int | `3` | `sliding_window` | Minimum significant CpGs per window |
| `tile_size_bp`, `min_cpgs_per_tile` | int, int | `1000`, `5` | `tile` | Tile width and minimum CpGs per tile |
| `test`, `dispersion`, `reference` | str | `"auto"`, `"site"`, `"adaptive"` | `tile` | Tile-level statistical engine knobs |
| `design`, `covariates`, `treatment_col` | | `None`, `None`, `"treatment"` | `tile` | Covariate adjustment for tile testing |
| `chromosomes` | list[str] \| None | `None` | `regional_gls`, `tile`, `chain_merge` (perm check) | Restrict to specific chromosomes (overrides `canonical_only`) |
| `canonical_only` | bool | `False` | `regional_gls`, `tile` | Keyword-only. Keep human-style canonical chromosomes of auto-detected partitions |
| `min_samples_treatment`, `min_samples_control` | int | `None` (0), `0` | `tile` | Minimum covered replicates per tile |
| `allow_n1` | bool | `False` | `tile` | Permit `n = 1` per group (anti-conservative Fisher fallback) |
| `empirical_fdr` | bool | `False` | `regional_gls` (`max_t` toggle), `tile`, `chain_merge` | Enable permutation FDR / `max_t` selection |
| `n_perm` | int | `20` | `regional_gls`, `tile`, `chain_merge` | Number of label permutations |
| `perm_seed` | int | `42` | `regional_gls`, `tile`, `chain_merge` | RNG seed for label permutations |
| `perm_n_jobs` | int | `1` | `tile`, `chain_merge` | Parallel workers for permutation replay |
| `empirical_strata` | str \| None | `None` | `tile`, `chain_merge` | `md.obs` column defining within-stratum shuffle groups |
| `fdr_method` | `"max_t"` \| `"region"` | `"max_t"` | `regional_gls` (with `empirical_fdr=True`), `tile`, `chain_merge` | Keyword-only. Permutation FDR construction (`"max_t"` or `"region"`) |
| `backend` | str | `"sequential"` | `tile` | Keyword-only. `"sequential"`, `"dask"`, or `"ray"` |
| `n_workers` | int \| None | `None` | `regional_gls`, `tile` | Keyword-only. Worker threads for discovery and fitting (`regional_gls`) or distributed workers (`tile`) |
| `merge_adjacent` | bool | `True` | `tile` | Keyword-only. Merge adjacent significant tiles |
| `tsv` | str \| bool \| None | `None` | All | Keyword-only. Auto-emits `<analysis_root>/results/dmr.tsv` by default; `False` disables; path string overrides |
| `csv` | str \| None | `None` | All | Keyword-only. Deprecated alias for `tsv` |
